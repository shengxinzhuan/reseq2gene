//! 精确 k-mer 计数：compact 开放寻址哈希（u64 key + 饱和 u16 count）。
//!
//! 内存口径（装载因子 ≤0.75）: 每槽 8+2=10 B；30 Mb 基因组约 3e7 个 distinct k-mer
//! → 64 M 槽 ≈ 640 MB。相比 FxHashMap<u64,u32>（约 32-40 B/kmer）省 3-4 倍。
//! count 饱和于 u16::MAX（≥65535 的覆盖度对阈值/权重决策无差别）。
//!
//! 并行策略（P4）: 主线程读记录 → 批量（4096 条序列）**广播**给 N 个 worker；
//! 第 w 个 worker 只接收 hash 落到自己负责的 shard 的 k-mer，因此
//! N 张表按 hash 互不重叠，结束后直接拼成 `ShardedCounter`，**无需归并**。
//! 代价是每条读被 N 个 worker 各枚举一遍（枚举是 O(1)/碱基的滚动计算），
//! 换来峰值内存从"各表之和（~N×）"降到"恰好一份 distinct k-mer"，并去掉
//! 原来数分钟的串行归并。
//!
//! 旧策略（每 worker 全量计数 + 结束串行 merge）在真实数据上峰值 ~108 GB、
//! count 阶段 638s；分片后为 ~20 GB、读入/枚举受解压速度限制。

use std::path::{Path, PathBuf};
use std::sync::mpsc::{channel, sync_channel, Receiver, SyncSender};
use std::sync::Arc;

use reseq_common::error::CommonError;
use reseq_common::fasta::FastaReader;
use reseq_common::fastq::FastqReader;
use reseq_common::io_util::open_maybe_gz;

use crate::kmer::for_each_kmer;
use crate::SeqType;

/// 空槽哨兵。k≤31 时合法 k-mer 值 ≤ 4^31-1 < u64::MAX。
pub const EMPTY_KEY: u64 = u64::MAX;

pub(crate) const BATCH_SEQS: usize = 4096;
pub(crate) const CHANNEL_BOUND: usize = 4;

#[inline]
fn mix(mut x: u64) -> u64 {
    // splitmix64 finalizer
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51afd7ed558ccd);
    x ^= x >> 33;
    x = x.wrapping_mul(0xc4ceb9fe1a85ec53);
    x ^= x >> 33;
    x
}

#[derive(Clone)]
pub struct CompactCounter {
    keys: Vec<u64>,
    counts: Vec<u16>,
    mask: usize,
    len: usize,
}

impl CompactCounter {
    pub fn with_capacity_pow2(slots_pow2: u32) -> Self {
        let slots = 1usize << slots_pow2;
        Self {
            keys: vec![EMPTY_KEY; slots],
            counts: vec![0u16; slots],
            mask: slots - 1,
            len: 0,
        }
    }

    pub fn new() -> Self {
        Self::with_capacity_pow2(20)
    }

    #[inline]
    fn home(&self, key: u64) -> usize {
        (mix(key) as usize) & self.mask
    }

    #[inline]
    pub fn add(&mut self, key: u64) {
        if (self.len + 1) * 4 >= self.keys.len() * 3 {
            self.grow();
        }
        self.insert_or_add(key, 1);
    }

    /// 累加 delta（饱和）；供分片合并与批量计数使用。
    #[inline]
    pub fn add_n(&mut self, key: u64, delta: u16) {
        if (self.len + 1) * 4 >= self.keys.len() * 3 {
            self.grow();
        }
        self.insert_or_add(key, delta);
    }

    /// 门控计数入口（sketch 后端）：已存在 → +1；新键（已三次确认）→ 初值 3。
    #[inline]
    pub fn add_promoted(&mut self, key: u64) {
        if let Some((slot, c)) = self.probe(key) {
            self.counts[slot] = c.saturating_add(1);
            return;
        }
        if (self.len + 1) * 4 >= self.keys.len() * 3 {
            self.grow();
        }
        self.insert_or_add(key, 3);
    }

    /// 插入或累加 delta；调用方保证有空槽。
    fn insert_or_add(&mut self, key: u64, delta: u16) {
        let mut i = self.home(key);
        loop {
            let k = self.keys[i];
            if k == EMPTY_KEY {
                self.keys[i] = key;
                self.counts[i] = delta;
                self.len += 1;
                return;
            }
            if k == key {
                self.counts[i] = self.counts[i].saturating_add(delta);
                return;
            }
            i = (i + 1) & self.mask;
        }
    }

    fn grow(&mut self) {
        let new_slots = self.keys.len() * 2;
        let old_keys = std::mem::replace(&mut self.keys, vec![EMPTY_KEY; new_slots]);
        let old_counts = std::mem::replace(&mut self.counts, vec![0u16; new_slots]);
        self.mask = self.keys.len() - 1;
        self.len = 0;
        for i in 0..old_keys.len() {
            let k = old_keys[i];
            if k != EMPTY_KEY {
                self.insert_or_add(k, old_counts[i]);
            }
        }
    }

    /// 查找：返回 (槽位, 计数)。槽位供 unitig 构建标记 visited。
    #[inline]
    pub fn probe(&self, key: u64) -> Option<(usize, u16)> {
        let mut i = self.home(key);
        loop {
            let k = self.keys[i];
            if k == EMPTY_KEY {
                return None;
            }
            if k == key {
                return Some((i, self.counts[i]));
            }
            i = (i + 1) & self.mask;
        }
    }

    #[inline]
    pub fn get(&self, key: u64) -> Option<u16> {
        self.probe(key).map(|(_, c)| c)
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.len
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// 槽数（visited 位图大小）。
    pub fn slots(&self) -> usize {
        self.keys.len()
    }

    /// 键的表内槽号；与 `probe` 同一次寻址，键存在即唯一。
    #[inline]
    pub fn probe_slot(&self, key: u64) -> Option<usize> {
        Some(self.probe(key)?.0)
    }

    pub fn slot_count(&self) -> usize {
        self.keys.len()
    }

    pub fn iter(&self) -> impl Iterator<Item = (u64, u16)> + '_ {
        self.keys
            .iter()
            .zip(self.counts.iter())
            .filter(|(k, _)| **k != EMPTY_KEY)
            .map(|(&k, &c)| (k, c))
    }

    /// 合并另一张表（计数相加、饱和）。
    pub fn merge(&mut self, other: &CompactCounter) {
        let need = self.len + other.len;
        while need * 4 >= self.keys.len() * 3 {
            self.grow();
        }
        for (k, c) in other.iter() {
            self.insert_or_add(k, c);
        }
    }

    /// 计数直方图（下标 = count，超过 max_bin 的并入末桶）。
    pub fn histogram(&self, max_bin: usize) -> Vec<u64> {
        let mut h = vec![0u64; max_bin + 1];
        for (_, c) in self.iter() {
            let idx = (c as usize).min(max_bin);
            h[idx] += 1;
        }
        h
    }
}

impl Default for CompactCounter {
    fn default() -> Self {
        Self::new()
    }
}

// ---------------------------------------------------------------------------
// hash 分片计数表
// ---------------------------------------------------------------------------

/// 分片数上限（每个 worker 一片；超过 256 后不再增加，多出的 worker 只枚举）。
pub const MAX_SHARDS: usize = 256;

#[inline]
pub fn shard_of(key: u64, shift: u32, mask: usize) -> usize {
    ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> shift) as usize) & mask
}

/// 按 k-mer hash 分片的计数表：`get` 按同一 hash 路由到唯一 shard。
///
/// 各 shard 的键集互不相交，因此不需要合并；`histogram`/`iter` 只是逐片拼接。
/// `slot_base` 是各 shard `slots()` 的前缀和：构造后 shard 不再增删，
/// `probe_slot` 把分片内槽号映射为全表唯一的全局槽号（供位图 visited 用）。
#[derive(Clone)]
pub struct ShardedCounter {
    shards: Vec<CompactCounter>,
    shift: u32,
    mask: usize,
    slot_base: Vec<usize>,
}

fn slot_bases(shards: &[CompactCounter]) -> Vec<usize> {
    let mut base = Vec::with_capacity(shards.len());
    let mut acc = 0usize;
    for c in shards {
        base.push(acc);
        acc += c.slots();
    }
    base
}

impl ShardedCounter {
    pub(crate) fn from_single(c: CompactCounter) -> Self {
        let slot_base = vec![0];
        Self {
            shards: vec![c],
            shift: 0,
            mask: 0,
            slot_base,
        }
    }
    /// 由完整 shard 列表组表（sketch worker 回收路径；slot_base 在此统一计算）。
    pub(crate) fn from_shards(shards: Vec<CompactCounter>) -> Self {
        let slot_base = slot_bases(&shards);
        let nshard = shards.len();
        let shift = if nshard <= 1 {
            0
        } else {
            64 - nshard.trailing_zeros()
        };
        let mask = nshard.saturating_sub(1);
        Self {
            shards,
            shift,
            mask,
            slot_base,
        }
    }

    #[inline]
    pub fn get(&self, key: u64) -> Option<u16> {
        self.shards[shard_of(key, self.shift, self.mask)].get(key)
    }

    pub fn len(&self) -> usize {
        self.shards.iter().map(|c| c.len()).sum()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn slots(&self) -> usize {
        self.shards.iter().map(|c| c.slots()).sum()
    }

    /// 键的全局槽号（先路由 shard，再表内探测）。开放寻址保证同键唯一槽号，
    /// 可直接做位图集合；键不存在返回 `None`。
    #[inline]
    pub fn probe_slot(&self, key: u64) -> Option<usize> {
        let si = shard_of(key, self.shift, self.mask);
        let (local, _) = self.shards[si].probe(key)?;
        Some(self.slot_base[si] + local)
    }

    pub fn slot_count(&self) -> usize {
        self.slots()
    }

    pub fn shards(&self) -> &[CompactCounter] {
        &self.shards
    }

    pub fn iter(&self) -> impl Iterator<Item = (u64, u16)> + '_ {
        self.shards.iter().flat_map(|c| c.iter())
    }

    pub fn histogram(&self, max_bin: usize) -> Vec<u64> {
        let mut h = vec![0u64; max_bin + 1];
        for c in &self.shards {
            for (i, v) in c.histogram(max_bin).iter().enumerate() {
                h[i] += v;
            }
        }
        h
    }
}

impl Default for ShardedCounter {
    fn default() -> Self {
        Self::from_single(CompactCounter::new())
    }
}

// ---------------------------------------------------------------------------
// 读入 + 多线程计数
// ---------------------------------------------------------------------------

/// 从 fq/fa 文件读出 len≥k 的序列（小写接受，N 等字符保留由 for_each_kmer 断窗）。
fn read_sequences(
    path: &Path,
    seq_type: SeqType,
    k: usize,
    mut cb: impl FnMut(Vec<u8>) -> Result<(), CommonError>,
) -> Result<(), CommonError> {
    let reader = open_maybe_gz(path)?;
    match seq_type {
        SeqType::Fq => {
            let mut r = FastqReader::new(reader);
            while let Some(rec) = r.next_record()? {
                if rec.sequence.len() >= k {
                    cb(rec.sequence.into_bytes())?;
                }
            }
        }
        SeqType::Fa => {
            let mut r = FastaReader::new(reader);
            while let Some(rec) = r.next_record()? {
                if rec.sequence.len() >= k {
                    cb(rec.sequence.into_bytes())?;
                }
            }
        }
    }
    Ok(())
}

/// 一条 PE 读段对（缓存/计数共用；单端时第二项为空）。
pub type ReadPair = (Box<[u8]>, Box<[u8]>);

/// 计数阶段顺带缓存的解码 reads，供 scaffolding 直接复用，避免二次解压。
pub struct CachedReads {
    chunks: Vec<Arc<Vec<ReadPair>>>,
}

impl CachedReads {
    pub(crate) fn from_chunks(chunks: Vec<Arc<Vec<ReadPair>>>) -> Self {
        Self { chunks }
    }
    pub fn chunks(&self) -> &[Arc<Vec<ReadPair>>] {
        &self.chunks
    }
    pub fn len(&self) -> usize {
        self.chunks.iter().map(|c| c.len()).sum()
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// 计数阶段解析出的 reads 复用源。`Ram` 常驻（~2×bases+开销）；`Disk` 流式
/// 回读，峰值内存换一次顺序写/多轮顺序读（对 scaffold/gapfill/local-asm 的
/// 消费者语义完全一致：同一解析顺序、批次边界无关）。Drop 即删临时文件。
pub enum ReadCache {
    Ram(CachedReads),
    Disk(DiskCache),
}

impl ReadCache {
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    pub fn len(&self) -> usize {
        match self {
            Self::Ram(c) => c.len(),
            Self::Disk(d) => d.npairs as usize,
        }
    }
    /// 按解析顺序把 pairs 分批喂给 `f`。`want_batch` 只是缓冲粒度提示
    /// （消费者统计与批序无关：顺序保持即可，见 scaffold 的
    /// `--contigs` 复分析字节一致测试）。
    pub fn for_each_batch(&self, want_batch: usize, mut f: impl FnMut(&[ReadPair])) {
        let cap = want_batch.max(1024);
        match self {
            Self::Ram(c) => {
                if cap >= 4096 {
                    // 与历史行为一致：整块直接喂，避免多余拷贝视图
                    for ch in c.chunks() {
                        f(ch);
                    }
                } else {
                    for ch in c.chunks() {
                        for sub in ch.chunks(cap) {
                            f(sub);
                        }
                    }
                }
            }
            Self::Disk(d) => d.stream(cap, &mut f),
        }
    }
}

/// 二进制磁盘缓存：`[u64 npairs][u32 magic]` + 逐对 `[u32 la][u32 lb][a][b]`。
/// 写入由计数循环驱动（`DiskCacheWriter`），读取按写入顺序流式重放。
pub struct DiskCache {
    path: std::path::PathBuf,
    npairs: u64,
}

impl DiskCache {
    pub fn path(&self) -> &std::path::Path {
        &self.path
    }
    fn stream(&self, batch: usize, f: &mut dyn FnMut(&[ReadPair])) {
        use std::io::{BufReader, Read};
        let file = std::fs::File::open(&self.path)
            .unwrap_or_else(|e| panic!("读缓存 {} 失败: {e}", self.path.display()));
        let mut r = BufReader::with_capacity(1 << 20, file);
        let mut hdr = [0u8; 12];
        r.read_exact(&mut hdr).expect("缓存头部不完整");
        let npairs = u64::from_le_bytes(hdr[0..8].try_into().unwrap());
        assert_eq!(&hdr[8..12], &MAGIC.to_le_bytes(), "缓存魔数不匹配");
        let mut la = [0u8; 4];
        let mut lb = [0u8; 4];
        let mut buf: Vec<ReadPair> = Vec::with_capacity(batch);
        for _ in 0..npairs {
            r.read_exact(&mut la).expect("缓存截断（A 长度）");
            r.read_exact(&mut lb).expect("缓存截断（B 长度）");
            let (na, nb) = (
                u32::from_le_bytes(la) as usize,
                u32::from_le_bytes(lb) as usize,
            );
            let mut a = vec![0u8; na];
            let mut b = vec![0u8; nb];
            r.read_exact(&mut a).expect("缓存截断（A 序列）");
            r.read_exact(&mut b).expect("缓存截断（B 序列）");
            buf.push((a.into_boxed_slice(), b.into_boxed_slice()));
            if buf.len() >= batch {
                f(&buf);
                buf.clear();
            }
        }
        if !buf.is_empty() {
            f(&buf);
        }
    }
}

impl Drop for DiskCache {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.path);
    }
}

const MAGIC: u32 = 0x5253_4332; // "RSC2"

/// 流式写盘器：先写 `path.tmp`，`finish` 后 rename 生效；未 finish 即丢弃时
/// 删除半截文件。计数线程串行调用（与 Ram chunks 的写入点一致）。
pub struct DiskCacheWriter {
    tmp: std::path::PathBuf,
    final_path: std::path::PathBuf,
    w: Option<std::io::BufWriter<std::fs::File>>,
    npairs: u64,
}

impl DiskCacheWriter {
    /// 在 `dir` 下建缓存文件（文件名带 pid 防并发互踩）；同名旧残留先删除。
    pub fn create(dir: &std::path::Path) -> Result<Self, CommonError> {
        std::fs::create_dir_all(dir)?;
        let stem = format!(
            "reseq_reads_{}_{:x}.bin",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.subsec_nanos())
                .unwrap_or(0)
        );
        let tmp = dir.join(format!("{stem}.tmp"));
        let final_path = dir.join(stem);
        let _ = std::fs::remove_file(&final_path);
        let _ = std::fs::remove_file(&tmp);
        let mut file = std::fs::File::create(&tmp)?;
        // 占位头（长度回填在 finish 中 seek 完成，避免整文件回写）
        use std::io::Write;
        file.write_all(&0u64.to_le_bytes())?;
        file.write_all(&MAGIC.to_le_bytes())?;
        Ok(Self {
            tmp: tmp.clone(),
            final_path,
            w: Some(std::io::BufWriter::with_capacity(1 << 20, file)),
            npairs: 0,
        })
    }
    pub fn push_batch(&mut self, batch: &[ReadPair]) -> Result<(), CommonError> {
        use std::io::Write;
        let w = self.w.as_mut().expect("writer already finished");
        for (a, b) in batch {
            w.write_all(&(a.len() as u32).to_le_bytes())?;
            w.write_all(&(b.len() as u32).to_le_bytes())?;
            w.write_all(a)?;
            w.write_all(b)?;
            self.npairs += 1;
        }
        Ok(())
    }
    pub fn finish(mut self) -> Result<DiskCache, CommonError> {
        use std::io::{Seek, SeekFrom, Write};
        let mut w = self.w.take().unwrap();
        w.flush()?;
        let mut f = w.into_inner().map_err(|e| CommonError::Io(e.into_error()))?;
        f.seek(SeekFrom::Start(0))?;
        f.write_all(&self.npairs.to_le_bytes())?;
        f.write_all(&MAGIC.to_le_bytes())?;
        f.flush()?;
        drop(f);
        std::fs::rename(&self.tmp, &self.final_path)?;
        Ok(DiskCache {
            path: std::mem::take(&mut self.final_path),
            npairs: self.npairs,
        })
    }
}

impl Drop for DiskCacheWriter {
    fn drop(&mut self) {
        if self.w.is_some() {
            let _ = std::fs::remove_file(&self.tmp);
        }
    }
}

pub(crate) enum Msg {
    Batch(Arc<Vec<ReadPair>>),
    Finish,
}

pub struct CountConfig<'a> {
    pub paths: &'a [PathBuf],
    pub seq_type: SeqType,
    pub k: usize,
    pub threads: usize,
}

/// 单线程计数（测试与 --cpu 1 路径）。
pub fn count_inputs_serial(cfg: &CountConfig<'_>) -> Result<CompactCounter, CommonError> {
    let mut c = CompactCounter::new();
    for p in cfg.paths {
        read_sequences(p, cfg.seq_type, cfg.k, |seq| {
            for_each_kmer(&seq, cfg.k, |x| c.add(x));
            Ok(())
        })?;
    }
    Ok(c)
}

/// 顺序读一对 PE 文件（或单端时右侧为空），产出解码后的读段对。
pub(crate) fn read_pairs(
    left: &[PathBuf],
    right: &[PathBuf],
    seq_type: SeqType,
    mut cb: impl FnMut(ReadPair) -> Result<(), CommonError>,
) -> Result<(), CommonError> {
    for (lp, rp) in left.iter().zip(right.iter()) {
        let mut l = RecordReader::open(lp, seq_type)?;
        let mut r = RecordReader::open(rp, seq_type)?;
        loop {
            let a = l.next()?;
            let b = r.next()?;
            match (a, b) {
                (None, None) => break,
                (Some(_), None) | (None, Some(_)) => {
                    return Err(CommonError::Param(format!(
                        "PE 文件不同步: {} / {}",
                        lp.display(),
                        rp.display()
                    )));
                }
                (Some(a), Some(mut b)) => {
                    b.make_ascii_uppercase();
                    cb((a.into_boxed_slice(), b.into_boxed_slice()))?;
                }
            }
        }
    }
    Ok(())
}

enum RecordReader {
    Fq(FastqReader<Box<dyn std::io::BufRead + Send>>),
    Fa(FastaReader<Box<dyn std::io::BufRead + Send>>),
}

impl RecordReader {
    fn open(path: &Path, seq_type: SeqType) -> Result<Self, CommonError> {
        let r = open_maybe_gz(path)?;
        Ok(match seq_type {
            SeqType::Fq => Self::Fq(FastqReader::new(r)),
            SeqType::Fa => Self::Fa(FastaReader::new(r)),
        })
    }

    fn next(&mut self) -> Result<Option<Vec<u8>>, CommonError> {
        Ok(match self {
            Self::Fq(r) => r.next_record()?.map(|rec| {
                let mut s = rec.sequence.into_bytes();
                s.make_ascii_uppercase();
                s
            }),
            Self::Fa(r) => r.next_record()?.map(|rec| {
                let mut s = rec.sequence.into_bytes();
                s.make_ascii_uppercase();
                s
            }),
        })
    }
}

/// 顺序遍历所有输入 reads，回调拿到大写序列（PE 时左右同步；单端时 right 为空）。
///
/// 供不需要计数的下游阶段（如 target 阶段的 reads 补洞）复用，避免重复实现
/// FASTQ/FASTA 解析与配对同步逻辑。
pub fn for_each_read(
    left: &[PathBuf],
    right: &[PathBuf],
    seq_type: SeqType,
    mut cb: impl FnMut(&[u8], &[u8]),
) -> Result<(), CommonError> {
    if right.is_empty() {
        for lp in left {
            let mut r = RecordReader::open(lp, seq_type)?;
            while let Some(s) = r.next()? {
                cb(&s, &[]);
            }
        }
        return Ok(());
    }
    if left.len() != right.len() {
        return Err(CommonError::Param(
            "for_each_read: --left 与 --right 文件数不一致".into(),
        ));
    }
    for (lp, rp) in left.iter().zip(right.iter()) {
        let mut l = RecordReader::open(lp, seq_type)?;
        let mut r = RecordReader::open(rp, seq_type)?;
        loop {
            match (l.next()?, r.next()?) {
                (None, None) => break,
                (Some(_), None) | (None, Some(_)) => {
                    return Err(CommonError::Param(format!(
                        "PE 文件不同步: {} / {}",
                        lp.display(),
                        rp.display()
                    )));
                }
                (Some(a), Some(b)) => cb(&a, &b),
            }
        }
    }
    Ok(())
}

/// 分片计数的 worker 组：广播批次，worker w 只统计 hash 归自己 shard 的 k-mer。
/// 各 shard 键集互不相交，结束时直接拼表，没有串行归并。
struct ShardWorkers {
    senders: Vec<SyncSender<Msg>>,
    handles: Vec<std::thread::JoinHandle<()>>,
    res_rx: Receiver<Vec<Option<CompactCounter>>>,
    n: usize,
    nshard: usize,
    shift: u32,
    mask: usize,
}

impl ShardWorkers {
    fn new(n: usize, k: usize) -> Self {
        let nshard = n.next_power_of_two().min(MAX_SHARDS);
        let shift = if nshard <= 1 {
            0
        } else {
            64 - nshard.trailing_zeros()
        };
        let mask = nshard.saturating_sub(1);
        let (res_tx, res_rx) = channel::<Vec<Option<CompactCounter>>>();
        let mut senders = Vec::with_capacity(n);
        let mut handles = Vec::with_capacity(n);
        for w in 0..n {
            let (tx, rx) = sync_channel::<Msg>(CHANNEL_BOUND);
            senders.push(tx);
            let res_tx = res_tx.clone();
            handles.push(std::thread::spawn(move || {
                let mut locals: Vec<Option<CompactCounter>> = (0..nshard).map(|_| None).collect();
                while let Ok(msg) = rx.recv() {
                    match msg {
                        Msg::Batch(b) => {
                            for (s1, s2) in b.iter() {
                                for seq in [s1.as_ref(), s2.as_ref()] {
                                    for_each_kmer(seq, k, |x| {
                                        let s = shard_of(x, shift, mask);
                                        if s % n == w {
                                            locals[s]
                                                .get_or_insert_with(CompactCounter::new)
                                                .add(x);
                                        }
                                    });
                                }
                            }
                        }
                        Msg::Finish => break,
                    }
                }
                let _ = res_tx.send(locals);
            }));
        }
        drop(res_tx);
        Self {
            senders,
            handles,
            res_rx,
            n,
            nshard,
            shift,
            mask,
        }
    }

    fn send(&self, b: &Arc<Vec<ReadPair>>) -> Result<(), CommonError> {
        for tx in &self.senders {
            tx.send(Msg::Batch(Arc::clone(b)))
                .map_err(|_| CommonError::Param("count worker channel closed".into()))?;
        }
        Ok(())
    }

    fn finish(self) -> ShardedCounter {
        for tx in &self.senders {
            let _ = tx.send(Msg::Finish);
        }
        drop(self.senders);
        let mut shards: Vec<Option<CompactCounter>> = (0..self.nshard).map(|_| None).collect();
        for _ in 0..self.n {
            let locals = match self.res_rx.recv() {
                Ok(v) => v,
                Err(_) => break,
            };
            for (s, c) in locals.into_iter().enumerate() {
                if c.is_some() {
                    shards[s] = c;
                }
            }
        }
        for h in self.handles {
            let _ = h.join();
        }
        let shards: Vec<CompactCounter> = shards
            .into_iter()
            .map(|c| c.unwrap_or_else(CompactCounter::new))
            .collect();
        let slot_base = slot_bases(&shards);
        ShardedCounter {
            shards,
            shift: self.shift,
            mask: self.mask,
            slot_base,
        }
    }
}

/// 多线程分片计数（单端/多文件）。返回的表各 shard 键集不相交，可直接查询。
pub fn count_inputs(cfg: &CountConfig<'_>) -> Result<ShardedCounter, CommonError> {
    let n = cfg.threads.max(1);
    if n == 1 {
        return Ok(ShardedCounter::from_single(count_inputs_serial(cfg)?));
    }
    let workers = ShardWorkers::new(n, cfg.k);
    let mut batch: Vec<ReadPair> = Vec::with_capacity(BATCH_SEQS);
    let flush = |batch: &mut Vec<ReadPair>| -> Result<(), CommonError> {
        if batch.is_empty() {
            return Ok(());
        }
        let b = Arc::new(std::mem::take(batch));
        workers.send(&b)
    };
    for p in cfg.paths {
        read_sequences(p, cfg.seq_type, cfg.k, |seq| {
            batch.push((seq.into_boxed_slice(), Box::new([])));
            if batch.len() >= BATCH_SEQS {
                flush(&mut batch)?;
            }
            Ok(())
        })?;
    }
    flush(&mut batch)?;
    Ok(workers.finish())
}

/// reads 缓存形态（`--read-cache`）；auto 解析后总落到三者之一。
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ReadCacheMode {
    None,
    Ram,
    /// 计数流同时写盘到该目录（消费者阶段流式回读）
    Disk(std::path::PathBuf),
}

/// 成对读入 + 分片计数，同时按 `mode` 缓存解码 reads 供后续复用。
/// 整份 FASTQ 只解压/解析一次；Disk 模式把同一解析顺序写入临时文件，
/// scaffold/gapfill/local-asm 流式回读，不再常驻内存。消费者语义与 Ram
/// 完全一致：喂送顺序相同，批边界对观测无影响（scaffold 已有
/// `--contigs` 复分析字节一致测试锁定该性质）。
pub fn count_pairs_cached(
    cfg: &CountConfig<'_>,
    left: &[PathBuf],
    right: &[PathBuf],
    mode: &ReadCacheMode,
) -> Result<(ShardedCounter, Option<ReadCache>), CommonError> {
    if left.len() != right.len() {
        return Err(CommonError::Param(
            "count_pairs_cached: --left 与 --right 文件数不一致".into(),
        ));
    }
    let n = cfg.threads.max(1);
    let mut dw = match mode {
        ReadCacheMode::Disk(dir) => Some(DiskCacheWriter::create(dir)?),
        _ => None,
    };
    let mut chunks: Vec<Arc<Vec<ReadPair>>> = Vec::new();
    let mut batch: Vec<ReadPair> = Vec::with_capacity(BATCH_SEQS);
    let mut workers = if n > 1 { Some(ShardWorkers::new(n, cfg.k)) } else { None };
    let mut single = if n == 1 { Some(CompactCounter::new()) } else { None };

    {
        let mut flush = |batch: &mut Vec<ReadPair>| -> Result<(), CommonError> {
            if batch.is_empty() {
                return Ok(());
            }
            if let Some(w) = dw.as_mut() {
                w.push_batch(batch)?;
            }
            let b = Arc::new(std::mem::take(batch));
            if let Some(ws) = workers.as_mut() {
                ws.send(&b)?;
            } else {
                let c = single.as_mut().unwrap();
                for (s1, s2) in b.iter() {
                    for seq in [s1.as_ref(), s2.as_ref()] {
                        for_each_kmer(seq, cfg.k, |x| c.add(x));
                    }
                }
            }
            if matches!(mode, ReadCacheMode::Ram) {
                chunks.push(b);
            }
            Ok(())
        };
        read_pairs(left, right, cfg.seq_type, |pair| {
            batch.push(pair);
            if batch.len() >= BATCH_SEQS {
                flush(&mut batch)?;
            }
            Ok(())
        })?;
        flush(&mut batch)?;
    }

    let counter = match workers {
        Some(ws) => ws.finish(),
        None => ShardedCounter::from_single(single.take().unwrap()),
    };
    let cache = match mode {
        ReadCacheMode::Ram => Some(ReadCache::Ram(CachedReads { chunks })),
        ReadCacheMode::Disk(_) => Some(ReadCache::Disk(dw.take().unwrap().finish()?)),
        ReadCacheMode::None => {
            let _ = chunks;
            let _ = dw;
            None
        }
    };
    Ok((counter, cache))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kmer::encode;

    fn key(s: &str) -> u64 {
        encode(s.as_bytes()).unwrap()
    }

    #[test]
    fn insertion_and_saturation() {
        let mut c = CompactCounter::with_capacity_pow2(4);
        c.add(key("ACGTA"));
        c.add(key("ACGTA"));
        assert_eq!(c.len(), 1);
        assert_eq!(c.get(key("ACGTA")), Some(2));
        assert_eq!(c.get(key("TTTTT")), None);
    }

    #[test]
    fn growth_preserves_counts() {
        let mut c = CompactCounter::with_capacity_pow2(2);
        for i in 0..1000u64 {
            c.add(i);
            c.add(i);
        }
        assert_eq!(c.len(), 1000);
        for i in 0..1000u64 {
            assert_eq!(c.get(i), Some(2), "key {i}");
        }
    }

    #[test]
    fn merge_sums_counts() {
        let mut a = CompactCounter::with_capacity_pow2(4);
        let mut b = CompactCounter::with_capacity_pow2(4);
        a.add(7);
        b.add(7);
        b.add(7);
        b.add(9);
        a.merge(&b);
        assert_eq!(a.get(7), Some(3));
        assert_eq!(a.get(9), Some(1));
        assert_eq!(a.len(), 2);
    }

    #[test]
    fn histogram_bins() {
        let mut c = CompactCounter::with_capacity_pow2(4);
        c.add(1);
        c.add(2);
        c.add(2);
        c.add(3);
        c.add(3);
        c.add(3);
        let h = c.histogram(10);
        assert_eq!(h[1], 1);
        assert_eq!(h[2], 1);
        assert_eq!(h[3], 1);
    }

    #[test]
    fn serial_and_parallel_agree() {
        let dir = std::env::temp_dir().join(format!("reseq_count_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("r.fq");
        let mut s = String::new();
        for i in 0..500 {
            let seq = match i % 4 {
                0 => "ACGTACGTACGTACGTACGTACGTACGT",
                1 => "TTTTGGGGCCCCAAAATTTTGGGGCCCC",
                2 => "GATTACAGATTACAGATTACAGATTACA",
                _ => "ACGTNACGTACGTACGTACGTACGTACG",
            };
            s.push_str(&format!("@r{i}\n{seq}\n+\n{}\n", "I".repeat(seq.len())));
        }
        std::fs::write(&p, s).unwrap();
        let paths = vec![p];
        let cfg1 = CountConfig {
            paths: &paths,
            seq_type: SeqType::Fq,
            k: 7,
            threads: 1,
        };
        let cfg4 = CountConfig {
            paths: &paths,
            seq_type: SeqType::Fq,
            k: 7,
            threads: 4,
        };
        let a = count_inputs(&cfg1).unwrap();
        let b = count_inputs(&cfg4).unwrap();
        assert_eq!(a.len(), b.len());
        let mut av: Vec<_> = a.iter().collect();
        let mut bv: Vec<_> = b.iter().collect();
        av.sort();
        bv.sort();
        assert_eq!(av, bv);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
