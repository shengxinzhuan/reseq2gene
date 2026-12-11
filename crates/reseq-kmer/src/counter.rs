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

const BATCH_SEQS: usize = 4096;
const CHANNEL_BOUND: usize = 4;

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
    fn from_single(c: CompactCounter) -> Self {
        let slot_base = vec![0];
        Self {
            shards: vec![c],
            shift: 0,
            mask: 0,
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

enum Msg {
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
fn read_pairs(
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

/// 成对读入 + 分片计数，同时缓存解码 reads 供 scaffolding 复用。
/// 这样整份 FASTQ 只解压/解析一次。
pub fn count_pairs_cached(
    cfg: &CountConfig<'_>,
    left: &[PathBuf],
    right: &[PathBuf],
) -> Result<(ShardedCounter, CachedReads), CommonError> {
    if left.len() != right.len() {
        return Err(CommonError::Param(
            "count_pairs_cached: --left 与 --right 文件数不一致".into(),
        ));
    }
    let n = cfg.threads.max(1);
    let mut chunks: Vec<Arc<Vec<ReadPair>>> = Vec::new();
    let mut batch: Vec<ReadPair> = Vec::with_capacity(BATCH_SEQS);

    if n == 1 {
        let mut c = CompactCounter::new();
        let mut flush = |batch: &mut Vec<ReadPair>,
                         chunks: &mut Vec<Arc<Vec<ReadPair>>>|
         -> Result<(), CommonError> {
            if batch.is_empty() {
                return Ok(());
            }
            let b = Arc::new(std::mem::take(batch));
            for (s1, s2) in b.iter() {
                for seq in [s1.as_ref(), s2.as_ref()] {
                    for_each_kmer(seq, cfg.k, |x| c.add(x));
                }
            }
            chunks.push(b);
            Ok(())
        };
        read_pairs(left, right, cfg.seq_type, |pair| {
            batch.push(pair);
            if batch.len() >= BATCH_SEQS {
                flush(&mut batch, &mut chunks)?;
            }
            Ok(())
        })?;
        flush(&mut batch, &mut chunks)?;
        return Ok((ShardedCounter::from_single(c), CachedReads { chunks }));
    }

    let workers = ShardWorkers::new(n, cfg.k);
    let flush = |batch: &mut Vec<ReadPair>,
                 chunks: &mut Vec<Arc<Vec<ReadPair>>>|
     -> Result<(), CommonError> {
        if batch.is_empty() {
            return Ok(());
        }
        let b = Arc::new(std::mem::take(batch));
        workers.send(&b)?;
        chunks.push(b);
        Ok(())
    };
    read_pairs(left, right, cfg.seq_type, |pair| {
        batch.push(pair);
        if batch.len() >= BATCH_SEQS {
            flush(&mut batch, &mut chunks)?;
        }
        Ok(())
    })?;
    flush(&mut batch, &mut chunks)?;
    Ok((workers.finish(), CachedReads { chunks }))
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
