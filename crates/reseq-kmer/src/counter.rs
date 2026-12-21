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

    /// 批量查询前的软件预取：把 home 槽（keys/counts）拉进缓存。
    #[inline]
    pub fn prefetch(&self, key: u64) {
        let i = self.home(key);
        #[cfg(target_arch = "x86_64")]
        unsafe {
            use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};
            _mm_prefetch(self.keys.as_ptr().add(i) as *const i8, _MM_HINT_T0);
            _mm_prefetch(self.counts.as_ptr().add(i) as *const i8, _MM_HINT_T0);
        }
        #[cfg(not(target_arch = "x86_64"))]
        let _ = i;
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
pub type ReadPair = (Vec<u8>, Vec<u8>);

/// 单条缓存块：紧致编码 reads（默认 2-bit ACGT + 稀疏异常；异常占比高时退
/// 4-bit；出现 16 符号表外字节才原样保存）。顺序与原始解码 reads 完全一致。
pub(crate) enum PackedChunk {
    TwoBit {
        lens: Vec<u16>,
        data: Vec<u8>,
        exc: Vec<(u32, u8)>,
    },
    FourBit {
        lens: Vec<u16>,
        data: Vec<u8>,
    },
    Raw(Arc<Vec<ReadPair>>),
}

const SYM4: [u8; 16] = *b"ACGTNRYSWKMBDHVU";

const fn make_lut2() -> [u8; 256] {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t
}
const fn make_lut4() -> [u8; 256] {
    let mut t = [0xFFu8; 256];
    let mut i = 0usize;
    while i < 16 {
        t[SYM4[i] as usize] = i as u8;
        i += 1;
    }
    t
}
static LUT2: [u8; 256] = make_lut2();
static LUT4: [u8; 256] = make_lut4();

fn code4(b: u8) -> Option<u8> {
    let c = LUT4[b as usize];
    (c != 0xFF).then_some(c)
}

impl PackedChunk {
    fn npairs(&self) -> usize {
        match self {
            Self::TwoBit { lens, .. } | Self::FourBit { lens, .. } => lens.len() / 2,
            Self::Raw(raw) => raw.len(),
        }
    }

    pub(crate) fn pack(pairs: Arc<Vec<ReadPair>>) -> Arc<Self> {
        let mut lens: Vec<u16> = Vec::with_capacity(pairs.len() * 2);
        let mut total = 0usize;
        let mut bytes2 = 0usize;
        for (a, b) in pairs.iter() {
            if a.len() > u16::MAX as usize || b.len() > u16::MAX as usize {
                return Arc::new(Self::Raw(pairs));
            }
            lens.push(a.len() as u16);
            lens.push(b.len() as u16);
            total = match total.checked_add(a.len() + b.len()) {
                Some(v) if v <= u32::MAX as usize => v,
                _ => return Arc::new(Self::Raw(pairs)),
            };
            bytes2 += a.len().div_ceil(4) + b.len().div_ceil(4);
        }
        if bytes2 > u32::MAX as usize {
            return Arc::new(Self::Raw(pairs));
        }
        let mut data = Vec::with_capacity(bytes2);
        let mut exc: Vec<(u32, u8)> = Vec::new();
        let mut four_ok = true;
        let mut use_exc = true;
        let mut base_i = 0u32;
        for (a, b) in pairs.iter() {
            for seq in [a.as_slice(), b.as_slice()] {
                let len = seq.len();
                let mut off = 0usize;
                while off < len {
                    let take = (len - off).min(4);
                    let c0 = LUT2[seq[off] as usize];
                    let c1 = if take > 1 { LUT2[seq[off + 1] as usize] } else { 0 };
                    let c2 = if take > 2 { LUT2[seq[off + 2] as usize] } else { 0 };
                    let c3 = if take > 3 { LUT2[seq[off + 3] as usize] } else { 0 };
                    let packed = ((c0 & 3) << 6)
                        | ((c1 & 3) << 4)
                        | ((c2 & 3) << 2)
                        | (c3 & 3);
                    data.push(packed);
                    if (c0 | c1 | c2 | c3) & 4 != 0 {
                        for k in 0..take {
                            let ch = seq[off + k];
                            if LUT2[ch as usize] >= 4 {
                                if four_ok && code4(ch).is_none() {
                                    four_ok = false;
                                }
                                if use_exc {
                                    if (exc.len() as u64 + 1).saturating_mul(32) <= total as u64 {
                                        exc.push((base_i + (off + k) as u32, ch));
                                    } else {
                                        use_exc = false;
                                        exc.clear();
                                    }
                                }
                            }
                        }
                    }
                    off += 4;
                }
                base_i += len as u32;
            }
        }
        if !four_ok {
            return Arc::new(Self::Raw(pairs));
        }
        if use_exc {
            return Arc::new(Self::TwoBit { lens, data, exc });
        }
        let mut data4 = Vec::with_capacity(total.div_ceil(2) + pairs.len());
        for (a, b) in pairs.iter() {
            for seq in [a.as_slice(), b.as_slice()] {
                let mut off = 0usize;
                while off < seq.len() {
                    let c0 = code4(seq[off]).unwrap_or(4);
                    let c1 = if off + 1 < seq.len() {
                        code4(seq[off + 1]).unwrap_or(4)
                    } else {
                        0
                    };
                    data4.push((c0 << 4) | c1);
                    off += 2;
                }
            }
        }
        Arc::new(Self::FourBit {
            lens,
            data: data4,
        })
    }

    fn decode_into(&self, out: &mut Vec<ReadPair>) {
        let np = self.npairs();
        if out.len() < np {
            out.resize_with(np, || (Vec::new(), Vec::new()));
        }
        match self {
            Self::Raw(raw) => {
                for i in 0..np {
                    out[i].0.clear();
                    out[i].0.extend_from_slice(&raw[i].0);
                    out[i].1.clear();
                    out[i].1.extend_from_slice(&raw[i].1);
                }
            }
            Self::TwoBit { lens, data, exc } => {
                let mut di = 0usize;
                let mut ex = 0usize;
                let mut base_i = 0u32;
                for i in 0..np {
                    for which in 0..2 {
                        let len = lens[2 * i + which] as usize;
                        let dst = if which == 0 {
                            &mut out[i].0
                        } else {
                            &mut out[i].1
                        };
                        dst.resize(len, 0);
                        let nb = len.div_ceil(4);
                        let src = &data[di..di + nb];
                        di += nb;
                        let full = len / 4;
                        for (k, &b) in src.iter().take(full).enumerate() {
                            let j = k * 4;
                            dst[j] = b"ACGT"[((b >> 6) & 3) as usize];
                            dst[j + 1] = b"ACGT"[((b >> 4) & 3) as usize];
                            dst[j + 2] = b"ACGT"[((b >> 2) & 3) as usize];
                            dst[j + 3] = b"ACGT"[(b & 3) as usize];
                        }
                        let rem = len % 4;
                        if rem > 0 {
                            let b = src[full];
                            let j = full * 4;
                            if rem >= 1 {
                                dst[j] = b"ACGT"[((b >> 6) & 3) as usize];
                            }
                            if rem >= 2 {
                                dst[j + 1] = b"ACGT"[((b >> 4) & 3) as usize];
                            }
                            if rem >= 3 {
                                dst[j + 2] = b"ACGT"[((b >> 2) & 3) as usize];
                            }
                        }
                        while ex < exc.len() && exc[ex].0 < base_i + len as u32 {
                            let pos = (exc[ex].0 - base_i) as usize;
                            if pos < len {
                                dst[pos] = exc[ex].1;
                            }
                            ex += 1;
                        }
                        base_i += len as u32;
                    }
                }
            }
            Self::FourBit { lens, data } => {
                let mut di = 0usize;
                for i in 0..np {
                    for which in 0..2 {
                        let len = lens[2 * i + which] as usize;
                        let dst = if which == 0 {
                            &mut out[i].0
                        } else {
                            &mut out[i].1
                        };
                        dst.resize(len, 0);
                        let nb = len.div_ceil(2);
                        let src = &data[di..di + nb];
                        di += nb;
                        let full = len / 2;
                        for (k, &b) in src.iter().take(full).enumerate() {
                            let j = k * 2;
                            dst[j] = SYM4[((b >> 4) & 15) as usize];
                            dst[j + 1] = SYM4[(b & 15) as usize];
                        }
                        if len % 2 == 1 {
                            dst[full * 2] = SYM4[((src[full] >> 4) & 15) as usize];
                        }
                    }
                }
            }
        }
    }

    fn feed(&self, cap: usize, decoded: &mut Vec<ReadPair>, f: &mut dyn FnMut(&[ReadPair])) {
        if let Self::Raw(raw) = self {
            if cap >= 4096 {
                f(raw);
            } else {
                for sub in raw.chunks(cap) {
                    f(sub);
                }
            }
            return;
        }
        self.decode_into(decoded);
        let np = self.npairs();
        let slice = &decoded[..np];
        if cap >= 4096 {
            f(slice);
        } else {
            for sub in slice.chunks(cap) {
                f(sub);
            }
        }
    }
}

/// 计数阶段顺带缓存的解码 reads，供 scaffolding 直接复用，避免二次解压。
pub struct CachedReads {
    chunks: Vec<Arc<PackedChunk>>,
}

impl CachedReads {
    pub(crate) fn from_packed(chunks: Vec<Arc<PackedChunk>>) -> Self {
        Self { chunks }
    }
    #[cfg(test)]
    pub(crate) fn from_chunks(chunks: Vec<Arc<Vec<ReadPair>>>) -> Self {
        let mut packed: Vec<Arc<PackedChunk>> = Vec::with_capacity(chunks.len());
        for ch in chunks {
            packed.push(PackedChunk::pack(ch));
        }
        Self { chunks: packed }
    }
    pub fn len(&self) -> usize {
        self.chunks.iter().map(|c| c.npairs()).sum()
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// 计数阶段解析出的 reads 复用源。`Ram` 常驻紧致编码（2-bit ACGT + 稀疏
/// 异常表，异常多时退 4-bit，超过符号表才原样保存；约 0.25 B/base + 长度表），
/// 读取时按块解码到可复用缓冲；`Disk` 流式回读，峰值内存换一次顺序写/多轮
/// 顺序读（对 scaffold/gapfill/local-asm 的消费者语义完全一致：同一解析顺序、
/// 批次边界无关）。Drop 即删临时文件。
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
                let mut decoded: Vec<ReadPair> = Vec::new();
                for ch in &c.chunks {
                    ch.feed(cap, &mut decoded, &mut f);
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
            buf.push((a, b));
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
                    cb((a, b))?;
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
        // 固定 64 分片：与历史 cpu64 基线分片布局一致，使计数表键序与 --cpu 无关。
        let nshard = 64usize.min(MAX_SHARDS);
        // worker 数超过 shard 数时，高编号 worker 不会负责任何 shard，
        // 但仍会枚举全部 reads/k-mers；裁到 shard 数可避免空转，结果不变。
        let n = n.min(nshard);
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
                                for seq in [s1.as_slice(), s2.as_slice()] {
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

    fn finish(self) -> Result<ShardedCounter, CommonError> {
        for tx in &self.senders {
            let _ = tx.send(Msg::Finish);
        }
        drop(self.senders);
        let mut shards: Vec<Option<CompactCounter>> = (0..self.nshard).map(|_| None).collect();
        for _ in 0..self.n {
            let locals = self.res_rx.recv().map_err(|_| {
                CommonError::Param("count worker result channel closed".into())
            })?;
            for (s, c) in locals.into_iter().enumerate() {
                if c.is_some() {
                    shards[s] = c;
                }
            }
        }
        for h in self.handles {
            h.join()
                .map_err(|_| CommonError::Param("count worker panicked".into()))?;
        }
        let shards: Vec<CompactCounter> = shards
            .into_iter()
            .map(|c| c.unwrap_or_else(CompactCounter::new))
            .collect();
        let slot_base = slot_bases(&shards);
        Ok(ShardedCounter {
            shards,
            shift: self.shift,
            mask: self.mask,
            slot_base,
        })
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
            batch.push((seq, Vec::new()));
            if batch.len() >= BATCH_SEQS {
                flush(&mut batch)?;
            }
            Ok(())
        })?;
    }
    flush(&mut batch)?;
    workers.finish()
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
    let mut chunks: Vec<Arc<PackedChunk>> = Vec::new();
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
                    for seq in [s1.as_slice(), s2.as_slice()] {
                        for_each_kmer(seq, cfg.k, |x| c.add(x));
                    }
                }
            }
            if matches!(mode, ReadCacheMode::Ram) {
                chunks.push(PackedChunk::pack(Arc::clone(&b)));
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
        Some(ws) => ws.finish()?,
        None => ShardedCounter::from_single(single.take().unwrap()),
    };
    let cache = match mode {
        ReadCacheMode::Ram => Some(ReadCache::Ram(CachedReads::from_packed(chunks))),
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
    #[test]
    fn ram_cache_packed_roundtrip_and_batch_order() {
        let mk = |s: &str| s.as_bytes().to_vec();
        let clean = vec![
            (mk("ACGTACGT"), mk("TTTTGGGGCCCC")),
            (mk("G"), mk("")),
            (mk("ACGTACGTACGTACG"), mk("CGTACGTACGTACGTACGTA")),
        ];
        // 少量 N/R 走 2-bit + 异常表
        let few = vec![
            (mk("ACGTNCGT"), mk("RYSWKMBDHVU")),
            (mk("ACGT"), mk("ACGTN")),
        ];
        // 大量非 ACGT 触发 4-bit
        let many = vec![(mk(&"N".repeat(400)), mk(&"R".repeat(300)))];
        // 16 符号表外字节触发 Raw 回退
        let raw = vec![(mk("ACGTXACGT"), mk("ACGT"))];
        let chunks: Vec<Arc<Vec<ReadPair>>> = vec![
            Arc::new(clean.clone()),
            Arc::new(few.clone()),
            Arc::new(many.clone()),
            Arc::new(raw.clone()),
        ];
        let mut expect: Vec<ReadPair> = Vec::new();
        for c in [&clean, &few, &many, &raw] {
            expect.extend(c.iter().cloned());
        }
        let cache = ReadCache::Ram(CachedReads::from_chunks(chunks));
        assert_eq!(cache.len(), expect.len());
        for want_batch in [4096usize, 1024usize] {
            let mut got: Vec<ReadPair> = Vec::new();
            cache.for_each_batch(want_batch, |b| {
                for p in b {
                    got.push(p.clone());
                }
            });
            assert_eq!(got, expect, "batch={want_batch}");
        }
    }
}
