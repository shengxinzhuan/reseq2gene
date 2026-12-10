//! unitig 构建（direct 路径）: 在完整 k-mer 计数表上提取极大非分叉路径。
//!
//! 图的处理采用"双向图（doubled directed graph）"形式：每个 canonical k-mer 有
//! 两个有向实例（正/反向）。热路径全部用 O(1) 的 2-bit 滚动编码，不做字符串
//! 拼接/解码；字符串只在最终输出时解码一次。
//!
//! unitig 分解约定（与 BCALM/MEGAHIT 的极大非分叉路径一致）:
//! - 起点 = 无唯一前驱可延伸进它：in_degree != 1，或唯一前驱的 out_degree != 1；
//! - 从起点向右延伸，当且仅当 out_degree(current) == 1 且 in_degree(next) == 1；
//! - 每个节点恰好属于一个 unitig（分叉节点作为其左侧 unitig 的末端或被跳过后的起点），
//!   visited 以 canonical k-mer 记录，正/反两个朝向共享同一节点。
//! - 无起点的连通分量为环，单独按环提取。

use rayon::prelude::*;
use rustc_hash::FxHashSet;

use reseq_kmer::counter::{CompactCounter, ShardedCounter};
use reseq_kmer::kmer;

use crate::types::Unitig;

/// 只读 k-mer 集合抽象（compact 表 / 分片表 / 桶内 HashMap 通用）。
pub trait KmerLookup {
    fn get(&self, key: u64) -> Option<u16>;
    /// 表内键数（用于一次性物化 keys 时精确预分配，避免大表反复扩容）。
    fn len(&self) -> usize;
    /// 遍历 (canonical 键, 计数)。
    fn iter_counts(&self) -> Box<dyn Iterator<Item = (u64, u16)> + '_>;
    /// 所有 canonical 键（起点遍历用；一次性物化）。
    fn keys(&self) -> Vec<u64> {
        let mut out = Vec::with_capacity(self.len());
        out.extend(self.iter_counts().map(|(k, _)| k));
        out
    }
}

impl KmerLookup for CompactCounter {
    #[inline]
    fn get(&self, key: u64) -> Option<u16> {
        CompactCounter::get(self, key)
    }
    fn len(&self) -> usize {
        CompactCounter::len(self)
    }
    fn iter_counts(&self) -> Box<dyn Iterator<Item = (u64, u16)> + '_> {
        Box::new(self.iter())
    }
}

impl KmerLookup for ShardedCounter {
    #[inline]
    fn get(&self, key: u64) -> Option<u16> {
        ShardedCounter::get(self, key)
    }
    fn len(&self) -> usize {
        ShardedCounter::len(self)
    }
    fn iter_counts(&self) -> Box<dyn Iterator<Item = (u64, u16)> + '_> {
        Box::new(self.iter())
    }
}

impl KmerLookup for rustc_hash::FxHashMap<u64, u16> {
    #[inline]
    fn get(&self, key: u64) -> Option<u16> {
        rustc_hash::FxHashMap::get(self, &key).copied()
    }
    fn len(&self) -> usize {
        rustc_hash::FxHashMap::len(self)
    }
    fn iter_counts(&self) -> Box<dyn Iterator<Item = (u64, u16)> + '_> {
        Box::new(self.iter().map(|(&k, &c)| (k, c)))
    }
}

/// 只暴露 count ≥ min_cov 的 k-mer 的过滤视图（不复制计数表）。
pub struct SolidView<'a, C: KmerLookup> {
    pub inner: &'a C,
    pub min_cov: u16,
}

impl<C: KmerLookup> KmerLookup for SolidView<'_, C> {
    #[inline]
    fn get(&self, key: u64) -> Option<u16> {
        match self.inner.get(key) {
            Some(c) if c >= self.min_cov => Some(c),
            _ => None,
        }
    }
    fn len(&self) -> usize {
        // 只统计通过 min_cov 的键；实测 14.9 亿 distinct 里 solid 只有
        // 3.7 亿，若按上界预分配会让 keys 多占 ~9 GB 且大部分不写。
        self.iter_counts().count()
    }
    fn iter_counts(&self) -> Box<dyn Iterator<Item = (u64, u16)> + '_> {
        Box::new(self.inner.iter_counts().filter(|(_, c)| *c >= self.min_cov))
    }
}

#[inline]
fn oid(v: u64, rc: u64) -> u128 {
    let c = if v < rc { v } else { rc };
    ((c as u128) << 1) | (v > c) as u128
}

/// 一个有向实例：正向编码 v 与其反向互补编码 rc。
#[derive(Clone, Copy)]
struct Oriented {
    v: u64,
    rc: u64,
}

impl Oriented {
    #[inline]
    fn canon(&self) -> u64 {
        if self.v < self.rc {
            self.v
        } else {
            self.rc
        }
    }
}

/// multiply-shift 分片下标；`mask + 1` 必须是 2 的幂。
#[inline]
fn shard_index(key: u64, shift: u32, mask: usize) -> usize {
    ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> shift) as usize) & mask
}

/// canonical k-mer 访问集，按 hash 高位分片。
///
/// 单表在 3.7 亿节点时会膨胀到数 GB，随机 `contains` 的 TLB/cache 开销很
/// 大；分片后每片只有几十 MB。合并时各块先按分片拆开，再各片并行插入，
/// 避免一次数亿条目的串行插入。`shards.len() == 1` 时退化为普通集合，
/// 供分块内的局部访问集使用。
struct VisitedSet {
    shards: Vec<FxHashSet<u64>>,
    shift: u32,
}

impl VisitedSet {
    fn new(nshard: usize, capacity: usize) -> Self {
        let n = nshard.next_power_of_two().max(1);
        let per = capacity.div_ceil(n);
        let tz = n.trailing_zeros();
        Self {
            shards: (0..n)
                .map(|_| FxHashSet::with_capacity_and_hasher(per, Default::default()))
                .collect(),
            // n == 1 时 shift 取 0；mask 为 0，结果恒落到第 0 片。
            shift: if tz == 0 { 0 } else { 64 - tz },
        }
    }

    #[inline]
    fn contains(&self, key: u64) -> bool {
        let i = shard_index(key, self.shift, self.shards.len() - 1);
        self.shards[i].contains(&key)
    }

    #[inline]
    fn insert(&mut self, key: u64) {
        let i = shard_index(key, self.shift, self.shards.len() - 1);
        self.shards[i].insert(key);
    }
}

struct Ctx {
    k: usize,
    mask: u64,
    rev_shift: u32,
}

impl Ctx {
    fn new(k: usize) -> Self {
        Ctx {
            k,
            mask: kmer::mask(k),
            rev_shift: (2 * k - 2) as u32,
        }
    }

    /// 向右一步（追加碱基 b）：返回 (v', rc')。
    #[inline]
    fn succ(&self, o: Oriented, b: u8) -> Oriented {
        let v = ((o.v << 2) | b as u64) & self.mask;
        let rc = (o.rc >> 2) | (((b ^ 3) as u64) << self.rev_shift);
        Oriented { v, rc }
    }

    /// 向左一步（前插碱基 b）：返回 (v', rc')。
    #[inline]
    fn pred(&self, o: Oriented, b: u8) -> Oriented {
        let v = ((b as u64) << self.rev_shift) | (o.v >> 2);
        let rc = ((o.rc << 2) | (b ^ 3) as u64) & self.mask;
        Oriented { v, rc }
    }

    #[inline]
    fn out_degree<L: KmerLookup>(&self, lookup: &L, o: Oriented) -> u8 {
        let mut d = 0u8;
        for b in 0..4u8 {
            if lookup.get(self.succ(o, b).canon()).is_some() {
                d += 1;
            }
        }
        d
    }

    #[inline]
    fn in_degree<L: KmerLookup>(&self, lookup: &L, o: Oriented) -> u8 {
        let mut d = 0u8;
        for b in 0..4u8 {
            if lookup.get(self.pred(o, b).canon()).is_some() {
                d += 1;
            }
        }
        d
    }

    /// 唯一前驱（in_degree==1 时有效）。
    #[inline]
    fn unique_pred<L: KmerLookup>(&self, lookup: &L, o: Oriented) -> Option<Oriented> {
        for b in 0..4u8 {
            let p = self.pred(o, b);
            if lookup.get(p.canon()).is_some() {
                return Some(p);
            }
        }
        None
    }

    /// 唯一后继（out_degree==1 时有效）。
    #[inline]
    fn unique_succ<L: KmerLookup>(
        &self,
        lookup: &L,
        o: Oriented,
        out_deg: u8,
    ) -> Option<(u8, Oriented)> {
        if out_deg != 1 {
            return None;
        }
        for b in 0..4u8 {
            let t = self.succ(o, b);
            if lookup.get(t.canon()).is_some() {
                return Some((b, t));
            }
        }
        None
    }
}

fn revcomp_key(k: u64, klen: usize) -> u64 {
    kmer::revcomp(k, klen)
}

// ---- 供分桶路径（Reunite 全局度数校验）复用的有向实例工具 ----

/// 由窗口序列构造有向实例 (v, rc)，窗口长度必须为 k。
pub fn ori_window(w: &[u8], k: usize) -> Option<(u64, u64)> {
    let v = kmer::encode(w)?;
    Some((v, kmer::revcomp(v, k)))
}

/// 有向实例向右延伸一个碱基。
pub fn ori_succ(o: (u64, u64), b: u8, k: usize) -> (u64, u64) {
    let ctx = Ctx::new(k);
    let t = ctx.succ(Oriented { v: o.0, rc: o.1 }, b);
    (t.v, t.rc)
}

/// 有向实例向左延伸一个碱基。
pub fn ori_pred(o: (u64, u64), b: u8, k: usize) -> (u64, u64) {
    let ctx = Ctx::new(k);
    let t = ctx.pred(Oriented { v: o.0, rc: o.1 }, b);
    (t.v, t.rc)
}

pub fn ori_canon(o: (u64, u64)) -> u64 {
    if o.0 < o.1 {
        o.0
    } else {
        o.1
    }
}

pub fn ori_out_degree<L: KmerLookup>(lookup: &L, k: usize, o: (u64, u64)) -> u8 {
    let ctx = Ctx::new(k);
    ctx.out_degree(lookup, Oriented { v: o.0, rc: o.1 })
}

pub fn ori_in_degree<L: KmerLookup>(lookup: &L, k: usize, o: (u64, u64)) -> u8 {
    let ctx = Ctx::new(k);
    ctx.in_degree(lookup, Oriented { v: o.0, rc: o.1 })
}

/// 核心延伸谓词：out_degree(current)==1 && in_degree(next)==1。
/// 直接构建与分桶路径（切分/Reunite）共用，保证两条路径的输出严格等价。
pub fn extend_allowed<L: KmerLookup>(
    lookup: &L,
    k: usize,
    cur: (u64, u64),
    base: u8,
) -> Option<(u64, u64)> {
    let ctx = Ctx::new(k);
    let t = ctx.succ(
        Oriented {
            v: cur.0,
            rc: cur.1,
        },
        base,
    );
    lookup.get(t.canon())?;
    if ctx.out_degree(
        lookup,
        Oriented {
            v: cur.0,
            rc: cur.1,
        },
    ) != 1
    {
        return None;
    }
    if ctx.in_degree(lookup, t) != 1 {
        return None;
    }
    Some((t.v, t.rc))
}

/// 将序列在"非唯一延伸"的边界处切分为多段（分桶路径桶内压缩后的全局校验）。
pub fn split_at_branches<L: KmerLookup>(lookup: &L, k: usize, seq: &[u8]) -> Vec<Vec<u8>> {
    if seq.len() < k {
        return vec![seq.to_vec()];
    }
    let mut out = Vec::new();
    let mut start = 0usize;
    let mut cur = ori_window(&seq[..k], k).unwrap();
    for i in 0..seq.len() - k {
        let b = kmer::base_to_int(seq[i + k]).unwrap_or(255);
        let next = if b < 4 {
            extend_allowed(lookup, k, cur, b)
        } else {
            None
        };
        match next {
            Some(t) => cur = t,
            None => {
                out.push(seq[start..i + k].to_vec());
                start = i + 1;
                cur = ori_window(&seq[start..start + k], k).unwrap();
            }
        }
    }
    out.push(seq[start..].to_vec());
    out.retain(|s| s.len() >= k);
    out
}

/// 提取一个 unitig（direct 路径）。
///
/// 并行策略：按键表分块，每块只从一个"起点"出发走线性 unitig，并把自己
/// 走过的节点记入块内 visited。所有线性 unitig 都有起点，且起点只属于一条
/// unitig，因此所有块合起来覆盖了全部线性节点；块间重复只可能是同一条
/// unitig 的正/反向副本。最后合并 visited，串行扫一遍剩余节点提取环
/// （环没有起点、数量很少），再按序列去重。
pub fn build_unitigs<L: KmerLookup + Sync>(lookup: &L, k: usize) -> Vec<Unitig> {
    assert!((1..=kmer::MAX_K).contains(&k));
    let ctx = Ctx::new(k);
    let keys = lookup.keys();
    let nkeys = keys.len();

    let nchunks = rayon::current_num_threads().max(1);
    let chunk = nkeys.div_ceil(nchunks).max(1);

    let parts: Vec<(Vec<Unitig>, VisitedSet)> = keys
        .par_chunks(chunk)
        .map(|chunk_keys| {
            // 只记 canonical k-mer（一个节点一个 bit 语义）；正/反两个朝向
            // 共享同一条目，内存和后续合并量都减半。
            let mut visited = VisitedSet::new(1, chunk_keys.len());
            let mut local: Vec<Unitig> = Vec::new();
            for &c in chunk_keys {
                let rc = revcomp_key(c, k);
                for &v in &[c, rc] {
                    let o = Oriented {
                        v,
                        rc: if v == c { rc } else { c },
                    };
                    if visited.contains(o.canon()) {
                        continue;
                    }
                    let indeg = ctx.in_degree(lookup, o);
                    let is_start = if indeg != 1 {
                        true
                    } else {
                        let p = ctx.unique_pred(lookup, o).unwrap();
                        ctx.out_degree(lookup, p) != 1
                    };
                    if !is_start {
                        continue;
                    }
                    local.push(walk_forward(lookup, &ctx, o, &mut visited));
                }
            }
            (local, visited)
        })
        .collect();

    // 合并各块的 visited；块顺序与串行遍历键表的顺序一致，去重时保留首次
    // 出现即可复现串行版本的输出顺序。
    //
    // 串行合并 3.7 亿 key 在真实数据上要数分钟（随机插入 GB 级哈希表）。
    // 这里先把每块的 key 按 shard 拆开，再按 shard 并行插入：各片只有几十
    // MB，合并延迟从分钟级降到秒级，后续 contains 的局部性也更好。
    const NSHARD: usize = 64;
    let merge_shift = 64 - NSHARD.trailing_zeros();
    let merge_mask = NSHARD - 1;

    // 不要把容量按 k-mer 全表来估：Unitig 结构约 56 B，按全表容量会瞬间
    // 申请几十 GB 地址空间。实测 solid 3.7 亿 k-mer → 1826 万 unitig。
    let mut out: Vec<Unitig> = Vec::with_capacity(nkeys / 20 + 1024);
    let mut sets: Vec<VisitedSet> = Vec::with_capacity(parts.len());
    for (local, set) in parts {
        out.extend(local);
        sets.push(set);
    }

    let split: Vec<Vec<Vec<u64>>> = sets
        .par_iter()
        .map(|set| {
            let mut v: Vec<Vec<u64>> = (0..NSHARD).map(|_| Vec::new()).collect();
            for shard in &set.shards {
                for &k in shard {
                    v[shard_index(k, merge_shift, merge_mask)].push(k);
                }
            }
            v
        })
        .collect();
    drop(sets);

    let shards: Vec<FxHashSet<u64>> = (0..NSHARD)
        .into_par_iter()
        .map(|s| {
            let mut set =
                FxHashSet::with_capacity_and_hasher(nkeys / NSHARD + 1024, Default::default());
            for part in &split {
                for &k in &part[s] {
                    set.insert(k);
                }
            }
            set
        })
        .collect();
    drop(split);
    let mut visited = VisitedSet {
        shards,
        shift: merge_shift,
    };

    // ---- 环（无起点连通分量）：数量少，串行收尾 ----
    // 先用并行扫描找出未被 step1 覆盖的节点（正常就是环上的节点），再串行
    // 提取。3.7 亿 key 的 visited 查询若串行做，随机访存会把这一步拖到与
    // step1 的 CPU 总量相当（分钟级→小时级）；并行后只剩环本身的行走成本。
    let candidates: Vec<u64> = keys
        .par_chunks(chunk)
        .map(|ks| {
            ks.iter()
                .filter(|&&c| !visited.contains(c))
                .copied()
                .collect::<Vec<u64>>()
        })
        .collect::<Vec<Vec<u64>>>()
        .into_iter()
        .flatten()
        .collect();

    for c in candidates {
        let rc = revcomp_key(c, k);
        for &v in &[c, rc] {
            let o = Oriented {
                v,
                rc: if v == c { rc } else { c },
            };
            if visited.contains(o.canon()) {
                continue;
            }
            if let Some(u) = walk_cycle(lookup, &ctx, o, &mut visited, true) {
                out.push(u);
            }
        }
    }

    // 去重但保留首次出现顺序：正/反向副本会保留与串行版本相同的那一份。
    let mut seen: FxHashSet<Vec<u8>> =
        FxHashSet::with_capacity_and_hasher(out.len(), Default::default());
    out.into_iter()
        .filter(|u| seen.insert(u.seq.clone()))
        .collect()
}

/// 串行版 unitig 提取，供分桶路径处理"人工子图"。
///
/// 桶内 map 只是全局图的一个子集，边界处会制造出并不闭合的"假环"；
/// 这些半截路径在分桶协议里仍需保留（随后由 reunite 拼接），因此这里
/// 的环步骤不要求回到起点。全量 direct 路径请用 `build_unitigs`。
pub(crate) fn build_unitigs_for_bucket<L: KmerLookup>(lookup: &L, k: usize) -> Vec<Unitig> {
    let ctx = Ctx::new(k);
    let keys = lookup.keys();
    let mut visited = VisitedSet::new(1, keys.len());
    let mut out: Vec<Unitig> = Vec::new();
    for &c in &keys {
        let rc = revcomp_key(c, k);
        for &v in &[c, rc] {
            let o = Oriented {
                v,
                rc: if v == c { rc } else { c },
            };
            if visited.contains(o.canon()) {
                continue;
            }
            let indeg = ctx.in_degree(lookup, o);
            let is_start = if indeg != 1 {
                true
            } else {
                let p = ctx.unique_pred(lookup, o).unwrap();
                ctx.out_degree(lookup, p) != 1
            };
            if !is_start {
                continue;
            }
            out.push(walk_forward(lookup, &ctx, o, &mut visited));
        }
    }
    for &c in &keys {
        let rc = revcomp_key(c, k);
        for &v in &[c, rc] {
            let o = Oriented {
                v,
                rc: if v == c { rc } else { c },
            };
            if visited.contains(o.canon()) {
                continue;
            }
            if let Some(u) = walk_cycle(lookup, &ctx, o, &mut visited, false) {
                out.push(u);
            }
        }
    }
    out
}

/// 从起点向右走到底；节点覆盖数/统计随路累积。
fn walk_forward<L: KmerLookup>(
    lookup: &L,
    ctx: &Ctx,
    start: Oriented,
    visited: &mut VisitedSet,
) -> Unitig {
    let k = ctx.k;
    let mut o = start;
    let mut vseq = kmer::decode(o.v, k);
    let mut cov_min = u16::MAX;
    let mut cov_max = 0u16;
    let mut cov_sum: u64 = 0;
    let mut n_kmers: usize = 0;
    mark_node(visited, o);
    accumulate(
        lookup,
        o,
        &mut cov_min,
        &mut cov_max,
        &mut cov_sum,
        &mut n_kmers,
    );

    loop {
        let out_deg = ctx.out_degree(lookup, o);
        let Some((b, t)) = ctx.unique_succ(lookup, o, out_deg) else {
            break;
        };
        if ctx.in_degree(lookup, t) != 1 {
            break;
        }
        if visited.contains(t.canon()) {
            break;
        }
        vseq.push(kmer::int_to_base(b));
        o = t;
        mark_node(visited, o);
        accumulate(
            lookup,
            o,
            &mut cov_min,
            &mut cov_max,
            &mut cov_sum,
            &mut n_kmers,
        );
    }

    finalize(vseq, cov_min, cov_max, cov_sum, n_kmers, false, false, 0)
}

fn walk_cycle<L: KmerLookup>(
    lookup: &L,
    ctx: &Ctx,
    start: Oriented,
    visited: &mut VisitedSet,
    require_closed: bool,
) -> Option<Unitig> {
    let k = ctx.k;
    let start_id = oid(start.v, start.rc);
    let mut o = start;
    let mut vseq = kmer::decode(o.v, k);
    let mut cov_min = u16::MAX;
    let mut cov_max = 0u16;
    let mut cov_sum: u64 = 0;
    let mut n_kmers: usize = 0;
    let mut closed = false;
    mark_node(visited, o);
    accumulate(
        lookup,
        o,
        &mut cov_min,
        &mut cov_max,
        &mut cov_sum,
        &mut n_kmers,
    );

    loop {
        let out_deg = ctx.out_degree(lookup, o);
        let Some((b, t)) = ctx.unique_succ(lookup, o, out_deg) else {
            break;
        };
        if oid(t.v, t.rc) == start_id {
            closed = true;
            break; // 回到起点，环提取完毕
        }
        if visited.contains(t.canon()) {
            break;
        }
        vseq.push(kmer::int_to_base(b));
        o = t;
        mark_node(visited, o);
        accumulate(
            lookup,
            o,
            &mut cov_min,
            &mut cov_max,
            &mut cov_sum,
            &mut n_kmers,
        );
    }

    (closed || !require_closed)
        .then(|| finalize(vseq, cov_min, cov_max, cov_sum, n_kmers, false, false, 0))
}

#[inline]
fn mark_node(visited: &mut VisitedSet, o: Oriented) {
    visited.insert(o.canon());
}

#[inline]
fn accumulate<L: KmerLookup>(
    lookup: &L,
    o: Oriented,
    cov_min: &mut u16,
    cov_max: &mut u16,
    cov_sum: &mut u64,
    n_kmers: &mut usize,
) {
    let c = lookup.get(o.canon()).unwrap_or(0);
    if c < *cov_min {
        *cov_min = c;
    }
    if c > *cov_max {
        *cov_max = c;
    }
    *cov_sum += c as u64;
    *n_kmers += 1;
}

#[allow(clippy::too_many_arguments)]
fn finalize(
    mut vseq: Vec<u8>,
    cov_min: u16,
    cov_max: u16,
    cov_sum: u64,
    n_kmers: usize,
    lonely_left: bool,
    lonely_right: bool,
    bucket: u32,
) -> Unitig {
    let k = if n_kmers == 0 {
        0
    } else {
        vseq.len() - n_kmers + 1
    };
    // 归一化朝向：canonical 方向输出（与 k-mer canonical 规则一致）
    if k > 0 {
        let rc = revcomp_seq(&vseq);
        if rc < vseq {
            vseq = rc;
        }
    }
    Unitig {
        seq: vseq,
        cov_min: if n_kmers == 0 { 0 } else { cov_min },
        cov_mean: if n_kmers == 0 {
            0.0
        } else {
            cov_sum as f64 / n_kmers as f64
        },
        cov_max,
        n_kmers,
        lonely_left,
        lonely_right,
        bucket,
    }
}

/// 序列反向互补（A<->T, C<->G）。
pub fn revcomp_seq(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            x => x,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use reseq_kmer::kmer::for_each_kmer;

    fn counter_from_seqs(seqs: &[&[u8]], k: usize) -> CompactCounter {
        let mut c = CompactCounter::with_capacity_pow2(10);
        for s in seqs {
            for_each_kmer(s, k, |x| c.add(x));
        }
        c
    }

    // ---------------- 独立朴素参考实现（字符串/集合，慢但直观） ----------------
    fn naive_unitigs(keys: &FxHashSet<u64>, k: usize) -> Vec<Vec<u8>> {
        use rustc_hash::FxHashSet as Set;
        let mut nodes: Set<Vec<u8>> = Set::default();
        for &c in keys {
            let s = kmer::decode(c, k);
            nodes.insert(s.clone());
            nodes.insert(revcomp_seq(&s));
        }
        let out = |n: &[u8]| -> Vec<Vec<u8>> {
            let mut v = Vec::new();
            for b in [b'A', b'C', b'G', b'T'] {
                let mut t = n[1..].to_vec();
                t.push(b);
                let c = kmer::canonical(kmer::encode(&t).unwrap(), k);
                if keys.contains(&c) {
                    v.push(t);
                }
            }
            v
        };
        let inn = |n: &[u8]| -> Vec<Vec<u8>> {
            let mut v = Vec::new();
            for b in [b'A', b'C', b'G', b'T'] {
                let mut t = vec![b];
                t.extend_from_slice(&n[..k - 1]);
                let c = kmer::canonical(kmer::encode(&t).unwrap(), k);
                if keys.contains(&c) {
                    v.push(t);
                }
            }
            v
        };
        let mut visited: Set<Vec<u8>> = Set::default();
        let mut out_canon: Vec<Vec<u8>> = Vec::new();
        let mut node_list: Vec<Vec<u8>> = nodes.iter().cloned().collect();
        node_list.sort();

        let mark = |visited: &mut Set<Vec<u8>>, n: &[u8]| {
            visited.insert(n.to_vec());
            visited.insert(revcomp_seq(n));
        };

        // 起点
        for n in &node_list {
            if visited.contains(n) {
                continue;
            }
            let indeg = inn(n).len();
            let is_start = if indeg != 1 {
                true
            } else {
                let p = inn(n)[0].clone();
                out(&p).len() != 1
            };
            if !is_start {
                continue;
            }
            let mut seq = n.clone();
            let mut cur = n.clone();
            mark(&mut visited, &cur);
            loop {
                let o = out(&cur);
                if o.len() != 1 {
                    break;
                }
                let t = o[0].clone();
                if inn(&t).len() != 1 || visited.contains(&t) {
                    break;
                }
                seq.push(*t.last().unwrap());
                cur = t;
                mark(&mut visited, &cur);
            }
            let rc = revcomp_seq(&seq);
            out_canon.push(if rc < seq { rc } else { seq });
        }
        // 环
        for n in &node_list {
            if visited.contains(n) {
                continue;
            }
            let mut seq = n.clone();
            let mut cur = n.clone();
            mark(&mut visited, &cur);
            loop {
                let o = out(&cur);
                if o.len() != 1 {
                    break;
                }
                let t = o[0].clone();
                if t == *n || visited.contains(&t) {
                    break;
                }
                seq.push(*t.last().unwrap());
                cur = t;
                mark(&mut visited, &cur);
            }
            let rc = revcomp_seq(&seq);
            out_canon.push(if rc < seq { rc } else { seq });
        }
        out_canon.sort();
        out_canon
    }

    fn builder_unitigs(counter: &CompactCounter, k: usize) -> Vec<Vec<u8>> {
        let mut v: Vec<Vec<u8>> = build_unitigs(counter, k)
            .into_iter()
            .map(|u| u.seq)
            .collect();
        v.sort();
        v.dedup();
        v
    }

    fn keyset(counter: &CompactCounter) -> FxHashSet<u64> {
        counter.iter().map(|(k, _)| k).collect()
    }

    /// 简单 LCG，避免引入 rand 依赖。
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            self.0 >> 33
        }
        fn base(&mut self) -> u8 {
            b"ACGT"[self.next() as usize % 4]
        }
    }

    #[test]
    fn linear_sequence_single_unitig() {
        let k = 7;
        // 经校验：全部 canonical k-mer 唯一、无自环、仅两个方向各一个起点。
        let s = b"AAGCCCAATAAACCACTCTGACTGGCCGAATAGGGATATAGGCA";
        let c = counter_from_seqs(&[s], k);
        let u = build_unitigs(&c, k);
        assert_eq!(u.len(), 1);
        let mut expect = s.to_vec();
        let rc = revcomp_seq(s);
        if rc < expect {
            expect = rc;
        }
        assert_eq!(u[0].seq, expect);
        assert_eq!(u[0].n_kmers, s.len() - k + 1);
    }

    #[test]
    fn palindrome_and_short_sequence() {
        let k = 2;
        let c = counter_from_seqs(&[b"ACGT"], k);
        let u = build_unitigs(&c, k);
        let mut got: Vec<_> = u.into_iter().map(|x| x.seq).collect();
        got.sort();
        // ACGT 的 canonical 2-mer 集 = {AC, CG}（GT 与 AC 同键）→ 环 AC→CG→AC，
        // 单一 unitig，canonical 朝向为 ACG。
        assert_eq!(got, vec![b"ACG".to_vec()]);
    }

    #[test]
    fn branch_point_produces_multiple_unitigs() {
        let k = 4;
        // 共享前缀 ACGT，随后分叉: ACGTAAA / ACGTTTT
        let a = b"ACGTAAA";
        let b = b"ACGTTTT";
        let c = counter_from_seqs(&[a, b], k);
        let u = build_unitigs(&c, k);
        let mut seqs: Vec<_> = u.iter().map(|x| x.seq.clone()).collect();
        seqs.sort();
        let keys = keyset(&c);
        let want = naive_unitigs(&keys, k);
        assert_eq!(seqs, want);
        assert!(seqs.contains(&b"ACGT".to_vec()), "seqs={seqs:?}");
    }

    #[test]
    fn builder_matches_naive_reference_on_random_data() {
        for &k in &[4usize, 5, 6, 8] {
            for seed in 0..20u64 {
                let mut rng = Lcg((seed.wrapping_mul(0x9E3779B97F4A7C15)).wrapping_add(k as u64));
                // 随机基因组 + 重复片段 + 点突变，制造分叉/泡/环
                let mut genome = Vec::with_capacity(160);
                for _ in 0..80 {
                    genome.push(rng.base());
                }
                let repeat: Vec<u8> = (0..12).map(|_| rng.base()).collect();
                genome.extend_from_slice(&repeat);
                genome.extend((0..20).map(|_| rng.base()));
                genome.extend_from_slice(&repeat);
                genome.extend((0..30).map(|_| rng.base()));
                let mut seqs: Vec<Vec<u8>> = vec![genome.clone()];
                for _ in 0..6 {
                    let mut m = genome.clone();
                    for _ in 0..3 {
                        let pos = rng.next() as usize % m.len();
                        m[pos] = rng.base();
                    }
                    seqs.push(m);
                }
                let refs: Vec<&[u8]> = seqs.iter().map(|v| v.as_slice()).collect();
                let c = counter_from_seqs(&refs, k);
                let keys = keyset(&c);
                let want = naive_unitigs(&keys, k);
                let got = builder_unitigs(&c, k);
                assert_eq!(got, want, "k={k} seed={seed}");
            }
        }
    }
}
