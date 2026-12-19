//! k-mer 计数直方图分析：主覆盖峰 λ、错误谷底 cutoff、基因组大小粗估。
//!
//! 方法（P1 的简化版，MEGAHIT/GenomeScope 思路）:
//! - λ：在 count≥5 上做 3 点平滑找主峰，再在 [λ-3, λ+3] 且下限 ≥5 内用原始
//!   直方图精修；若在允许区间上单调下降（无内部峰），回退为 solid 区 k-mer
//!   的平均计数，避免低 count 错误峰把 λ 拉到 2。
//! - cutoff = max(3, λ/10)。
//! - genome_size ≈ Σ_{c≥cutoff} h[c]·c / λ（k-mer 实例总数 / 峰覆盖度）。
//!   k-mer 是 canonical 聚合的，正反链同一物理 k-mer 只计一次，故 c 即局部位点深度。

use std::io::Write;
use std::path::Path;

use crate::counter::{CompactCounter, ShardedCounter};

/// 直方图分析只需要"计数直方图 + distinct 总数"，单表与分片表都实现。
#[allow(clippy::len_without_is_empty)] // distinct 数：空表与 1 键表在分析里语义相同
pub trait HistSource {
    fn histogram(&self, max_bin: usize) -> Vec<u64>;
    fn len(&self) -> usize;
}

impl HistSource for CompactCounter {
    fn histogram(&self, max_bin: usize) -> Vec<u64> {
        CompactCounter::histogram(self, max_bin)
    }
    fn len(&self) -> usize {
        CompactCounter::len(self)
    }
}

impl HistSource for ShardedCounter {
    fn histogram(&self, max_bin: usize) -> Vec<u64> {
        ShardedCounter::histogram(self, max_bin)
    }
    fn len(&self) -> usize {
        ShardedCounter::len(self)
    }
}

#[derive(Debug, Clone)]
pub struct HistStats {
    /// 主覆盖峰（count 值）。
    pub lambda: u64,
    /// 自动阈值（solid k-mer 的最低 count）。
    pub cutoff: u64,
    /// 粗估基因组大小（bp）。
    pub genome_size: u64,
    /// count ≥ cutoff 的 distinct k-mer 数。
    pub solid_kmers: u64,
    /// 全部 distinct k-mer 数。
    pub total_kmers: u64,
    /// 全部 k-mer 实例数（Σ c）。
    pub total_instances: u64,
    /// 直方图（下标 = count，末桶溢出）。
    pub histogram: Vec<u64>,
}

pub const HIST_MAX_BIN: usize = 65535;

/// 分析计数表。`max_bin` 之上的 count 并入末桶（只影响展示，不影响 Σ 计算）。
pub fn analyze(counter: &impl HistSource) -> HistStats {
    let hist = counter.histogram(HIST_MAX_BIN);
    let total_kmers = counter.len() as u64;
    let mut total_instances = 0u64;
    for (c, &n) in hist.iter().enumerate() {
        total_instances += n * c as u64;
    }

    // ---- λ: 平滑后（窗口 3）在 count≥5 上的最大桶。 ----
    // 错误 k-mer 会在 count=1..3 形成高桶（0.2% 错误率下甚至超过真实峰），
    // 因此必须排除低 count 区并对峰做平滑，否则 λ 被错误峰带偏。
    let mut lambda = 0u64;
    let mut best = 0.0f64;
    for c in 5..hist.len().saturating_sub(2) {
        let sm = (hist[c - 1] + hist[c] + hist[c + 1]) as f64 / 3.0;
        if sm > best {
            best = sm;
            lambda = c as u64;
        }
    }
    let no_interior_peak =
        lambda == 5 && hist.get(5).copied().unwrap_or(0) <= hist.get(4).copied().unwrap_or(0);
    if lambda == 0 {
        lambda = 1;
    } else if !no_interior_peak {
        // 平滑会把峰展宽：在平台附近用原始直方图精修真正的峰顶。
        // 精修窗口必须保持 ≥5，否则低 count 错误峰（count=2..4）会被重新
        // 选中（真批某高杂合样本 λ=2 即此路径），污染下游覆盖度门控。
        let lo = lambda.saturating_sub(3).max(5);
        let hi = (lambda + 3).min(hist.len() as u64 - 2);
        if lo <= hi {
            let refined = (lo..=hi)
                .max_by_key(|&c| hist[c as usize])
                .unwrap_or(lambda);
            lambda = refined;
        }
    }
    if no_interior_peak {
        // 直方图在允许区间 [5,..] 上单调下降（高杂合/高错误谱，真实覆盖峰被
        // 低 count 桶淹没，如真批某高杂合样本）：以 solid 区 k-mer 的平均计数
        // 作为 λ 的稳健回退（实测 ≈13.8，下游等位门限需此量级才不误杀）。
        let prov_cut = (lambda / 10).max(3) as usize;
        let mut sk = 0u64;
        let mut si = 0u64;
        for (c, &h) in hist
            .iter()
            .enumerate()
            .take(hist.len().saturating_sub(1))
            .skip(prov_cut)
        {
            sk += h;
            si += h * c as u64;
        }
        sk += hist[hist.len() - 1];
        if sk > 0 {
            let mean = (si as f64 / sk as f64).round() as u64;
            if mean >= lambda {
                lambda = mean;
            }
        }
    }

    // ---- cutoff: 错误峰尾与真实峰的边界近似值 λ/10（下限 3）。
    // 实测 0.2% 替换错误、k=25 时错误 k-mer 的计数集中在 <0.1λ，该阈值可去掉
    // 绝大部分错误 k-mer 且保留覆盖度波动下的真实 k-mer。
    let cutoff = (lambda / 10).max(3);

    let mut solid_kmers = 0u64;
    let mut solid_instances = 0u64;
    for (c, &h) in hist
        .iter()
        .enumerate()
        .take(hist.len() - 1)
        .skip(cutoff as usize)
    {
        solid_kmers += h;
        solid_instances += h * c as u64;
    }
    // 溢出桶按 cutoff 计入（对基因组大小估计影响可忽略；保守下限）。
    solid_kmers += hist[hist.len() - 1];

    let genome_size = solid_instances.checked_div(lambda).unwrap_or(0);

    HistStats {
        lambda,
        cutoff,
        genome_size,
        solid_kmers,
        total_kmers,
        total_instances,
        histogram: hist,
    }
}

/// 写直方图 TSV（count, distinct_kmers），便于人工检查峰谷。
pub fn write_histogram_tsv(path: &Path, hist: &[u64], max_count: usize) -> std::io::Result<()> {
    let mut f = std::fs::File::create(path)?;
    writeln!(f, "count\tdistinct_kmers")?;
    for (c, &h) in hist
        .iter()
        .enumerate()
        .take(max_count.min(hist.len() - 1) + 1)
        .skip(1)
    {
        if h > 0 {
            writeln!(f, "{c}\t{h}")?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_counter(counts: &[(u64, u16)]) -> CompactCounter {
        let mut c = CompactCounter::with_capacity_pow2(10);
        for &(k, n) in counts {
            for _ in 0..n {
                c.add(k);
            }
        }
        c
    }

    #[test]
    fn peak_and_cutoff_on_synthetic_histogram() {
        // 构造贴近真实的数据：错误 k-mer 集中在 count=1..4（数量低于真实峰），
        // 真实 k-mer 集中在 count=20；谷底 ≈ count=5（h[5..19]=0）。
        let mut v = Vec::new();
        let mut key = 1u64;
        for _ in 0..100 {
            v.push((key, 1));
            key += 1;
        }
        for _ in 0..80 {
            v.push((key, 2));
            key += 1;
        }
        for _ in 0..60 {
            v.push((key, 3));
            key += 1;
        }
        for _ in 0..40 {
            v.push((key, 4));
            key += 1;
        }
        for _ in 0..500 {
            v.push((key, 20));
            key += 1;
        }
        let c = make_counter(&v);
        let s = analyze(&c);
        assert_eq!(s.lambda, 20);
        // cutoff = max(3, λ/10) = 3
        assert_eq!(s.cutoff, 3);
        assert!(s.genome_size > 0);
        // solid 数 = count≥cutoff 的 distinct k-mer（500 真实 + 60 count=3 + 40 count=4）
        assert_eq!(s.solid_kmers, 600);
    }

    #[test]
    fn refinement_does_not_fall_back_to_low_count_error_peak() {
        // 错误 k-mer 在 count=2 堆出极高桶，真实覆盖峰在 count=6：平滑主峰
        // 取在 6，旧精修窗口 [3,9] 会回头选 count=2；修复后必须留在 ≥5。
        let mut v = Vec::new();
        let mut key = 1u64;
        for _ in 0..10000 {
            v.push((key, 2));
            key += 1;
        }
        for _ in 0..100 {
            v.push((key, 5));
            key += 1;
        }
        for _ in 0..300 {
            v.push((key, 6));
            key += 1;
        }
        for _ in 0..100 {
            v.push((key, 7));
            key += 1;
        }
        let c = make_counter(&v);
        let s = analyze(&c);
        assert_eq!(s.lambda, 6);
        assert_eq!(s.cutoff, 3);
    }

    #[test]
    fn no_interior_peak_falls_back_to_solid_mean() {
        // 单调下降的高杂合/高错误谱（无内部峰）：回退为 solid k-mer 平均计数，
        // 不能停在边界 count=5，也不能被 count=2 的错误峰拉低。
        let mut v: Vec<(u64, u16)> = Vec::new();
        let mut key = 1u64;
        for _ in 0..1000 {
            v.push((key, 2));
            key += 1;
        }
        for c in 3..=50u16 {
            let n = 100 - (c - 3) as usize;
            for _ in 0..n {
                v.push((key, c));
                key += 1;
            }
        }
        let c = make_counter(&v);
        let s = analyze(&c);
        assert!(s.lambda > 5, "lambda={}", s.lambda);
        assert_eq!(s.cutoff, 3);
    }

    #[test]
    fn low_coverage_does_not_panic() {
        let c = make_counter(&[(1, 1), (2, 2)]);
        let s = analyze(&c);
        assert!(s.lambda >= 1);
        assert_eq!(s.cutoff, 3);
    }
}
