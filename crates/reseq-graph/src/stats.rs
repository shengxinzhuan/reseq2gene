//! 组装统计（N50/L50/总长/GC）与 JSON 输出。

use crate::types::Unitig;

#[derive(Debug, Clone, Default)]
pub struct AssembleStats {
    pub k: usize,
    pub num_contigs: usize,
    pub total_len: u64,
    pub max_len: u64,
    pub mean_len: f64,
    pub n50: u64,
    pub l50: usize,
    pub gc: f64,
    pub num_kmers: u64,
    /// 输入 k-mer 计数表统计（由流水线填充）。
    pub solid_kmers: u64,
    pub genome_size_est: u64,
    pub coverage_peak: u64,
    pub min_cov_used: u64,
    // ---- scaffolding（P2；未启用时为零值） ----
    pub scaffolding: bool,
    pub num_scaffolds: usize,
    pub scaffold_total_len: u64,
    pub scaffold_max_len: u64,
    pub scaffold_n50: u64,
    pub scaffold_l50: usize,
    pub scaffold_gap_bases: u64,
    pub placed_contigs: usize,
    pub links_used: usize,
    pub insert_mean: f64,
    pub insert_sd: f64,
    pub insert_samples: u64,
}

pub fn compute(unitigs: &[Unitig], k: usize) -> AssembleStats {
    let mut lengths: Vec<u64> = unitigs.iter().map(|u| u.seq.len() as u64).collect();
    lengths.sort_unstable_by(|a, b| b.cmp(a));
    let total_len: u64 = lengths.iter().sum();
    let (n50, l50) = n50_l50(&lengths);
    let gc_count: u64 = unitigs
        .iter()
        .map(|u| u.seq.iter().filter(|&&b| b == b'G' || b == b'C').count() as u64)
        .sum();
    let num_kmers: u64 = unitigs.iter().map(|u| u.n_kmers as u64).sum();
    AssembleStats {
        k,
        num_contigs: unitigs.len(),
        total_len,
        max_len: lengths.first().copied().unwrap_or(0),
        mean_len: if lengths.is_empty() {
            0.0
        } else {
            total_len as f64 / lengths.len() as f64
        },
        n50,
        l50,
        gc: if total_len == 0 {
            0.0
        } else {
            gc_count as f64 / total_len as f64
        },
        num_kmers,
        ..Default::default()
    }
}

/// N50/L50：长度降序累计到 ≥ 总长一半时的长度与序号。
pub fn n50_l50(sorted_desc: &[u64]) -> (u64, usize) {
    let total: u64 = sorted_desc.iter().sum();
    if total == 0 {
        return (0, 0);
    }
    let mut acc = 0u64;
    for (i, &l) in sorted_desc.iter().enumerate() {
        acc += l;
        if acc * 2 >= total {
            return (l, i + 1);
        }
    }
    (0, 0)
}

/// 手写 JSON（避免引入 serde 依赖）。
pub fn to_json(s: &AssembleStats) -> String {
    format!(
        concat!(
            "{{\n",
            "  \"k\": {k},\n",
            "  \"num_contigs\": {num_contigs},\n",
            "  \"total_len\": {total_len},\n",
            "  \"max_len\": {max_len},\n",
            "  \"mean_len\": {mean_len:.2},\n",
            "  \"n50\": {n50},\n",
            "  \"l50\": {l50},\n",
            "  \"gc\": {gc:.4},\n",
            "  \"num_kmers\": {num_kmers},\n",
            "  \"solid_kmers\": {solid_kmers},\n",
            "  \"genome_size_est\": {genome_size_est},\n",
            "  \"coverage_peak\": {coverage_peak},\n",
            "  \"min_cov_used\": {min_cov_used},\n",
            "  \"scaffolding\": {scaffolding},\n",
            "  \"num_scaffolds\": {num_scaffolds},\n",
            "  \"scaffold_total_len\": {scaffold_total_len},\n",
            "  \"scaffold_max_len\": {scaffold_max_len},\n",
            "  \"scaffold_n50\": {scaffold_n50},\n",
            "  \"scaffold_l50\": {scaffold_l50},\n",
            "  \"scaffold_gap_bases\": {scaffold_gap_bases},\n",
            "  \"placed_contigs\": {placed_contigs},\n",
            "  \"links_used\": {links_used},\n",
            "  \"insert_mean\": {insert_mean:.1},\n",
            "  \"insert_sd\": {insert_sd:.1},\n",
            "  \"insert_samples\": {insert_samples}\n",
            "}}\n"
        ),
        k = s.k,
        num_contigs = s.num_contigs,
        total_len = s.total_len,
        max_len = s.max_len,
        mean_len = s.mean_len,
        n50 = s.n50,
        l50 = s.l50,
        gc = s.gc,
        num_kmers = s.num_kmers,
        solid_kmers = s.solid_kmers,
        genome_size_est = s.genome_size_est,
        coverage_peak = s.coverage_peak,
        min_cov_used = s.min_cov_used,
        scaffolding = s.scaffolding,
        num_scaffolds = s.num_scaffolds,
        scaffold_total_len = s.scaffold_total_len,
        scaffold_max_len = s.scaffold_max_len,
        scaffold_n50 = s.scaffold_n50,
        scaffold_l50 = s.scaffold_l50,
        scaffold_gap_bases = s.scaffold_gap_bases,
        placed_contigs = s.placed_contigs,
        links_used = s.links_used,
        insert_mean = s.insert_mean,
        insert_sd = s.insert_sd,
        insert_samples = s.insert_samples
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn n50_hand_vectors() {
        assert_eq!(n50_l50(&[10, 9, 8, 7]), (9, 2)); // 34 总长, 半=17, 10+9=19≥17
        assert_eq!(n50_l50(&[100]), (100, 1));
        assert_eq!(n50_l50(&[]), (0, 0));
        assert_eq!(n50_l50(&[5, 5, 5, 5]), (5, 2));
    }
}
