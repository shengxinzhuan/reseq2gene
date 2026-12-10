//! 图/unitig 公共类型。

/// 一条 unitig（maximal non-branching path）或清理后的 contig。
#[derive(Debug, Clone)]
pub struct Unitig {
    /// 序列（已按 canonical 方向归一：seq <= revcomp(seq)）。
    pub seq: Vec<u8>,
    /// 成员 k-mer 覆盖统计。
    pub cov_min: u16,
    pub cov_mean: f64,
    pub cov_max: u16,
    /// k-mer 个数（= seq.len() - k + 1）。
    pub n_kmers: usize,
    /// 左端/右端是否为桶边界（Reunite 用；direct 路径恒 false）。
    pub lonely_left: bool,
    pub lonely_right: bool,
    /// 逻辑桶号（direct 路径为 0）。
    pub bucket: u32,
}
