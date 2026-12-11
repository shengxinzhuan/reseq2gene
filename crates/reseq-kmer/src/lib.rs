//! reseq-kmer: DNA 2-bit k-mer 编码、精确计数（compact open-addressing）、
//! 直方图/自动阈值估计。为 de novo 二代重测序组装服务（不复用 Trinity 的 U256 编码）。

pub mod bf;
pub mod counter;
pub mod hist;
pub mod sketch;
pub mod kmer;

/// 输入序列类型。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SeqType {
    Fq,
    Fa,
}
