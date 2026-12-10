//! reseq-common: FASTA/FASTQ IO, gzip 嗅探, 阶段计时, 统一错误类型。
//! 本 crate 只保留与组装器无关的通用基础设施（自 trinity-common 精简而来，
//! 去掉了 Trinity 专有的 kmer/U256 编码与 CLI 帮助层）。

pub mod error;
pub mod fasta;
pub mod fastq;
pub mod io_util;
pub mod timer;
