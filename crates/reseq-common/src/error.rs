//! reseq-common 统一错误类型。

use thiserror::Error;

#[derive(Debug, Error)]
pub enum CommonError {
    #[error("fasta format error: {0}")]
    FastaFormat(String),

    #[error("fastq format error: {0}")]
    FastqFormat(String),

    #[error("io error: {0}")]
    Io(#[from] std::io::Error),

    #[error("invalid parameter: {0}")]
    Param(String),
}
