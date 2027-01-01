//! reseq-graph: de Bruijn 图 → unitig → contig 的核心实现。

pub mod allele;
pub mod bucket;
pub mod builder;
pub mod cleanup;
pub mod dupjcvi;
pub mod dupscan;
pub mod gapfill;
pub mod localasm;
pub mod novel_allele;
pub mod output;
pub mod panassist;
pub mod panloci;
pub mod panploidy;
pub mod panorth;
pub mod phase;
pub mod ploidy;
pub mod polish;
pub mod protein;
pub mod scaffold;
pub mod spliced;
pub mod stats;
pub mod target;
pub mod types;
pub mod ukindex;
