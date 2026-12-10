# 方法学文献与取舍

本项目的高效图构建思路来自 compacted de Bruijn graph（cDBG）一族方法。
以下按"直接采用 / 部分采用 / 未采用"标注，并给出原因。

## 直接采用

### BCALM 2（分桶压缩 + Reunite）

> Chikhi R, Limasset A, Medvedev P. **Compacting de Bruijn graphs from sequencing
> data quickly and in low memory.** *Bioinformatics*. 2016;32(12):i201–i208.
> doi:[10.1093/bioinformatics/btw279](https://doi.org/10.1093/bioinformatics/btw279)

- 采用：minimizer 分桶（ℓ 默认 8）→ 桶内压缩 → Reunite 的三段式架构；
  `--count-backend bucket` 即此路径。
- 采用：以"边界唯一候选 + 同一延伸谓词"实现 Reunite 拼接。
- 未采用（P1）：m-compactable 判定与 doubled-k-mer/lonely-end 记账。P1 计数
  前端是内存表，用全局度数校验可达严格等价；有界内存计数（P3）接入后再
  改为 BCALM2 的桶内判定，以避免全局校验。

### Bifrost（并行 cDBG 构建与索引）

> Holley G, Melsted P. **Bifrost: highly parallel construction and indexing of
> colored and compacted de Bruijn graphs.** *Genome Biology*. 2020;21:249.
> doi:[10.1186/s13059-020-02135-8](https://doi.org/10.1186/s13059-020-02135-8)

- 采用：直接构造 compacted 图（而非先建未压缩图再压缩）的整体路线；
  minimizer 分块 + 桶内并行压缩的工程结构。
- 采用：紧凑计数结构（每 k-mer 定长记录）配合覆盖度统计，供清理阶段使用。
- 未采用：Bloom filter（24 bit/kmer）预过滤。P1 用精确 compact 哈希表
  （u64 key + u16 count，~10 B/槽），在 3–30 Mb 规模下内存可接受；更大基因组
  再引入 Bloom 预过滤（见 Minia）。

## 部分采用

### Cuttlefish 2

> Khan J, Kokot M, Deorowicz S, Patro R. **Scalable, ultra-fast, and low-memory
> construction of compacted de Bruijn graphs with Cuttlefish 2.**
> *Genome Biology*. 2022;23:190.
> doi:[10.1186/s13059-022-02743-6](https://doi.org/10.1186/s13059-022-02743-6)

- 采用：unitig 压缩后重算覆盖度统计、按长度输出 contig 的交付形态。
- 未采用：其 MPHF + 紧凑 unitig 数组的极致内存布局（实现复杂度高，
  P1 优先正确性与可验证性）。

### MEGAHIT

> Li D, Liu CM, Luo R, Sadakane K, Lam TW. **MEGAHIT: an ultra-fast single-node
> solution for large and complex metagenomics assembly via succinct de Bruijn
> graph.** *Bioinformatics*. 2015;31(10):1674–1676.
> doi:[10.1093/bioinformatics/btv033](https://doi.org/10.1093/bioinformatics/btv033)

- 采用：tip/bubble 清理策略与"短 dead-end 且低覆盖即删"的判据。
- 未采用：succinct/ succinct-ranked 数据结构（同 Cuttlefish 2 的理由）。

## PE scaffolding

### SOAPdenovo2（insert-based 连接与 gap 估计）

> Luo R, Liu B, Xie Y, et al. **SOAPdenovo2: an empirically improved
> memory-efficient short-read de novo assembler.** *GigaScience*. 2012;1(1):18.
> doi:[10.1186/2047-217X-1-18](https://doi.org/10.1186/2047-217X-1-18)

- 采用：用双端 read 在 contig 上的映射关系推导相对朝向与间隙（insert 均值 −
  映射跨度），按支持数选链。
- 未采用：其多 k-mer / 多文库迭代与纠错流程；P2 只用单 k、单文库，保持实现可验证。

### SSPACE（scaffolding 的工程化基线）

> Boetzer M, Henkel CV, Jansen HJ, Butler D, Pirovano W. **Scaffolding
> pre-assembled contigs using SSPACE.** *Bioinformatics*. 2011;27(4):578–579.
> doi:[10.1093/bioinformatics/btq683](https://doi.org/10.1093/bioinformatics/btq683)

- 采用：只接受唯一/高置信链接、冲突按支持度消解、每 contig 只用一次的约束。
- 强化：本项目额外要求"最佳链接 ≥ 2× 次佳"，宁可少连也不跨越共享重复误连；
  小规模基准上用参考坐标逐连接校验（3 Mb 遮罩数据 600/600、200 kb 数据
  45/45，0 misjoin）。

## 参考引导的基因区提取

### BUSCO（单拷贝直系同源基因 + 蛋白层面比较）

> Simão FA, Waterhouse RM, Ioannidis P, Kriventseva EV, Zdobnov EM. **BUSCO:
> assessing genome assembly and annotation completeness with single-copy
> orthologs.** *Bioinformatics*. 2015;31(19):3210–3212.
> doi:[10.1093/bioinformatics/btv351](https://doi.org/10.1093/bioinformatics/btv351)

- 采用其核心思想：在**蛋白层面**做保守性比较，同义突变不改变肽段，因此比 DNA
  k-mer 更能跨越遗传距离；用"单拷贝/唯一"判据拒绝旁系同源歧义。
- 未采用 HMM profile 与完整 BUSCO 基因集：本项目以参考 GFF 的 CDS 翻译产物
  建氨基酸 k-mer 索引，做精确种子 + 聚类投票，更轻量且坐标可直接反推。
- 与 BUSCO 的区别：BUSCO 评估组装完整性；这里把同一思路用于**招募/定位**
  样本 contig 到参考基因区。

### BLAST+ / tblastn（翻译比对）

> Camacho C, Coulouris G, Avagyan V, et al. **BLAST+: architecture and
> applications.** *BMC Bioinformatics*. 2009;10:421.
> doi:[10.1186/1471-2105-10-421](https://doi.org/10.1186/1471-2105-10-421)

- 采用：核苷酸序列 6 帧翻译后与蛋白库比较的思路；标准遗传密码表与 GFF phase。
- 未采用：完整的 gapped Smith-Waterman/seed-extension。目标是确定坐标而非
  最优比对，k-mer 投票 + 单链聚类已足够，且结果确定、易验证。
- 由此带来的限制：要求一段连续完全相同的肽段（默认 ≥8 aa）；只保留很短保守块
  的远缘同源基因可能招募失败。

### GFF3 / Sequence Ontology

> Stein L. **Generic Feature Format Version 3 (GFF3).**
> [sequenceontology.org](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md)

- 采用：`gene` 优先、`mRNA`/`transcript`/`CDS` 回退的特征层级；`ID`/`Parent`/
  `gene_id` 属性；CDS 的 phase 列。
- 未采用：完整 SO 图遍历与转录本剪接重建。多外显子基因的每个 CDS 片段独立
  翻译入索引，因此跨外显子连接处的肽段不参与锚定（不影响坐标正确性，
  只降低一点灵敏度）。

### Minimap2（种子-链式比对，作为定位思路参考）

> Li H. **Minimap2: pairwise alignment for nucleotide sequences.**
> *Bioinformatics*. 2018;34(18):3094–3100.
> doi:[10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191)

- 采用：种子命中 → 按坐标聚簇 → 取优势链的框架；本项目在 DNA/蛋白/PE 校正
  三处都使用同一"聚类 + 2× 次佳"判据。
- 未采用：base-level 比对与 MAPQ 模型；投影阶段用逐位点投票与多数阈值替代，
  以便在有分歧时保守地填 N。

## 未采用（记录原因）

### GGCAT

> Cracco A, Tomescu AI. **Extremely-fast construction and querying of compacted
> and colored de Bruijn graphs with GGCAT.** *Genome Research*. 2023.
> doi:[10.1101/gr.277615.122](https://doi.org/10.1101/gr.277615.122)

- 其"unitig 直接比对 + 极简索引"路线依赖高度特化的并行串处理；P1 目标是
  可对拍的清晰实现，暂不引入。

### Minia（Bloom filter DBG）

> Chikhi R, Rizk G. **Space-efficient and exact de Bruijn graph representation
> based on a Bloom filter.** *Algorithms for Molecular Biology*. 2013;8:22.
> doi:[10.1186/1748-7188-8-22](https://doi.org/10.1186/1748-7188-8-22)

- 精确性依赖 Bloom filter 的假阳性后再校验；P1 用精确表保证 recall/precision
  可直接度量。P3 处理大基因组时以其作计数前置过滤。

## 与原始 Trinity 代码的关系

`trinity-rust/` 的 diginorm/IRKE/Butterfly/regroup 面向转录组（可变剪接、
表达定量），其图结构与清理逻辑不适用于基因组重测序。本项目仅复用其通用
基础设施的实现思路（FASTA/FASTQ 解析、gzip 处理、计时/内存统计、错误类型），
图构建、计数、压缩、清理、输出均为新实现，并以独立朴素实现对拍验证。
