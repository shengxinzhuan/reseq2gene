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
  前端是内存表，用全局度数校验可达严格等价；有界内存计数已有 sketch 后端
  （见下文 Bifrost 节），但其集合以概率近似，严格等价路径仍是 memory/bucket；
  接入桶内判定（BCALM2 式）时再改。

### Bifrost（并行 cDBG 构建与索引）

> Holley G, Melsted P. **Bifrost: highly parallel construction and indexing of
> colored and compacted de Bruijn graphs.** *Genome Biology*. 2020;21:249.
> doi:[10.1186/s13059-020-02135-8](https://doi.org/10.1186/s13059-020-02135-8)

- 采用：直接构造 compacted 图（而非先建未压缩图再压缩）的整体路线；
  minimizer 分块 + 桶内并行压缩的工程结构。
- 采用：紧凑计数结构（每 k-mer 定长记录）配合覆盖度统计，供清理阶段使用。
- 曾未采用、现已落地为近似模式：Bloom 预过滤以 `--count-backend sketch`
  实现（双过滤器 First→Second→Promote 门控，见 `crates/reseq-kmer/src/bf.rs`）：
  错误单例只占 Bloom 位（fp=0.01 时 ≈1.2 B/键），精确表只收 ≥3 次确认的
  k-mer。与精确 compact 哈希表（u64 key + u16 count，~10 B/槽）的差别：
  solid 集合可能含 ≈fp 的随机错误 k-mer、极少数 solid 键计数 +1，故默认路径
  仍为 memory 精确表，保证产物字节级可复现；`--max-mem` < 24 GB 时自动切换。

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
  建氨基酸 k-mer 索引，做精确种子 + 聚类投票，更轻量且坐标可直接反推
  （profile 通道在 `--spliced` 一轮重新评估过并暂缓，判据见文末节）。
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

### dupscan：串联/邻位重复的 gang 归并（默认自动；`--dup-backend` 选后端）

> Broder AZ. **On the resemblance and containment of documents.** *Proceedings of
> SEQS*. 1997. doi:[10.1109/SEQUEN.1997.66690](https://doi.org/10.1109/SEQUEN.1997.66690)
>
> Ondov MR, Treangen TJ, Melsted P, et al. **Mash: fast genome and metagenome
> distance estimation using MinHash.** *Genome Biology*. 2016;17:132.
> doi:[10.1186/s13059-016-0997-x](https://doi.org/10.1186/s13059-016-0997-x)
>
> Tang H, Fang X, Shen Y, Wang J, et al. **MCScanX: a toolkit for detection and
> evolutionary analysis of gene synteny and collinearity.** *NAR*. 2012;40:e49.
> doi:[10.1093/nar/gkr1293](https://doi.org/10.1109…1293)

- 采用：MinHash（bottom-k 哈希集合）作为基因级相似度的定容签名（Mash/
  sourmash 一系的"每序列小草图"思想），以及"邻近窗口内比较"这一串联/邻位
  重复定义的操作性收窄——tandem/proximal 本身以坐标邻近为前提，全范围两两
  比较既无必要也违背定义。
- 未采用（内部后端）：all-vs-all ANI/比对矩阵。内部后端只用 DNA k-mer 签名，
  不建蛋白树——串联拷贝的分歧小，17-mer 足矣。
- 该步骤在 `assembly` 中默认执行（internal 后端）；`--no-dup-groups` 关闭、`--dup-groups FILE` 显式覆盖；pan 的每画布分组由 `panloci` 生成（后端在 `panloci --dup-backend` 选）。
- **jcvi 后端（`--dup-backend jcvi`，可选）**：MCScanX/jcvi 式共线性判据以独立
  conda 环境（`environment-jcvi.yml`）经子进程接入，产出同一 TSV 契约。
  比对器用 LAST（`lastdb` + `lastal -u 0 -i3G -f BlastTab`，与 jcvi
  `catalog ortholog` 内部同款参数），但**不走 ortholog 的 anchor 链与 P98
  过滤**——串联拷贝间相似度常 <98%，实测该过滤把 97.6% 的拷贝对清零
  （"0 anchors, Aborted"）；分组用 jcvi `catalog tandem`（MCScan 式邻近判据：
  注释秩窗口 `--tandem_Nmax` + hitlen/evalue 门，self 模式天然限同染色体）。
  包装层还规避了 1.6.6 两处上游缺陷：`tandem` 不认 LAST 的 `#` 注释头
  （KeyError '#'）、零家族时 `max([])` 抛 ValueError——均在契约边界外修掉，
  不改 jcvi 本体。判据宽严与内部后端不同（秩窗口可跨大坐标间隙、比对门更
  宽容），Ref-A 全量对比见 [dup 页](dup.md)；两后端互为敏感性检验，谁也不静默覆盖谁。
- 连通分量成组用并查集 + 凸包域；Jaccard 阈值 0.35 在 2–3% 分歧 × k=17 的
  理论值附近（单拷贝签名对祖先的 J≈0.6，拷贝间 ≈0.43），单测锁定。
- 堆回（pile-back）不做重比对：拷贝间 indel 会破坏无锚平移的保真度，堆回只
  填 N 且冲突位点保留直接证据，全部记账暴露给 manifest（`dup_share`），把
  "共享共识"这一近似如实交给下游而非隐藏。
- **同组豁免（D3）**：等位判定的语义是"同一位点的两条单倍型"，而合并域里
  投影区间归属不同成员拷贝的近同 contig 对是"两个位点的各一条单倍型"，
  不该互删——归属用"单摆放体覆盖 ≥50% + 优势交叠 ≥2× 次者"的保守谓词，
  骑缝/塌缩摆放（真可能是双拷贝合一）判定为二义、不豁免；宁可少豁免也不
  把冗余留下（宁留真拷贝、不留假冗余）。被豁免对同时不写入 `target_het.tsv`，
  这是假杂合暴涨的源头抑制。
- **剂量列（dup_dosage）**：沿用 read-depth CNV 的标准思想（Abyzov et al.,
  CNVnator. *Genome Res*. 2011;21(9):1589–1602.
  doi:[10.1101/gr.121086.110](https://doi.org/10.1101/gr.121086.110)），但深度源
  用**保留摆放 contig 的 k-mer 覆盖均值**（cov_mean，与 λ 同单位）按成员体
  覆盖加权：双等位各 ≈λ/2 → 剂量 ≈1；n 份拷贝塌缩进一条通路 → ≈n；样本缺失
  该拷贝 → ≈0。不做 per-sample 归一化校正（GC/重复校正需要全基因组 read
  映射，超出引导提取的定位范围），列定位为**提示值**而非 CNV 调用。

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

- 精确性依赖 Bloom filter 的假阳性后再校验；默认路径用精确表保证
  recall/precision 可直接度量。`--count-backend sketch` 采用同类思想但方向
  相反：Minia 用 BF *替代*表（查询后校验），我们用 BF *门控*表（≥3 次确认
  才入表），因此表本身就是 solid 集合的充分证据，无需回读校验。

## 未采用的替代方案与工程选型备忘

- **KMC / 外排计数**：KMC 的大规模计数依赖本地高速临时盘的分段外排。
  部署环境只有 NFS 家用存储（无本地 NVMe），外排吞吐反而低于内存表路径，
  故不引入；内存压力改由 sketch 门控（少存）与 `--read-cache disk`
  （少驻留）承担。
- **Count-Min 估计自动 cutoff**：原计划用 CMS 重建"含错误峰"的直方图。
  实现审查发现 `hist::analyze` 的 λ 峰值扫描本就限定 count≥5（错误峰在
  1–3 且被排除），门控表自带的峰即可支撑 cutoff 推导，CMS 属多余组件，
  未实现。
- **mimalloc**（`--no-default-features` 可关）：压 18M 小分配的 glibc 碎片
  与锁竞争，全集实测峰值 -12 GB 中占主要贡献。
- **flate2 zlib-ng 后端**：静态内联构建（经 cc），解压为 count 阶段主瓶颈
  之一；小数据集收益被固定开销稀释，全集收益见 [bench 页性能表](bench.md)。
- **reads 磁盘流式缓存**（`--read-cache disk`）：裸碱基顺序流（非 gzip），
  消费者按解析序回读；对 scaffold/gapfill/local-asm 三个消费者的批边界
  不敏感性有 medium A/B 字节恒等验证背书。

## 与原始 Trinity 代码的关系

`trinity-rust/` 的 diginorm/IRKE/Butterfly/regroup 面向转录组（可变剪接、
表达定量），其图结构与清理逻辑不适用于基因组重测序。本项目仅复用其通用
基础设施的实现思路（FASTA/FASTQ 解析、gzip 处理、计时/内存统计、错误类型），
图构建、计数、压缩、清理、输出均为新实现，并以独立朴素实现对拍验证。

## pangenome 模式：panorth / panloci / assembly --species

- **直系同源引擎：LAST + RBH 自实现（未用 jcvi `catalog ortholog`）**。原型验证
  （work/jcvi_probe，合成 spA/spB 一对 ~3% 分歧基因组）表明 jcvi 1.6.6 的
  `catalog ortholog` 默认锚点判据（P98L0：≥98% 一致性且 ≥0 共线性对）在种内
   haplotype 级别的近缘对上产出 0 anchors 直接放弃——它假设的是物种间共线性
  保守场景。而原始 LAST BlastTab 保留 93.9% 的正确对。故 panorth 只做两步：
  `lastdb -p`（**`-p` 强制**：LAST 默认把所有输入按核酸解释，db.prj
  alphabet=ACGT 即此症状，E1 冒烟曾因此 hit_rows=0）+
  `lastal -f BlastTab`，然后自做 per-query/per-subject best → RBH →
  identity 门（默认 60%）。判定与 jcvi/dupscan 后端共享
  `dupjcvi` 的 env-bin 管道与 `#` 注释头剥离。
- **RBH 的 winner-take-all 局限 → union-find 补全**。两两 RBH 在串联拷贝阵列
  上只保留最优对（次优对被折叠），跨物种串联↔串联会退化 ≤1 条边；panloci 用
  union-find 把"跨种 orth 边 ∪ 种内 dup gang 边"合并成连通分量（pan-locus），
  串连带因此完整闭合（单测/夹具按此拓扑断言）。
- **确定性契约**：边方向全局归一（a<b）、locus 编号按成员最小规范键
  （物种名,seqid,lo,gene）分配——与物种输入顺序无关（置换不变性测试逐字节
  对拍）；`#pan-orth v1`/`#pan-loci v1` 表只追加不改列。
- **跨物种堆回（E3b）= 种内堆回的坐标推广**。donor/receiver 在不同基因组坐标
  空间，映射仍是"各自 5' 锚定 + strand-aware 平移"（donor 基因体的第 k 个
  转录方向碱基 → receiver 第 k 位），只填 N、不覆盖直接证据；借来的碱基带物种
  间分歧，因此 manifest 用独立枚举值 `dup_share=xspecies` 显式标注且优先级低于
  种内 `shared`（同基因内部证据永远先于跨物种借据）。合成 e2e（work/pan_e2e.py）
  以"donor 全画满 vs receiver 假拷贝全 N"钉死语义，并断言借出方切片与单参考
  基线逐字节同（零污染）。

## --phase：F1 分相的互斥归属

- **为什么分数只用 `anchors`**：分相要跨画布可比的单一标量。`len`（摆放长度）
  不可比——同一 contig 在多张画布都可能摆得长（共线性 filler 谁都能接住）；
  `n_regions` 受区域合并粒度干扰（flank 相接即并区）。`anchors` 是唯一在
  dna/protein/pe 三种摆放来源下都有定义、且同进程同 unitigs 切片索引下严格
  可加的计数，聚合语义（跨 region 求和）由单测钉死。
- **归属即 locus 粒度**：`place_contig` 契约保证每条 contig 在每张画布只有
  一条摆放（胜者簇，内部要求 ≥2× 次簇），所以"跨画布 anchors 比大小"就是
  "这条序列更像谁的等位"——真实拓扑里 unitig 在分歧泡处天然断开，共线性
  filler 不进任何 locus 窗口，逐 contig 聚合不会跨位点混票。
- **宁缺毋滥**：并列（含 4 画布全等距 = 共线 filler 特征）与差距不足 margin
  一律 `ambig`，只进 `#phase v1` 表不进任何切片——硬塞归属对下游分型是污染，
  而表可以复核（`--phase-margin` 可在 1–100 重切）。`unplaced` 则相反，随每套
  过滤集重走抽取：互斥竞争消失后可能自发落位（回收），这是"排除"与"回收"
  不对称的由来。
- **lineage 命中阈值 span/10**：邻位 owner contig 的摆放会蹭进本 locus 基因窗
  几十 bp（合成四路夹具实测 37 bp），covered>0 判命中会被这种边缘 bleed
  污染系谱 QC；改为覆盖 ≥ 成员 span 的 1/10 才算"该切片携带该位点"，
  `covered` 列本体仍报原始值。
- **必须整体重走 Phase B 而非事后重画**：gapfill/local-asm 补进的碱基不产生
  placement 记录，任何基于 placement 子集的"重画"都会系统性漏掉补回序列；
  `run_target_phase` 无状态，过滤 unitig 集后整段重放（含 gang/gapfill/
  local-asm）才能得到与共识视图同工艺的纯净切片。共识视图产物
  与不带 `--phase` 的对照逐字节同（夹具第 6 条断言）。
- **判别力下限的解析式**：k-mer 精确匹配下，正确画布与错误画布的 anchors 比
  约 `((1−ε_right)/(1−ε_wrong))^k`。k=25 时两画布分歧差 δ=0.3 pp → ratio≈0.93
  （必 ambig）；δ=2 pp → ≈1.6（margin 1.5 可收）；δ=4 pp → ≈2.7（margin 2 过
  线）。真实低分歧材料实测与合成夹具（intra 4%/cross 12% 全过）分别落在这条
  曲线的两端，互相印证；[phase 页](phase.md)的 margin 建议即由式子出。

## --ploidy：声明倍性的位点召回（不谎报四律）

- **为什么不做 P 套全基因组切片**：自多倍体没有跨 locus 的系谱信息，把 P 套
  "单倍型"沿 contig 链拼出来等于随机连锁——那是谎报的另一种写法。位点级多等位 +
  剂量表（本实现）只在证据覆盖到的列上说话，产物面与 F1 分相（跨画布互斥归属，
  有系谱先验可用）严格分开。
- **剂量门 `d_i ≥ 0.6` 的推导**：沿用 `--min-majority` 的 0.6 多数语义——低于
  60% 份额的簇在列投票层就不配决定共识碱基，也就不配在召回层冒领一条序列。
  与 CNV 断层的 read-depth 下限同理：剂量阈值防的是噪声簇，防不了系统偏差，
  所以又叠了律 3（超报上限）与律 4（自洽）两道闸。
- **λ̂ := q75(有证据位点体域列均深) ÷ P**：声明倍性下"每份一个位点"是最常见
  的合法拓扑，q75 取的就是这档单拷贝读数的稳健上估计；用非零位点避免
  absence 拉低分母。量纲直接落在 k-mer 覆盖（与 `dup_dosage` 同族同量纲，
  两套口径允许 ±0.5 差、文档写明不静默仲裁）。兜底链：≥2 个非零位点 → 
  coverage_peak/2 → 1.0。
- **purge 门的倍性重参数化**：二倍体先验下"等位分支 ≈ λ/2"才像话，故
  `comparable_pair` 用 `cov ≤ 0.7λ` 删 alt 臂——声明 P≥3 时合法等位可携带
  1..P−1 份，按 `λ·(P−1)/P + 裕度` 重开覆盖门。不改默认路径（`polyploid=0`
  时一切逐字节不变，ALL12 守护钉着）。
- **律 4 的池补封顶**：分簇饱和时（Σround = round(D)）池计 0，独立参考等位
  不漏计；分簇不足时池只填差额，交集成分不被双计。两头假 ambig（漏池 →
  缺份假自洽被破；全计池 → 交集双计）都是实测逼出来的：夹具 L1/L4/L6 各钉
  一头。"池 vs 交集在 k-mer 层不可判"是分簇一致阈值 0.995 之下两臂已同簇、
  之上分歧又不足以定份数的直接推论。
- **三条实测教训（调试记录）**：①共线侧翼不入剂量（体域收缩 = flank，合并区
  的基因间段交同源池）；②`TargetRegion.seq` 是摆放列投票的样本共识——同源比对
  必须用参考文件真字节，否则杂合区 N 与等位臂自我相似（ident=1.000）判成纯合；
  ③d_win/标定分母 = 证据覆盖列并集（区间合并），按全窗折算把 4 份读成 1 份，
  铁律 4 全线假阳性。
- **能力边界（实测）**：cleanup `merge_bubbles` 覆盖比 ≥2 删小泡——2:4 之类
  剂量差的小等位在图层面已被塌掉，任何后置召回无法翻案（如实 absence/lowdepth）；
  散点 SNP 型等位在 k 断点处碎成 sub-kb 臂，分簇落回一簇 = collapsed×D。删除
  （PAV）单倍型若两侧共线可锚，会作为"第二条等位臂"被合法召回——那是真证据，
  不是虚增（夹具 L4 首跑的 FAIL 即夹具期望错、不是工具错）。

## --spliced：miniprot 拼接收纳通道（子进程外挂引擎）

> Hauffer C, Li H. **Protein-to-genome alignment with miniprot.** *Genome
> Biology*. 2021;22(1):185. doi:[10.1186/s13059-021-02418-1](https://doi.org/10.1186/s13059-021-02418-1)

- **为什么需要（实测诊断）**：Ref-A 属内批 genes_full 属内波动 4%–56%，且
  missing 基因 100% 零摆放（三个极端样本 3040/3208/3733 个位点 placements 列
  全为 0）——丢点在锚定层：DNA 唯一 k-mer 与蛋白 ≥8aa 连续种子在属内点分歧下
  碎裂，多外显子基因在"整条 contig 一个起点 + 无间隙投影 `pl.start+i`"的列
  投票模型里根本链不起来。"覆盖≥0.9 但 identity<0.9"全批 ≤16 例，排除阈值
  解释。
- **接法 = 子进程外挂**（照 `predict.rs` 外调 python、`dupjcvi.rs` 外调 jcvi
  的先例）：管线只造输入（未摆放 contig ≥ `--spliced-min-contig` × GFF 多
  CDS 拼接翻译的基因蛋白库），只消费输出（PAF+cs 纸带 → 无缺口外显子块）。
  调用制式 `miniprot -t CPU -G <max_intron> contigs.fa proteins.fa`；不重写
  splice-DP。**通道默认开启**（`--spliced` 保留为兼容 no-op，`--no-spliced`
  退出）：引擎预检在 `assembly` 起步即执行、先于输入文件检查，找不到二进制
  → rc≠0 带 `--miniprot-bin` 提示，不静默降级；`environment.yml` 因此钉
  `miniprot=0.18`。双轨逐字节守护（同数据同 FLAGS）：`--no-spliced` 轨对旧
  基线 **ALL12**（旧默认路径零损失）；默认轨独立两跑 13 项逐字节自洽，基线
  `bench/baseline_refA_spliced.md5` 入库；真批兼容臂 `--spliced` ≡ 旧 ON 轨
  摆放层产物 **5/5 逐字节**。三模式统一默认开：pan 逐画布各一趟（各用该画布
  蛋白库）、`--phase` 逐画布覆写 `.spliced.paf`（端到端夹具实测 lineage 零
  改判）、`--ploidy` 剂量四律层不计 spliced 摆放（只影响 presence/列投票层）。
  默认化时在第二只样本（属内批高召回端）复测 A/B：full 20188→20202、
  missing 2104→2069（−35；banner 3944 块 · 731 contig），方向与最难样本一致。
- **cs token 合同（miniprot 0.18-r281 微探针实测，cg/cs/PAF 三方账平，非文档
  推断）**：`:n` = n 个密码子（目标 +3n、蛋白 +n，n 无 3 整除约束——按 n 个
  目标碱基读会 3× 缩水）；`*xyzA`（3 小写+1 大写）密码子替换、块连续；
  `-小写` 样本插入/跳过参考密码子（目标前进 len，len 为 3 倍数则下游可信）；
  `+大写` 样本缺失（蛋白 +1）；`~gt{N}ag` 内含子断块（目标前进 N）；未知
  token 断块且下游蛋白坐标永久不可信（单调、不谎报门）。**反链记录 cs 游标
  起点 = tlen − tend**，tstart/tend 仅是正链包围盒（读错实测平移 −5/−17）；
  mapq 恒 0 不可做过滤；query 蛋白坐标恒升序。全部钉进单测（含一条真实记录
  回归）。
- **不谎报设计**：块仅在 cs 可全账平处切开，块间内含子差显式记账；摆放带
  `qstart` 进同一列投票池，画手只画块内 → 内含子列保持 N、不计 covered；
  真删除位点仍零摆放、status 如实 missing；已被 DNA/蛋白/PE 摆放的 contig
  不重复投影（只救零证据 contig）。`dup_dosage` 跳过 Spliced 防剂量列混口径；
  purge 免疫（其门只清 Dna）。反面教材（夹具钉住）：ref/样本内含子等长时蛋白
  簇可跨内含子合并成假整段 full——列投票几何修不了，这正是 `--spliced` 的
  诚实性论据。
- **profile-HMM（BUSCO 式）通道暂缓的判据**：本轮病症谱是锚定几何（miniprot
  症状域），不是蛋白层不可识别——属内氨基酸分歧远够不到 profile 相对精确种子
  的增量区；且 h3m 需用户自建（多一道建库步骤）、摆放块只有 domain 级精度、
  过不了列投票。若真批 A/B 显示 `--spliced` 后残余零摆放仍是大头且 miniprot
  PAF 连候选映射都没有，即恢复该通道（合同已探明：busco 环境 mafft+hmmbuild
  按基因分建再 cat；domtblout 列 $4=profile 名、$7=E-value、$16–21=包络坐标）。
- **已知行为**：`--phase` × `--spliced` 时每画布重提取会重跑一次 miniprot 并
  覆写该画布的 `*.spliced.paf`（各画布独立摆放结果不受影响）；子进程峰值 RSS
  实测 ~1.5 GB（1.9 MB contig 集 × 4 查询蛋白规模）。
- **pan 裁剪（`--pan-prune`）的 pident 通路**：pident 在 `panloci` 联合查找处
  即被丢弃（`#pan-loci v1` 无身份列），因此分箱不吃 loci 表而直接读
  `#pan-orth v1` 原表（`read_orth`）；契约 pident 是百分数（93.87 式）、
  `--pan-prune-pident` τ 是比例（0.95 式），单位换算在 `compute_prune_plan`
  函数内完成（÷100 后比较，边界含等号由单测钉死）——第一版实现漏了这步换算，
  真文件全边会被判"保守"，夹具跑不出、纯函数单测用契约单位才暴露，记此为
  单位纪律教训。
- **pan 裁剪 × 分类层互斥的实测依据**：lineage 判定恰取"每系恰好 1 个画布
  sp_hit（cov·100 ≥ span·10）"（phase.rs lineage_verdict），画布被裁=证据被
  人为清零=假 0ofN；classify 证据不足时静默退化 winner-take-all（phase.rs
  注释与实现即有 hazard 记录）。两者都在 CLI 层硬报错，不做"能跑但说谎"的
  降级。三分状态 `unevaluated`/`pruned`/`missing` 各自可机读区分：未评估≠
  画布缺席≠零摆放。
- **pan 墙钟结构（G4 曾记为"首画布冷税 ~78×"，G5'/G6 证伪并修正）**：轮换
  声明序 + 分段计时复跑（Ref-B 四画布，同参 `--no-spliced` 轨）显示慢跟随**某
  一张画布的数据**而非声明位置：该画布有 5 个 ≥20 万摆放的串联阵列位点（最大
  801,383），等位 purge 两两序列比对为单线程 O(n²)，该段 4,788.1s 占其 target
  段 ~98%，其余画布 51–107s；"首画布贵"纯属声明序巧合。Bloom 预筛等"冷启动
  预热"假设随该误读一并作废（DNA 扫描实测仅 8–11s/画布）。含义不变的部分：
  **画布数不是墙钟主变量**，按 ×N 外推收益会系统性高估。
- **G6 purge 防爆炸（已入库）**：① 同集跳过——建图阶段已连通分量的 pair 直接
  跳过 `pair_identity`（豁免计数在先、连通性不变 ⇒ 可证逐字节等价；三轨守护
  逐字节复跑为实证），Ref-B 该画布裸跑 5,598.8s 说明**跳过无独立收益**，诚实
  记录；② `--allele-pair-budget`（opt-in，默认 0=逐字节旧行为）：单 region
  pair 扫描数超预算即**整段放弃等位判定、摆放全保**（与 n<2 同语义，宁留勿删；
  半途 union 与豁免计数作废，宁全弃不半信），触顶段计入 `purge_aborted_regions/
  placements`（summary JSON 非零才注入，默认轨零痕迹）。熔断 @1e7 实测：该画布
  purge 4,788.1→28.1s、四画布墙钟 2:04:24→41:22；Phase A 逐字节不变，下游按
  设计漂移。**为何 opt-in 而非默认**：守卫首跑实测 Ref-A 批 2 个合法串联段
  （13,823 摆放）在默认 1e7 触顶、10 个产物漂移——预算按"扫描迭代数"计费对
  廉价拒绝一并记账，会误伤"巨大但便宜"的窗口（Ref-B 某画布的百万摆放段旧实测
  仅 25.2s 即此情形）。观察项（未做）：预算改按"实跑 `pair_identity` 次数"计费，
  可让巨大而便宜的段免熔断、且默认开启或可重新论证。
