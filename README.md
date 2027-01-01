# reseq2gene — 近缘种引导的编码区招募与基因预测

> 🌐 **本文件为优先版本（中文）** · English translation: [README.en.md](README.en.md)

`reseq2gene` 从重测序样本的 Illumina reads 中重建编码区序列，并把结果统一到
近缘物种参考基因组的坐标下。

输入：

- 样本的 Illumina reads（单端或双端 FASTQ，`.gz` 自动解压）；
- 一个近缘物种的参考基因组 FASTA 与基因注释（GFF/GTF）。

工作流程分两步：

1. **assembly（必需）**：先对 reads 做全局 de novo 组装，得到 contig——这一步
   不使用参考序列。然后依据三类证据把 contig 定位到参考注释的基因区：DNA
   唯一 k-mer、蛋白序列锚点，以及默认开启的 miniprot 剪接比对。输出为按参考
   坐标构建的样本伪基因组（`target_pseudo.fa`，无 reads 覆盖的位置为 N）与
   逐基因序列。
2. **predict（可选）**：在样本中保守且完整的基因上训练样本特异的 Augustus
   模型，再对伪基因组做基因结构预测（GFF3/GTF）。`target_pseudo.fa` 是标准
   FASTA，也可以交给其他基因预测工具。

`reseq2gene` 不是全基因组 de novo 组装工具：参考基因组与注释是必需输入，输出
坐标与参考基因组一致，只覆盖参考能够引导到的编码区。

![reseq2gene 原理图](docs/architecture.svg)

## 优势，以及与 Easy353 的差异

常拿来对照的是 **Easy353**（Zhang et al., *Mol Biol Evol* 2022,
doi:[10.1093/molbev/msac261](https://doi.org/10.1093/molbev/msac261),
[github.com/plant720/Easy353](https://github.com/plant720/Easy353)）：它同样
借助近缘物种参考从重测序 reads 中招募序列，但目标不同——Easy353 只回收
Angiosperms353 的 353 个低拷贝核标记用于系统发育；`reseq2gene` 面向全部注释
编码区，输出坐标与参考基因组对齐，并可进一步给出样本特异的基因结构。主要
特点：

- **组装由 reads 决定，参考只用于定位**：contig 完全由 reads 拼接得到，参考
  序列不参与组装，也不会把 reads 不支持的两段连在一起；`target_placements.tsv`
  / `target_alleles.tsv` 逐条记录每个 contig 的锚点、朝向与投票数，可直接
  核查；
- **全注释范围**：按用户提供的 GFF/GTF 逐基因招募（实测 27,381 个基因、482 条
  伪染色体记录 / 356 MB），不受固定标记集限制；
- **蛋白锚点降低对亲缘距离的敏感度**：第二通道用参考 CDS 翻译后的氨基酸
  序列建立 k-mer 索引（默认 5 aa，单条 contig 至少 2 个锚点）。同义替换不
  改变氨基酸序列，因此在 DNA 层面分歧较大的序列仍可能在蛋白层面被识别；效果
  类似于只识别保守结构域、而不比对整条序列，招募成功率对样本与参考的亲缘
  距离不如纯 DNA k-mer 方法敏感，从而减小“近缘全收、远缘全漏”的系统性偏差；
- **默认开启 miniprot 拼接收纳**：第三通道对前两条通道未能定位的 contig
  运行 miniprot，把蛋白序列以剪接比对的方式放回基因组。在属内高分歧（约
  10–25% 点分歧）、多外显子基因的情形下尤其重要：此时前两条通道的锚点容易
  断裂，而 miniprot 能以无缺口的剪接块把 contig 定位到同一套结果中。在最难的
  实测样本上，未招募到的基因数从 3,040 降到 3,001，2,638 个剪接块被纳入，
  耗时与内存变化在噪声范围内（12 m 56 s → 12 m 39 s，+4 MB；口径与解读见
  [docs/bench.md](docs/bench.md)「属内收纳 A/B」节）。用 `--no-spliced` 可
  关闭该通道，关闭后的产物与开启前默认路径逐字节一致。该通道只能重新利用
  已经组装出的 contig；某个位点上没有 contig 时，无法凭空召回序列；
- **默认开启 indel-aware 分段投影**：DNA placement 在 contig 内出现 indel 的
  位置按锚点 offset 拆成多个共线块投影，避免 contig 尾部因内部 indel 整体
  错位、与相邻 contig 拼接时产生人工重复或缺失碱基（`--no-indel-aware-paint`
  可回退旧投影路径）；
- **坐标与参考一致**：伪基因组沿用参考的染色体框架，预测结果可直接与参考
  注释比较、回溯和合并；
- **预测解耦**：同一份 `target_pseudo.fa` 既可使用内置的 Augustus 自训练
  流程，也可使用 ANNEVO / Helixer / Tiberius（GPU）或 miniprot / exonerate
  （蛋白投影）；
- **二倍体感知**：内置等位分组与冗余清理，`--alt-pseudo` 可输出第二套等位
  伪染色体；
- **工程实现**：Rust 单二进制，全部计算并行；conda 固定所有依赖版本。

两类工具在共享步骤（近缘种引导 → 招募 reads → 目标序列）上的差异一览：

| 维度 | Easy353 | reseq2gene |
|---|---|---|
| 目标 | 353 个核标记（系统发育） | 全部注释编码区 + 可选基因结构 |
| 参考形式 | 基因级正形 CDS（从 Kew ToL 抓取或自备），无基因组和注释 | 参考基因组 FASTA + GFF/GTF（必需） |
| 招募机制 | exact 31-mer 哈希过滤 reads → 位点级贪心组装（41-mer，按参考位置加权，非标准加权 dBG） | 全局 cDBG 组装 → DNA 唯一 k-mer、蛋白锚点、miniprot 拼接收纳（默认开启）三通道定位 |
| 分歧容忍 | 依赖 k-mer 完全匹配，分歧增大时灵敏度先下降 | 蛋白层保守结构域式识别 + miniprot 剪接比对（默认开启），属内约 10–25% 点分歧仍可定位 |
| 输出 | 每个基因的序列 | 参考坐标伪基因组 + manifest（+ 可选 GFF3/GTF） |
| 二倍体/等位 | 无（单一共识） | 等位分组 / 清理 / 第二套等位伪染色体 |
| 实现与性能 | Python 多线程（作者报告每物种 <30 min、<10 GB） | Rust 单二进制；计数、分桶、组装、定位全部并行 |

若目标只是“353 个标记做系统发育”，Easy353 更轻量、更专注；若需要在参考坐标下
获得样本特异的编码区序列与基因结构，`reseq2gene` 面向的正是这类需求。

## 最新蛋白交付实测

在 13 个单参考重建样本的 **30× 深度**面板上（只报面板汇总，不列具体样本），
保持 ANNEVO → `gffread -M -y` → BUSCO protein 模式
（`embryophyta_odb10`，1,614 个标记）的下游口径不变，对比原基线与现默认组合（`--indel-aware-paint` + `--fill-gaps`）的结果：

| 指标 | 原基线 | 开启 `--indel-aware-paint` + `--fill-gaps` | 本种参考注释蛋白天花板 |
|---|---:|---:|---:|
| 面板 protein BUSCO Complete（C）均值 | 87.25% | **94.52%**（+7.27 pp） | 97.65% |
| 单拷贝 Complete（S）均值 | 84.92% | **90.98%** | 91.65% |
| 面板内单样本提升/回退 | — | **13 / 0** | — |
| 单样本 C > 90% 的数量 | 5 / 13 | **12 / 13**（单样本增益 +0.7 ~ +13.2 pp） | — |

其中 `--indel-aware-paint` 现已在 CLI 与 `TargetParams::defaults()` **默认开启**；
`--fill-gaps` 与 `--local-assemble` 在单参考 `assembly` 中也已**默认开启**（分别可用 `--no-fill-gaps` / `--no-local-assemble` 关闭；pan 画布需显式给）。`--local-assemble` 在已复核的 4 个样本上相对上一档再带来 +0.1 ~ +0.7 pp 的 protein C 提升；13 样本全量复跑值待补。另提供 opt-in `--fill-self-anchor`（自锚定迭代补洞，
与 `--phase` 互斥）及 `--fill-ref-bait` 参数，细节见
[docs/assembly.md](docs/assembly.md)。注：不同样本的参考本身重复拷贝（BUSCO D）
比例不同，读面板结果时建议将 C 与 S 一起核对。

另提供 **opt-in 备选后处理 `--polish-reads`**（默认关闭，多数样本不需要）：
把 `target_pseudo.fa` 重新比对真实 reads 并用 samtools consensus 修正残留
SNP/小 indel，额外输出独立的 `out.target_predict.fa`（不改原坐标契约）。推荐
只在默认流程蛋白 BUSCO 仍偏低、组装高度碎片化/高重复（如多倍化/WGD）样本上
作为兜底尝试；默认比对器 `minibwa`（可 `--polish-aligner minimap2`）。在高度
碎片化/多倍化的匿名 30× 难样本上，默认流程蛋白 BUSCO C 86.4% → polishing 后
minimap2 91.6% / minibwa 91.0%，端到端耗时 minibwa 约 35 分钟（minimap2 约 48
分钟）。外部依赖不进入主环境，见 `environment-polish.yml`（`conda env create -f
environment-polish.yml`，再 `PATH=$CONDA_PREFIX/envs/reseq2gene-polish/bin:$PATH
reseq2gene assembly ... --polish-reads`）与 [docs/assembly.md](docs/assembly.md)。

## 安装与快速开始

依赖版本由 `environment.yml` 与 `Cargo.lock` 固定：

```bash
./scripts/install.sh
conda activate reseq2gene
reseq2gene --help
```

基本用法：

```bash
# 双端 reads：组装、定位，输出基因区序列与伪基因组
# （重复基因分组默认自动做：internal 后端；--dup-backend jcvi 换外部后端，
#   --no-dup-groups 关闭，--dup-groups FILE 显式覆盖）
reseq2gene assembly reads_R1.fq.gz reads_R2.fq.gz \
    --ref near_species.fa --gff near_species.gff3 -o out

# 可选：基因结构预测
reseq2gene predict out --ref-gff near_species.gff3
```

以 `-o out`（输出前缀）为例，主要产物：

| 文件 | 内容 |
|---|---|
| `out.target_genes.fa` | 每个参考基因对应的样本序列 |
| `out.target_pseudo.fa` | 按参考坐标填入样本序列的伪基因组 |
| `out.target_placements.tsv` | 每条 contig 的定位明细：区域、朝向、锚点数、来源 |
| `out.target_gene_manifest.tsv` | 每个基因的覆盖状态与序列来源（含 dup 分组列） |
| `out.dup_groups.tsv` | 默认自动 dup 分组的明细（`--dup-groups` 显式给定时不写） |

其余产物与参数说明见 [docs/assembly.md](docs/assembly.md)；安装细节见
[docs/install.md](docs/install.md)。

跑完之后，先看两个文件就知道结果好不好：

- `target_gene_manifest.tsv`：每个参考基因一行，`status` 列就是结果——**完整**
  （`full`，覆盖 ≥90%）、**不全**（`partial`，拿到了一部分）、**没拿到**
  （`missing`，没有任何样本序列）；
- 如果开了多倍体（`--ploidy`），`ploidy.tsv` 会给每个位点一个结论——**成对**
  （`recalled`，至少两条可区分的等位分簇）、**纯合塌缩**（`collapsed`）、
  **单一形态**（`single`）、**缺份**（`lowdepth`）、**没证据**（`absence`）、
  **对不上**（`ambig`，读数互相矛盾，不给结论）。只有 `recalled` 位点会写等位
  序列：默认代表视图每对取一条进 `sub1.fa`、一条进 `sub2.fa`（两个文件条数
  相同）；需要全部等位序列时加 `--ploidy-all`，才会额外写 `ploidy_alleles.fa`。
  `collapsed`/`single` 只在 `ploidy_top2.tsv` 留一行元数据，不产生 FASTA 记录。

多倍体判定默认是**基因级**：每个基因一个位点，`ploidy.tsv` 等产物直接以基因名
作为 `region` 列与序列记录名前缀。旧行为按**参考区域**判定——位置相邻、加上
两侧 flank 后重叠的基因会合并成一个区域（本批 28,133 个基因合并成 6,465 个
区域，每区 1–58 个基因、中位 2 个）——需要时加 `--ploidy-regions`（opt-in，见
[docs/ploidy.md](docs/ploidy.md)「旧区域级视图」）；`--ploidy-genes` 已默认、
兼容保留为纯 no-op。

拿一次真实运行举例（默认自动 dup 分组开启、默认基因级 + 默认参考同源池考据）：
基因里完整的 24,926 个（88.6%）、不全的 2,255 个（8.0%）、没拿到的 952 个
（3.4%）；28,133 个基因里成对的 10,670 个（37.9%）——于是 `sub1.fa` 和
`sub2.fa` 各有 10,670 条序列——纯合的 1,933 个、缺份的 5,390 个、没证据的
3,500 个、对不上的 6,640 个。旧区域级（`--ploidy-regions`）口径下，6,465 个
区域里成对 1,160 个、覆盖 2,911 个基因；需要关掉参考同源池考据时加
`--no-ploidy-ref-allele`。怎么逐档核对见 [docs/assembly.md](docs/assembly.md)
「结果怎么读」与 [docs/ploidy.md](docs/ploidy.md)。

关于 `predict`：该步骤可选，也不是默认推荐的首选。有 GPU 时可直接把
`target_pseudo.fa` 交给 ANNEVO / Helixer / Tiberius；只需要快、不要求精确结构
时，可用 miniprot / exonerate 将参考蛋白投影到伪基因组；没有 GPU、但需要较
准确的基因结构时，使用 `reseq2gene predict`。详见
[docs/predict.md](docs/predict.md)。

## 功能导航

功能较多，每一项的细节分别在独立页面中说明；英文镜像见
[docs/en/](docs/en/)，中英页面一一对应。

| 模块 | 用途 | 默认状态 | 文档 |
|---|---|---|---|
| 安装 | conda 固定全部依赖版本，产物为单个可执行文件 | — | [docs/install.md](docs/install.md) |
| assembly 主流程 | 从 reads 组装 contig，再定位到参考基因区，输出基因区序列与伪基因组 | 主线；三通道 + indel-aware 分段投影默认开启 | [docs/assembly.md](docs/assembly.md) |
| 重复基因分组（dupscan） | 注释内串联/邻近重复基因分组，避免重复拷贝在定位时相互干扰 | 默认自动开启（internal）；`--dup-backend jcvi` 换后端，`--no-dup-groups` 关闭 | [docs/dup.md](docs/dup.md) |
| 泛基因组模式 | 联合多套参考画布（panorth / panloci / `--species`），支持按需裁剪画布与 pan 辅助解图（`--pan-graph-assist`：坟场败者延迟裁决 + 期望拷贝数剂量门）；非多倍体输出 pan 代表序列 `pan_pseudo.fa` | 可选 | [docs/pan.md](docs/pan.md) |
| F1 亚基因组分相 | `--phase` 在候选亲本画布间为每条 contig 做互斥归属，按谱系输出各套序列；与 `--ploidy` 互斥 | 可选 | [docs/phase.md](docs/phase.md) |
| 多倍体位点召回 | `--ploidy` 按声明的倍性在特定位点召回多条等位拷贝并给出剂量；默认基因级（每个基因一个 locus，`--ploidy-regions` 回旧区域级）+ 默认参考同源池考据（`--no-ploidy-ref-allele` 关闭），默认输出每对差异最大的一对（sub1/sub2），`--ploidy-all` 写全量等位序列；多画布另有 opt-in `--ploidy-pan` 跨画布联合诊断 | 可选 | [docs/ploidy.md](docs/ploidy.md) |
| 拼接收纳引擎 | miniprot 剪接比对通道；属内高分歧、多外显子基因的主要收纳来源 | 默认开启，`--no-spliced` 关闭 | [docs/spliced.md](docs/spliced.md) |
| predict | 在样本数据上自训练 Augustus 模型并预测基因结构，附 gffcompare 评估 | 可选第二步，非默认推荐 | [docs/predict.md](docs/predict.md) |
| read-backed polishing（备选） | `--polish-reads`：reads 重新比对 + 共识修正残留 SNP/小 indel，额外输出 `target_predict.fa` | 可选/备选，默认关闭 | [docs/assembly.md](docs/assembly.md) |
| 实测与性能 | dup、泛基因组、属内收纳 A/B 实测；运行时间与内存 | — | [docs/bench.md](docs/bench.md) |
| 方法学取舍 | 文献依据、判据来源、暂缓方案与重启条件 | — | [docs/references.md](docs/references.md) |
| 开发 | 测试与静态检查 | — | [docs/dev.md](docs/dev.md) |

## 已知限制

- **依赖近缘种参考与注释**：参考缺失、注释错误，或样本与参考分歧过大时，招募
  与训练集都会受到影响。
- 只覆盖参考能够引导到的编码区；参考之外的区域不在输出中。
- 伪基因组中未被 reads 覆盖的位置保持为 N，对应基因可能只有部分序列。
- 只训练/预测 CDS，不预测 UTR；没有 RNA-seq 时，剪接位点由训练集与序列本身
  决定。
- 低复杂度区和串联重复区缺少区内唯一 k-mer，可能无法锚定或被保守地跳过；
  默认的 dup 自动分组可缓解注释内可检出的串联/邻近拷贝（internal 后端限于
  邻近窗口，更高分歧或窗口外的家族可 `--dup-backend jcvi` 换共线性后端）。
  重复基因群中，覆盖充分的成员共识会填补到覆盖不足的成员（仅填 N 位点）；
  拷贝间真实存在的序列差异无法从短 reads 中区分，manifest 以
  `dup_share=shared` 标记。`dup_dosage` 是依据定位覆盖与 λ 的提示值，未做
  GC/组成校正，不能当作 CNV 调用。
- 样本与参考之间的大片段重排或倒位不做建模：contig 只会放到参考上的对应
  位置。

## 目录

```text
README.md / README.en.md   中英双 hub：定位、安装、导航、已知限制
docs/                      功能文档（中文）；docs/en/ 为英文镜像（页页对应）
docs/references.md         方法学文献与取舍说明
docs/*.svg                 原理与模式图（architecture / pangenome / phase /
                           ploidy / spliced）
crates/reseq-common   FASTA/FASTQ、gzip 嗅探、计时/内存统计
crates/reseq-kmer     k-mer 编码、canonical、minimizer、计数器、直方图
crates/reseq-graph    contig 构建、清理、scaffolding、参考引导基因区提取、
                      蛋白招募（protein）、等位处理、重复扫描（dupscan）、输出
crates/reseq-cli      reseq2gene CLI：assembly 流水线 + dupscan + predict 调度
scripts/              读段模拟、contig/scaffold/target 评估
scripts/predict_genes.py   Augustus 保守训练集筛选、训练、全伪基因组预测
scripts/eval_prediction.py 预测 GFF 与参考注释的 gffcompare 评估
environment.yml            完整环境（Rust 1.96 + Python + miniprot + Augustus + gffread + gffcompare）
environment.predict.yml    精简预测环境（不含 Rust）
scripts/install.sh         conda 环境创建 + cargo build --locked + 安装到环境 bin/
work/                      基准数据与产物（不入库）
```
