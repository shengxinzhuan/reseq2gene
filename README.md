# reseq2gene — 近缘种引导的编码区招募与基因预测

> 🌐 **本文件为优先版本（中文）** · English translation: [README.en.md](README.en.md)

`reseq2gene` 面向重测序 DNA 数据。给定**近缘种基因组 FASTA + GFF/GTF 注释**，
它先用样本 Illumina reads **全局 de novo 组装**出 contig（组装阶段参考完全
不参与），再以**三通道摆放投影**把序列定位回注释的基因窗口：DNA 唯一 k-mer、
蛋白锚点、以及**默认开启的 miniprot 拼接收纳**——属内高分歧、多外显子场景下
最后这条是主力通道（`--no-spliced` 一键退出）。摆放结果构建样本伪基因组
（`target_pseudo.fa`）；基因结构预测则独立解耦（可选）。

它不是全基因组 de novo 组装工具：参考基因组和注释是必需输入，输出坐标与参考
基因组一致，只覆盖参考能够引导到的编码区。

![reseq2gene 原理图](docs/architecture.svg)

## 优势，以及与 Easy353 的差异

常拿来对照的是 **Easy353**（Zhang et al., *Mol Biol Evol* 2022,
doi:[10.1093/molbev/msac261](https://doi.org/10.1093/molbev/msac261),
[github.com/plant720/Easy353](https://github.com/plant720/Easy353)）：它也用
近缘种参考从重测序 reads 里招募序列，但定位不同轨——它只回收 Angiosperms353
的 353 个低拷贝核标记用于系统发育，我们做全注释的编码区、坐标对齐参考、并可
进一步给出样本特异的基因结构。核心优势：

- **全局 de novo 在前，参考只"定位"不"塑形"**：contig 只由 reads 证据连出，
  参考不参与组装、也无法把不该连的连上；`target_placements.tsv` /
  `target_alleles.tsv` 逐条记录每个 contig 的锚点、朝向与投票数——哪些是图
  上真实跑通的路径、哪些只是被参考引导拼出来的，一目了然，不用替组装"圆谎"；
- **全注释范围**：按用户 GFF/GTF 逐基因招募（实测 27,381 个基因、482 条伪染
  色体记录 / 356 MB），不受固定标记集限制；
- **蛋白锚点 ≈ 结构域识别，压低亲缘偏差**：第二通道用参考 CDS 翻译产物建
  aa k-mer 索引（默认 5 aa，单条 contig 至少 2 个锚点才接受）。同义替换不改
  变肽段，DNA 层面已经"全沉默"的位点仍能在肽段层挂住，效果类似只认保守结构
  域而不比对整条序列——招募成功率对"样本与参考的亲缘距离"远不如 DNA k-mer
  敏感，把"近缘全收、远缘全漏"的系统性偏差压到尽可能小；
- **拼接收纳（第三通道，默认主力）**：主路径**默认**外挂 miniprot 子进程，对
  前两条通道都没放上的 contig 做蛋白→基因组的拼接受纳：属内高分歧（点分歧
  ~10–25%）、多外显子场景里碎种子丢掉的基因以无缺口剪接块进同一列投票池，
  是高分歧端的主要收纳通道——最难样本实测 missing 3,040 → 3,001、2,638 摆放块
  进池，墙钟/内存变化在噪声内（12 m 56 s → 12 m 39 s、+4 MB；口径与诚实降级
  解读见 [docs/bench.md](docs/bench.md)「属内收纳 A/B」节）。`--no-spliced` 一键退出，退出路径产物与开启前
  默认路径逐字节相等（双轨基线钉死）；它把已组装但零摆放的 contig 捡回位点，
  是**收纳器不是召回器**——位点上没有 contig 时任何蛋白层引擎都无中生有不了；
- **坐标系 = 参考坐标**：伪基因组继承参考染色体框架，预测结果可直接与参考注
  释比较、回溯、合并；
- **预测解耦**：同一份 `target_pseudo.fa` 交给内置 CPU Augustus 自训练，或
  ANNEVO / Helixer / Tiberius（GPU）、miniprot / exonerate（投影）均可；
- **二倍体感知**：等位分组与冗余清理，`--alt-pseudo` 输出第二套等位伪染色体；
- **工程化**：Rust 单二进制、全核并行，conda 固定全部依赖版本。

共享步骤（近缘种引导 → 招募 reads → 目标序列）上的差异一览：

| 维度 | Easy353 | reseq2gene |
|---|---|---|
| 目标 | 353 个核标记（系统发育） | 全注释编码区 + 可选基因结构 |
| 参考形式 | 基因级正形 CDS（Kew ToL 抓取或自备），无基因组/注释 | 参考基因组 FASTA + GFF/GTF（必需） |
| 招募机制 | exact 31-mer 哈希过滤 reads → 位点级贪心组装（41-mer，按参考位置加权，非标准加权 dBG） | 全局 cDBG 组装 → DNA 唯一 k-mer + 蛋白锚点 + miniprot 拼接收纳（默认开启）**三通道**定位投影 |
| 分歧容忍 | 依赖 k-mer 完全匹配，分歧增大时灵敏度先掉 | 肽段层"结构域式"识别 + 蛋白 profile 拼接收纳（miniprot，默认），属内 ~10–25% 点分歧仍可落位 |
| 输出 | 每基因序列 | 参考坐标伪基因组 + manifest（+ 可选 GFF3/GTF） |
| 二倍体/等位 | 无（单一共识） | 等位分组 / 清理 / 第二套等位伪染色体 |
| 实现与性能 | Python 多线程（作者报告每物种 <30 min、<10 GB） | Rust 单二进制，计数/分桶/组装/放置全并行 |

只要"353 个标记做系统发育"，Easy353 更轻更专；要"参考坐标下的样本特异基因
结构"，是本工具解决的问题。

软件以 **assembly 一步为主线**，前后各挂一个**可选**扩展：

1. **第一步 assembly** — 用 reads 构建 contig，并通过参考唯一 k-mer / 蛋白
   锚点 / **默认开启的 miniprot 拼接收纳**三通道把 contig 定位到参考基因区，
   输出基因区序列与伪染色体；它的可选前置
   **dupscan**（串邻重复分组，见 [dup 文档](docs/dup.md)）与可选平行
   **panorth / panloci**（泛基因组多参考模式，见 [泛基因组文档](docs/pan.md)）都以
   `assembly` 的参数接入；
2. **第二步 predict（可选，不默认推荐）** — 用参考中保守且在样本中完整的
   基因座训练样本特异 Augustus 模型，再预测整条伪基因组，得到
   `predictions.gff3` / `.gtf`。这是**无 GPU、又需要较准基因结构**时的取道；
   有 GPU 请直接把 `target_pseudo.fa` 交给 ANNEVO / Helixer / Tiberius 等深
   度学习方法，只求快、不要求精确结构则用 miniprot / exonerate 把参考蛋白
   投影过来即可；若主要矛盾是**怕漏基因**（属内高分歧、多外显子），assembly
   阶段默认已开拼接收纳（见 [拼接收纳文档](docs/spliced.md)），剪接块直接进列投票。

```bash
reseq2gene assembly <reads_1.fq.gz> [reads_2.fq.gz] \
    --ref near_species.fa --gff near_species.gff3 -o out
reseq2gene dupscan  --ref near_species.fa --gff near_species.gff3 -o groups.tsv  # 可选
reseq2gene assembly ... --dup-groups groups.tsv -o out                            # 用分组建 gang 域
reseq2gene predict out --ref-gff near_species.gff3   # 可选
```

## 安装

推荐由 conda 环境提供全部依赖，版本由 `environment.yml` 固定：

```bash
./scripts/install.sh
conda activate reseq2gene
reseq2gene --help
```

依赖与版本清单、不用 conda 的纯 cargo 构建、产物位置见
[docs/install.md](docs/install.md)。

## 导航

功能太多，细节各成一页；英文镜像在 [docs/en/](docs/en/)，中英逐节对应。

| 模块 | 一句话 | 默认？ | 文档 |
|---|---|---|---|
| 安装 | conda 固定全部依赖版本，产物单二进制 | — | [docs/install.md](docs/install.md) |
| assembly 主流程 | reads → 全局 cDBG 组装 → 三通道摆放投影，出基因区序列与伪基因组 | 主线，三通道默认全开 | [docs/assembly.md](docs/assembly.md) |
| dupscan / `--dup-groups` | 注释内串邻重复分组，摆放层建 gang 域防误切碎 | opt-in 前置 | [docs/dup.md](docs/dup.md) |
| 泛基因组模式 | 多参考画布联立（panorth / panloci / `--species`），可选画布裁剪 | opt-in | [docs/pan.md](docs/pan.md) |
| F1 亚基因组分相 | `--phase` 互斥归属与系间判定；与 `--ploidy` 互斥 | opt-in | [docs/phase.md](docs/phase.md) |
| 多倍体位点召回 | `--ploidy` 位点级剂量，四律不谎报 | opt-in | [docs/ploidy.md](docs/ploidy.md) |
| 拼接收纳引擎 | miniprot 第三通道，属内高分歧、多外显子场景的主力收纳 | 默认开，`--no-spliced` 退出 | [docs/spliced.md](docs/spliced.md) |
| predict | 参考引导的样本特异 Augustus 自训练 + gffcompare 评估 | 可选第二步，非默认推荐 | [docs/predict.md](docs/predict.md) |
| 实测与性能 | dup / 泛基因组 / 属内收纳 A/B、墙钟与内存实测 | — | [docs/bench.md](docs/bench.md) |
| 方法学取舍 | 文献、判据、暂缓通道与重启条件 | — | [docs/references.md](docs/references.md) |
| 开发 | 测试与静态检查入口 | — | [docs/dev.md](docs/dev.md) |

## 已知限制

- **依赖近缘种参考与注释**：参考缺失、注释错误或样本与参考分歧过大时，
  招募和训练集都会有偏。
- 只覆盖参考能够引导到的编码区；参考外的区域不在输出中。
- 伪基因组中未被 reads 覆盖的位置仍是 N，对应基因可能只有部分序列。
- 只训练/预测 CDS，不预测 UTR；没有 RNA-seq，剪接位点由训练集和序列决定。
- 低复杂度/串联重复区缺少区内唯一 k-mer，可能无法锚定或被保守地跳过；
  `dupscan` + `--dup-groups` 可缓解注释内可检出的串联/邻位拷贝（内部后端限
  邻近窗口，更高分歧/窗口外的可挂 `--backend jcvi` 共线性后端）。堆回共享的是 gang 共识——拷贝间真实存在的差异（不同拷贝已
  走上不同功能轨迹）无法从短 reads 分相，manifest 以 `dup_share=shared` 标记；
  `dup_dosage` 是摆放覆盖/λ 的提示值，未做 GC/组成校正，别当 CNV 调用用。
- 参考与样本间的大片段重排/倒位不建模，contig 只会放到参考对应位置。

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
