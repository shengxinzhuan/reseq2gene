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
  解读见「属内收纳 A/B」节）。`--no-spliced` 一键退出，退出路径产物与开启前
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
   **dupscan**（串邻重复分组，见"串联/邻位重复"一节）与可选平行
   **panorth / panloci**（泛基因组多参考模式，见"泛基因组模式"一节）都以
   `assembly` 的参数接入；
2. **第二步 predict（可选，不默认推荐）** — 用参考中保守且在样本中完整的
   基因座训练样本特异 Augustus 模型，再预测整条伪基因组，得到
   `predictions.gff3` / `.gtf`。这是**无 GPU、又需要较准基因结构**时的取道；
   有 GPU 请直接把 `target_pseudo.fa` 交给 ANNEVO / Helixer / Tiberius 等深
   度学习方法，只求快、不要求精确结构则用 miniprot / exonerate 把参考蛋白
   投影过来即可；若主要矛盾是**怕漏基因**（属内高分歧、多外显子），assembly
   阶段默认已开拼接收纳（见下节），剪接块直接进列投票。

```bash
reseq2gene assembly <reads_1.fq.gz> [reads_2.fq.gz] \
    --ref near_species.fa --gff near_species.gff3 -o out
reseq2gene dupscan  --ref near_species.fa --gff near_species.gff3 -o groups.tsv  # 可选
reseq2gene assembly ... --dup-groups groups.tsv -o out                            # 用分组建 gang 域
reseq2gene predict out --ref-gff near_species.gff3   # 可选
```

## 安装

推荐全部依赖（包括 Rust 工具链）都由 conda 环境提供，版本由
`environment.yml` 固定：

```bash
./scripts/install.sh
# 等价于：
#   conda env create -f environment.yml
#   conda activate reseq2gene
#   cargo build --release --locked
#   install -m 0755 target/release/reseq2gene "$CONDA_PREFIX/bin/"
```

下文命令默认使用环境里的 `reseq2gene`；如果只是本地构建、没有安装，把
`reseq2gene` 换成 `./target/release/reseq2gene` 即可。

`environment.yml` 固定 `rust=1.96.0`、`python=3.11`、`miniprot=0.18`（assembly
默认拼接收纳通道的引擎）、`augustus=3.5.0`、`gffread=0.12.9`、
`gffcompare=0.12.10`；`Cargo.lock` 固定 crate 版本。构建完成后
`reseq2gene` 就在该环境的 `bin/` 下：

```bash
conda activate reseq2gene
reseq2gene --help
```

如果已经有可用的 Rust 工具链，也可以不用 conda 构建：

```bash
cargo build --release --locked
# 可执行文件：target/release/reseq2gene
```

## 第一步：assembly

```bash
# 双端重测序 reads（.gz 自动解压）
reseq2gene assembly \
    reads_R1.fq.gz reads_R2.fq.gz \
    --ref near_species.fa --gff near_species.gff3 \
    --flank 5000 --k 25 --cpu 32 \
    -o out

# 单端 reads
reseq2gene assembly \
    reads.fq.gz \
    --ref near_species.fa --gff near_species.gff3 \
    -o out
```

输入约定：

- 1 个位置参数 = 单端 reads；2 个 = 双端 R1/R2；
- `--ref` 与 `--gff` 必须同时提供；
- `-o` 是输出前缀时产物为 `out.*`；是目录（或以 `/` 结尾）时写入该目录，
  固定名 `reseq.*`。

主要产物：

```text
out.target_regions.fa           每个基因区（基因体 ±flank）的样本序列
out.target_genes.fa             每个基因体的样本序列（按参考基因名）
out.target_placements.tsv       contig → region 的放置/朝向/锚点数/来源
out.target_summary.json         区域数、覆盖、dna/protein 来源统计
out.target_pseudo.fa            伪染色体：按参考坐标填入样本序列，其余 N，前后各 1000 N
out.target_pseudo.gff3          参考基因在伪染色体上的坐标与状态
out.target_gene_manifest.tsv    每基因一行：status/covered/identity/来源
out.target_purged.fa            被清理的等位/冗余 contig（每个 locus 的 alt）
out.target_alleles.tsv          等位组明细（primary/alt、一致性、重叠）
out.target_het.tsv              primary vs alt 的位点差异
out.target_pseudo_alt.*         可选（--alt-pseudo）：按 alt 等位构建的第二套伪染色体
out.contigs.fa                  招募所用的 contig
out.scaffolds.fa                scaffold（有 PE 输入时）
out.assembly_stats.json         contig/scaffold 统计
```

常用参数：

| 参数 | 说明 |
|---|---|
| `--ref FASTA`, `--gff FILE` | 近缘种参考基因组与注释（必需） |
| `--flank INT` | 基因体两侧保留长度，默认 5000 |
| `--k INT` | contig 构建 k-mer，默认 25 |
| `--cpu INT` | 线程数，默认全部可用核 |
| `--target-seed-k INT` | 参考锚定 k-mer，默认 21 |
| `--target-min-anchors INT` | 接受一个 contig 所需最少唯一锚点，默认 2 |
| `--target-min-majority F` | 投影多数阈值，低于该值填 N，默认 0.6 |
| `--max-recall` | recall-first：多数阈值降到 0.34，有覆盖就输出碱基 |
| `--protein-k INT` | 蛋白招募的氨基酸 k-mer，默认 5；0 关闭 |
| `--fill-gaps` | 用 reads 共识填补 region 内仍为 N 的位置（默认关闭） |
| `--local-assemble` | 区域局部组装，填补剩余长缺口（默认关闭） |
| `--pseudo-mode chrom\|region` | 伪染色体组织方式（默认 chrom，坐标=参考坐标+pad） |
| `--pseudo-pad INT` | 伪染色体首尾 N 长度，默认 1000 |
| `--alt-pseudo` | 额外输出第二套等位伪染色体 |
| `--allele-pair-budget INT` | purge 熔断（opt-in，默认 0=不限/旧行为逐字节）：单 region 等位 pair 扫描超预算即放弃该段判定、摆放全保（宁留勿删）；百万级串联阵列画布建议 10000000 |
| `--dup-groups TSV` | 串联/邻位重复分组（`dupscan` 产物）：同组基因并为一个共识域再堆回 |

`--contigs FASTA` 可跳过重新构建 contig，直接载入已有 `out.contigs.fa` 重跑
基因区提取；`--links TSV` 用于恢复 PE 连接。

## 串联/邻位重复：dupscan + --dup-groups

参考注释里挨得很近的近同拷贝（串联三拷贝、隔壁一个复制基因这类）会让逐位点
各自投票的画布出问题：两个拷贝的锚点证据几乎相同，同一位点收到两版"都对"的
碱基 → 多数不过半就填 N、假杂合位点暴涨，等位清理还会把真旁系当冗余 purged
掉。`dupscan` + `--dup-groups` 的解法是**先归并再招募、招募完堆回**：

```bash
reseq2gene dupscan --ref ref.fa --gff ref.gff3 -o groups.tsv
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz --ref ref.fa --gff ref.gff3 \
    --dup-groups groups.tsv -o out
```

- **dupscan**（内部后端，确定性，无外部依赖）：GFF CDS 聚成基因 → canonical
  DNA k-mer（默认 17，容忍 2–3% 分歧）bottom-32 MinHash 签名 → 只在"同染色体
  + 邻近窗口（10 基因 / 500 kb）"内两两比较 Jaccard → 连通分量成 gang，间隙
  ≤ 50 kb 记 tandem 否则 proximal；成员沿注释层级解析回 gene 名。全基因组
  远端共线性不在内部后端范围（可挂 jcvi 之类外部后端产出同契约文件）。
- **消费**：gang 成员的基因区在参考坐标上并为一个凸包域画布（为保持 k-mer
  全局唯一计数，与域相交的邻居区一并吸入、照常输出但不算成员）；投影、补洞、
  局部组装都在域级做，各成员照常切片，坐标体系不变。全部结束后再做一次**堆
  回**：覆盖最足成员的基因体共识按 5' 锚定平移、只填 N 地复制给覆盖不足的兄
  弟——不重比对，indels 造成的错位停在 N，manifest 用 `dup_group` /
  `dup_share`（direct / shared / none）如实记录每个基因的序列来源。
- **gang 级相位**：等位清理（purge）只在合并域内比较"同一位点的两条等位"，
  而合并域里投影区间各自归属**不同成员拷贝**的 contig 对（判定：单条摆放覆盖
  该成员体 ≥50% 且优势交叠 ≥2× 次者）不再互相 purge——这正是塌缩串联区假杂合
  的源头。manifest 相应追加 `dup_hap`（携带该成员 primary 摆放的 contig 号，
  同号 = 同一份共识来源）与 `dup_dosage`（成员体上保留摆放的 k-mer 覆盖均值 /
  样本 λ：双等位 ≈1，n 拷贝塌缩 ≈n，样本缺失该拷贝 ≈0；λ 未知输出 `-`）。

实测（匿名代号 Ref-A 的真实参考，386 Mb / 27,381 基因，同一 PE150 数据，`--cpu 64` 全功能）：
dupscan 耗时 **1.5 s / 524 MB**，检出 **368 个 gang（tandem 317 / proximal
51）涉及 795 个基因（3.0%）**。开启 `--dup-groups` 后总墙钟 **15 min 28 s /
43.2 GB**（默认路径守护轮 16 min 07 s，12 项冻结 md5 **全同 ✓**）：region
7,060 → 6,811（吸收邻居区 67），placements **+17,512**（近同拷贝区不再因跨
拷贝歧义丢锚），覆盖总量 **+2.51 Mb**；成员基因 `full` 467 → **586**、
`missing` 28 → **15**，覆盖合计 **+84,815 bp（+5.3%）**，堆回为 **359 个成员
借得 140,216 bp 共识**（`dup_share=shared`）。局外 26,586 行中 778 行（2.9%）
覆盖变化 ±1 bp～数百 bp 不等——来自吸收区共画布与 contig 跨域择优的正常重
分配。D3 三件实测：**剂量列 795/795 成员有值**，中位 **0.88**、p95 **2.34**，
**51 个成员剂量 ≈0**（样本缺失的拷贝——正是"堆回+提示列"要暴露的形态）；
`dup_hap` 标注 17/795（其余成员的摆放不足以形成"单摆放覆盖体 ≥50%"的主导
判定，宁缺勿错）。**同组豁免在 Ref-A 上触发 0 次**，机制如实报告：等位比较门
（重叠 ≥0.8×短者）几乎只在同槽位摆放之间进行，而 Ref-A 的串联拷贝 contig 多为
跨拷贝塌缩的骑缝摆放（主导判定=二义，按设计不豁免）——gang 轮相对基线的
purged +117 / het +400 因此仍在**同槽位歧义**范围内，解法是"拷贝私有 k-mer
起源归属"（D3b 候选）；豁免机制本身由单测与合成 e2e 钉死语义，在拷贝间距
小、contig 长的物种上即有牙齿。

### 可选 jcvi 后端（`--backend jcvi`）

内部后端只看"同染色体 + 邻近窗口"，更高分歧或窗口外的旁系扩张可以走外部
共线性证据（独立环境，`environment-jcvi.yml`：jcvi + LAST）：

```bash
conda env create -f environment-jcvi.yml
reseq2gene dupscan --ref ref.fa --gff ref.gff3 -o groups.tsv \
    --backend jcvi --jcvi-python $CONDA_PREFIX/envs/reseq2gene-jcvi/bin/python
reseq2gene assembly ... --dup-groups groups.tsv -o out     # 下游用法完全不变
```

分工：LAST 做 CDS all-vs-all（与 jcvi ortholog 同款参数，但**不**走它的
P98 anchor 过滤——串联拷贝间常 <98%，该过滤会把证据清零）；jcvi
`catalog tandem` 以 MCScan 式邻近判据分组（注释秩窗口 + hitlen/evalue 门）；
本项目负责安全 id 映射、tandem/proximal 坐标分类与 min_sim 补全（内部
MinHash 签名），输出与内部后端**同一 TSV 契约**，消费链零改动。合成夹具上
双后端判出的 gang 逐字节一致。

Ref-A 全量实测（同一数据）：jcvi 后端 dupscan 仅 **24.3 s**，判出 **1,724 个
gang（tandem 1,438 / proximal 286）涉及 5,346 基因（20.1%）**——秩窗口 +
比对门的判据明显比内部后端的邻近窗口宽（368 / 795）。下游照常消费该 TSV：
默认路径 12 项冻结 md5 **全同 ✓**；gang 轮 **17 min 31 s / 43.4 GB**，
region 7,060 → 5,495（吸收 266），成员覆盖合计 **+529,645 bp**，`full`
4,425 → 5,022、`missing` 69 → 27，堆回 **1,723 个成员借得 759,834 bp 共识**
（internal 口径为 359 / 140,216），剂量中位 1.35。值得注意：**internal 成员集
（795）是 jcvi 成员集（5,346）的严格子集**，jcvi 多圈进的 4,551 基因在覆盖
指标上无一退化，但其间的误并由参考本身无从验证。定位据此：**internal
是严格默认，jcvi 是高召回选项**，两者产出同一契约、可互换可对照。

三版伪基因组的下游全集评测（ANNEVO + BUSCO 三路对比）见"实测 · dup 分组全集
评测"：**补回有向、无假重复副作用**。

## 泛基因组模式：panorth / panloci / assembly --species

![reseq2gene 泛基因组模式图](docs/pangenome.svg)

单参考只能召回"这份参考看得见"的基因；手里有几套近缘基因组时，它们互为证据
才符合事实——某个基因组缺掉或塌缩的拷贝，可以从同 pan-locus 的别的基因组的
摆放证据借到底座（PAV 填洞 + 剂量对齐）。模式分三条命令：

```bash
reseq2gene panorth --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 -o orth.tsv
reseq2gene panloci --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 --orth orth.tsv -o loci.tsv
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz \
    --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 --pan-loci loci.tsv -o out
```

- **panorth**：每物种抽基因级蛋白（最长异构体，注释层级解析复用现有实现）→
  两两 LAST（`lastdb -p` 蛋白库 + `lastal -f BlastTab`，N(N−1)/2 对并行）→
  双向最佳 RBH（赢家通吃：互为最佳才保留，pident 默认 ≥60）→ `#pan-orth v1`
  契约。不依赖 jcvi：其 ortholog 的 P98 锚点过滤在 ~3% 分歧的近缘对上会把证据
  清零（docs/references.md 有证伪记录），而 RBH 本身只需 LAST。
- **panloci**：union-find 合并跨物种 RBH 边（orth）∪ 种内 dup gang 边（复用
  dupscan，`--dup-backend internal|jcvi`）∪ 孤儿基因自成一座 → `#pan-loci v1`
  （`locus_id species gene seqid lo hi src`）+ `*.stat.tsv` PAV 视图。L 编号按
  （首现物种输入序, seqid, min lo）全序，**物种输入置换不变**（单测钉死）；单
  物种输入退化为 dupscan gangs。
- **assembly --species**：Phase A（count→unitig→scaffold）仍参考零参与、只做
  一次；Phase B 逐物种建画布（k-mer 索引按物种分片，保住"全局唯一计数"语义）；
  Phase C 跨物种堆回——成员在其画布覆盖 < max(100 bp, 体长/2) 时，从同 locus
  覆盖最足（≥ max(100 bp, 供体体长/2)）的**它物种**成员把画布体经 5' 锚定、
  strand-aware 平移移植进来（仍只填 N、不重比对），manifest 记
  `dup_share=xspecies`（优先级 shared > xspecies > none > direct）；Phase D 输
  出按物种切片 `out.<sp>.target_*`（与单参考产物字节形兼容，没借东西的物种与
  单参考逐字节同）+ 总表 `out.pan_locus.tsv`（locus × 物种 → gene / share /
  covered / copy，缺席 = MISSING）。单元素 `--species` 为旧 `--ref/--gff` 的糖，
  默认路径零改动。
- 合成端到端夹具 22 条断言全过：缺拷贝的物种靠同 locus 他物种成员借得
  `dup_share=xspecies`、覆盖 >1,000 bp，而证据充足的一侧与单参考基线**逐字节
  同**（零污染）。

实测（匿名代号 Ref-B 的四套近缘单倍型基因组，各 ~300 Mb / ~27k 基因）：
panorth 六对 **1 min 53 s / 峰值 7.6 GB**，产出 **122,920 条 RBH 边**；
panloci **18.0 s / 0.67 GB**，得 **25,189 个泛基因座**——**78%（19,654）四套
齐全**（单倍型对间近似 1:1，形态符合预期）、**22%（5,535）PAV**、含多成员位
点 22,791 个。端到端（系内一份样本 reads，全功能开关）：单参考基线 **13 m
02 s**，四画布 pan **1 h 48 m**（Phase A 仍一次；Phase B 墙钟大头不在画布位置，
而在**某一张画布数据特异的 purge 爆炸**——归因修正与 `--allele-pair-budget`
熔断见下文，同开关复跑熔断后 **41 m 22 s**），
峰值内存两者同为 **33.8 GB**（pan 无增量）；pan 的系内画布切片 missing 基因
**197 → 29**、摆放覆盖 **+0.82%**，四切片各借回 103–202 个基因（manifest
口径）——完整性端
ANNEVO + BUSCO 评测见"实测 · 泛基因组 A/B"。

### 画布裁剪：--pan-prune（opt-in）

拼接收纳默认开启之后，pan 的不可替代处收窄为**私有基因与高变异位点**：保守且
锚画布已经摆好的位点，逐画布重复摆放看起来是纯重复劳动。`--pan-prune` 省下
这层劳动——锚画布全量先跑，其余画布只真跑差异子集。注意它省的是**非锚画布的
重复投影**，而真批实测（下文 + 归因修正）表明 pan 的墙钟大头在某张画布数据
特异的 purge 爆炸、不在这层重复上，所以裁剪按 opt-in 提供、暂不转默认：

```bash
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz \
    --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 \
    --pan-loci loci.tsv --pan-prune --pan-orth orth.tsv -o out
```

- **分箱**（纯函数 `compute_prune_plan`，单测钉死）：对每画布 X≠锚、每 locus，
  **全量跑当且仅当**踩中任一条——X 上成员数 ≠1（剂量语义）/ locus 任意处含
  dup 边（结构不稳）/ X 成员到锚成员无 pident ≥ τ 的 RBH 边（分歧大或私有，
  正是 pan 本职）/ 锚画布该 locus covered=0（锚没摆上，别的画布必须自己试）。
  τ = `--pan-prune-pident`（默认 0.95，[0.5,1.0]；`#pan-orth v1` 的 pident 是
  百分数，函数内换算成比例再比，边界含等号单测钉死）；
- **诚实记账**：被裁位点在该画布 manifest 出 `status=unevaluated` 行
  （covered/identity 均 `-`，**≠missing**：未评估，非无证据），pan 总表 cell 出
  `pruned` token（`pruned` / `absent` / `missing` 严格三分），summary JSON 注入
  `pruned_regions` 键（裁剪基因数，与 unevaluated 行数自洽）。裁剪画布的
  regions.fa 里没有这些位点——该画布产物 = 差异子集 + unevaluated，不是完整
  画布；锚画布与未裁画布逐字节零污染（夹具全套 md5 断言）；
- **组合边界**：与 `--phase` / `--ploidy` **互斥硬报错**——分类层（0ofN 判定、
  剂量四律）吃每画布完整摆放证据，裁剪画布会造出假 0ofN / 假剂量；锚默认
  `--species` 声明序第一幅，`--pan-anchor` 可换；伴侣旗标缺主旗标即报错；
- **回归**：不开裁剪逐字节不变；τ=1.0（一切必"保"）零裁剪 ≡ 未裁剪全套产物
  逐字节（夹具正对照）。
- **真批 A/B（Ref-B 四画布，--no-spliced 轨隔离裁剪变量，其余开关同 pan 基线
  12-11）**：簿记端全部对上——RBH 边 pident ≥95% 占 **99.4%**（122,133/122,920，
  τ=0.95 与这批单型数据匹配，默认不动）；三个非锚画布各裁 **86.3% / 88.1% /
  88.5%**（19,368 / 20,071 / 19,829 基因，锚画布 0），pan 表 `pruned` 格与
  manifest `unevaluated` 行 1:1 全等（共 59,268），JSON `pruned_regions` 自洽；
  OFF 臂四画布全套产物与 12-11 基线**逐字节相同**（33/33 文件）。留存行核对
  （剔除 region 列）：某非锚画布留存 31,003 行中 9,352 行有字段漂移（30.2%），源头
  是被裁基因改变画布留存集后 **region 合并窗口（flank 5000）随之变化**的连带
  语义漂移，判定分布净 +40 行向更完整——"留存行逐字节不变"只在裁剪集不触碰
  合并区时成立，真批语义是**等价而非逐字节**。墙钟端：off 3 h 54 m 46 s / on
  2 h 24 m 01 s（峰值内存两臂同 32.24 GB），但差值 5,445 s 分解下来 **4,956 s
  全在锚画布**（裁剪从不触碰锚；两臂锚画布同工不同墙钟，off 撞上了他人在场的
  竞争窗口，其 target 段 10,389 s 对干净基线 3,937 s、on 臂 5,571 s），裁剪真正
  省下的是非锚画布的 −613 s（≈ −33%）——**墙钟收益未在本批复现为全局收益**；
- **为什么墙钟省不动（归因已修正；此前"首画布冷税 ~78×"的说法是误读）**：把
  声明序轮换（最慢画布垫底）+ 分段计时复跑，同一批数据里 **3,937s 量级始终跟着
  那一张画布走、与声明位置无关**——它贡献 5 个 ≥20 万摆放的串联阵列位点（最大
  801,383 条），等位 purge 的两两序列比对是单线程 O(n²)，光这段就烧 **4,788 s**
  （占该画布 target 段 ~98%）；其余三张画布 target 全程 51–107s。此前"首画布
  贵"只是那张画布碰巧按声明序排在最前。裁剪的定义域（非锚画布的重复投影）本就
  是便宜部分，结论"裁剪买不到全局墙钟"不变，但病灶改写成**单画布数据特异的
  purge 爆炸**。对症补丁（G6，已入库）两条：① 同集跳过（无条件、可证逐字节
  等价：已同分量的 pair 不再烧序列比对；本批实测**无独立收益**——关掉熔断裸跑
  该画布 purge 5,598.8s，与原 4,788s 同量级）；② **purge 熔断**
  `--allele-pair-budget`（opt-in：单 region pair 扫描超预算即放弃该段等位判定、
  摆放全保，宁留勿删，summary 记 `purge_aborted_regions/placements`）。熔断
  @1e7 同参复跑：该画布 purge **4,788.1 → 28.1 s**、target **4,867.9 →
  88.7 s**、四画布墙钟 **2 h 04 m → 41 m 22 s**（<1 h 兑现）；Phase A 产物
  逐字节相同，触顶段每画布 3–6 个、摆放全保令 placements/purged 下游按设计
  漂移（最大一段保留 269 万条）。默认 0=不开同样是实测钉的：Ref-A 守卫批 2 个
  合法串联段（13,823 条摆放）在 1e7 触顶——默认开启会破坏产物基线；熔断是给
  病态阵列画布的刀，不是默认行为。

### F1 亚基因组分相：--phase

![reseq2gene F1 分相模式图](docs/phase.svg)

类群是 F1（异源四倍体样、只有两套遗传信息）时，pan 共识视图反而是障碍：它把
两条系等位的证据互相借用。`--phase` 把视图反过来——**每条 contig 唯一归属**，
给每张画布出一套纯净切片：

```bash
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz \
    --species c1=g1.fa:g1.gff3 --species c2=g2.fa:g2.gff3 \
    --species c3=g3.fa:g3.gff3 --species c4=g4.fa:g4.gff3 --pan-loci loci.tsv \
    --phase --phase-lineages S1=c1,c2 --phase-lineages S2=c3,c4 -o out
```

- **判据**：同一条 contig 在各画布摆放记录（dna/protein/pe）的 `anchors` 合计
  互比；独摆、或头名 ≥ `--phase-margin`（默认 2）× 次名 → `owner:si`；并列 →
  `ambig:tie`，够不上 margin → `ambig:margin`，二者**只出表不出序列**；零证据
  → `unplaced`，随每套过滤集重拼（摆放竞争环境变了可能落位回收）。归属性
  判定即 locus 粒度：unitig 在分歧泡处天然断开，共线性 filler 不投票；
- **产物**：`out.<sp>.phase.target_*` 全套（各用亲本自己的坐标；跨系借用禁用，
  PAV 位点如实全 N）+ `out.phase.tsv`（`#phase v1`：contig/归属/ratio/逐画布
  anchors+len，全量可溯源）+ `out.phase_locus.tsv`（同 pan 总表细胞 + `lineage`
  判定列，命中阈值 = 覆盖 ≥ span/10，防邻位摆放的窗口边缘 bleed 假命中）；
- **QC**：`--phase-lineages 系=画布,…` 给出系谱先验（如 F1 的每 locus 每系恰中
  1），横幅直接报"恰中 1 系 N / 总 locus"；系的成员是画布名的任意组合，按谱系
  定义即可；lineages 是可选 QC 标注，不影响出片，系属定义改动可从
  `out.phase_locus.tsv` 的 covered 列离线重算，无需重跑；
- N 路通用（2–8 张画布，二分场景即 N=2）；共识视图（不带 `--phase`）逐字节
  零回归。合成四路 F1 夹具 14 条断言全过：owner 明确位点、串联双拷贝两系切片
  各取一份（`S2of2` 被点名）、等距位点 `ambig:tie`、系内 4% 分歧下 ratio 1.93
  → `ambig:margin` 逐出、真 PAV 全 N 且共识视图照常 xspecies 回填（借用只在
  pan 视图）。

实测一（Ref-B 四套 × 一份系内样本 reads，cpu32：墙钟 **2 h 48 m**、峰值
**32.2 GB**，约为共识 pan 跑的 1.6 倍）：**切片纯净度全部兑现**——四套 phase
切片 `dup_share=xspecies` **清零**，manifest full 基因只少 0.4–1.0%（系内画布：
22,344→22,230），窗口内摆放量 8.7M→0.8–1.2M，被逐出的几乎全是基因窗外的无
判别力碎片；`lineage` 列按谱系定义同时给出逐位点的可信清单。

实测二（某近缘种杂交 F1 群体，父母本全基因组输入）：群体内**杂合个体**的
contig 归属率 **69%**，且 margin 从 1.2 扫到 3 曲线**几乎持平**（69→59%，归属
者全是强信号）；同批**亲本与回交个体**同样 reads 只有 **39%**、曲线随 margin
陡降（39→25%）——杂合/纯合基因组的分相指纹清晰可分，据此还可对群体做 F1 与
回交背景的指纹分层。分相可分位点数随亲本分歧加大而上升（判别力解析式见
docs/references.md）；此类低分歧材料可用 `--phase-margin 1.2–1.5` 换回收。
共识视图在两种场景下都保持逐字节零回归，两套结果一并交付。

### 多倍体位点召回：--ploidy

![reseq2gene 多倍体位点召回模式图](docs/ploidy.svg)

默认管线的一切倍性判断都按二倍体先验做。给定声明倍性 `P`（3–16；自四倍体、
合成多倍体等），`--ploidy` 在每个参考位点按 `P` 做**等位召回**：同一 locus 可以
给出多条可区分等位拷贝及各自的份数读数，但**不谎报**——k-mer 层能证明"这个位点
有几份、可区分的形态各有几份"，证明不了"序列完全相同的几份各自长啥样"。四条铁律：

1. **序列相同不可分**：共识一致的拷贝（含参考等位）塌成一个分区，记
   `collapsed×m`——覆盖度证明份数，证明不了各自的序列，绝不把同一序列复制多份
   冒充分型数；
2. **剂量门槛**：独立分簇须剂量 `d_i = 体域列均深 ÷ λ̂ ≥ --ploidy-min-dosage`
   （默认 0.6）才计独立拷贝。λ̂ 自校准：有证据位点体域列均深的 q75 ÷ P，直接
   落在 k-mer 覆盖量纲，无需已知单拷贝深度；
3. **不得超报**：位点总读数 `> P+0.5` 即判 `ambig`；分簇最多 `P` 个，
   `Σ round(d)` 也不得超过 `P`；
4. **剂量自洽（池补封顶）**：分簇取整和与位点总读数 `round(D)` 相差 ≥ 2 →
   整位点 `ambig`。差额中"能比对到参考等位却进不了任何分簇"的部分按同源池入账——
   但 k-mer 层分不开"参考等位就是某分簇的交集"与"参考等位独立成份"，所以池只
   补到总账差额封顶（池补封顶），宁封顶也不虚构可分拷贝。

判定六档：`recalled`（≥2 条可分簇，出序列）、`collapsed`（可分形态少于份数，
塌缩共识一条）、`single`（1 形态×P 份）、`lowdepth`（缺份如实降级）、
`absence`（零证据）、`ambig`（不自洽）。`out.ploidy.tsv`（`#ploidy v1`，13 列：
逐簇 `A1:d1.96;A2:d1.96`、位点总剂量、判定、het 位点数、direct/purged 证据计数、
同源池剂量）收全部位点，`out.ploidy_alleles.fa` 只收 `recalled`。

用法（单参考与泛基因组多画布都支持——pan 下画布只当坐标锚，四律逐画布独立
成立）：

```bash
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff --ploidy 4 -o out
reseq2gene assembly reads.fq.gz --species c1=r1.fa:g1.gff --species c2=r2.fa:g2.gff \
    --pan-loci loci.tsv --ploidy 4 -o out   # 逐画布 out.<sp>.ploidy.tsv + 全画布单 fasta
```

- 与 `--phase` 互斥（跨画布互斥归属与画布内倍性召回是正交机制，各管各的）；
  二倍体即默认管线，`--ploidy 2` 被拒；
- **旁路承诺**：`--ploidy` 不改动 `target_*` 任何字节（只在 summary JSON 追加
  `ploidy_*` 键），默认路径零侵入（ALL12 守护实测）；
- pan 模式等位记录名带 `{sp}_locusN_Ai` 画布前缀，坐标/seqid 各用各画布。

实测（合成四倍体 6 位点夹具，每拷贝 6× reads、k=25，λ̂ 自校准读数 5.15；
夹具全程墙钟 0.10 s、峰值 ≈0.10 GB）：

| locus | 拓扑 | 判定 | 读数 |
|---|---|---|---|
| L1 | 块分歧双等位 2:2 | `recalled` n=2 | 各份 1.96 / 1.96，het 460 |
| L2 | 四单倍型各 1 份 | `recalled` n=4 | Σ 剂量 3.91 |
| L3 | 四份全同（=参考） | `collapsed` n=1 | 剂量 3.92，fasta 零条（铁律 1） |
| L4 | 块分歧等位仅 2/4 份 | `lowdepth` | 缺份如实 + 池 1.96 入账 |
| L5 | PAV 全缺 | `absence` | n=0 |
| L6 | 2 份等位 + 2 份参考等位 | `lowdepth` | 分簇 1.96 + 池封顶 2.96，绝不虚构 n=2 |

pan 夹具（同一四倍体样本、字节相同的两画布）12 条断言全过：逐画布表逐行相等
（画布确实只当坐标锚）、全画布 fasta 条数 = 两画布 recalled 之和、旁路承诺逐字节
成立。能力边界同为实测所得：cleanup 的泡塌缩覆盖比阈值（2×）框住可召回小等位的
下限，散点 SNP 型等位在图上碎成同簇——这两类都如实回落 `collapsed×D`，是铁律 1
的另一面而不是缺陷。

### 拼接收纳引擎：默认开启（--no-spliced 退出）

![reseq2gene 拼接收纳模式图](docs/spliced.svg)

为什么加：Ref-A 属内批（31 样本，属内点分歧 ~10–25%）实测 genes_full 属内
波动 4%–56%，且 missing 位点 100% 零摆放；"覆盖≥0.9 但 identity<0.9"全批
≤16 例——丢点在**锚定层**而非阈值层：DNA 唯一 k-mer（k=21/25）与蛋白 ≥8aa
连续种子在点分歧下碎裂，多外显子基因在"整条 contig 一个起点 + 无间隙投影
`pl.start+i`"的列投票模型里链不起来。通道默认外挂 **miniprot** 子进程
（照 `predict` 外调 python、dupscan 外调 jcvi 的既有制式）：对**零摆放**的
contig（≥300 bp，未被 DNA/蛋白/PE 任何通道放置）× 基因蛋白库（GFF 多 CDS
拼接翻译），以 `miniprot -t CPU -G <max_intron>` 做蛋白到基因组的拼接受纳，
沿 `cs:Z` 纸带在可全账平处切出**无缺口外显子块**，带 `qstart` 进同一列投票
池。内含子列如实留 N（不计 covered）、块内 indel 强制断块故下游列坐标不随
参考投影漂移、真删除位点仍零摆放如实 missing——不谎报语义与默认通道完全一致。

```bash
reseq2gene assembly r1.fq.gz r2.fq.gz \
    --ref ref.fa --gff ref.gff3 --dup-groups ref.dup_groups.tsv \
    --k 25 --flank 5000 --cpu 32 -o out/reseq        # 无需旗标：默认收纳
reseq2gene assembly … --no-spliced -o out/reseq      # 逃生口：回旧默认路径
```

| 参数 | 默认 | 含义 |
|---|---|---|
| `--no-spliced` | 关（即通道开启） | 退出拼接收纳；开启下全部产物逐字节等于开启前默认路径 |
| `--spliced` | —（兼容保留） | 已默认开启，写出为纯 no-op（脚本兼容用） |
| `--miniprot-bin` | `miniprot` | 引擎路径（裸名查 PATH；带目录按文件解析） |
| `--spliced-min-contig` | 300 | 交给引擎的最小 contig 长度（bp） |
| `--spliced-min-block` | 24 | 入列投票的最小摆放块长度（密码子数） |
| `--spliced-max-intron` | 200000 | 最大内含子（直传 miniprot `-G`） |

产物与可观测性：stderr banner `spliced: miniprot 摆放块=N 本通道放置
contig=N 查询库=N`；JSON 键 `spliced_placements` / `spliced_contigs` /
`spliced_queries` / `spliced_no_cs` 仅开启时注入；工件
`<out>[.画布].spliced.paf` 与键同生同灭；manifest `sources` 列新增独立
token `spliced`（行内与其他来源并列）。

边界与已知行为：默认化后引擎预检**前移**——找不到 miniprot 在 `assembly` 起步
即 rc≠0（报 `--miniprot-bin` 提示，先于输入文件检查），不静默降级；
`--no-spliced` 的产物与引擎完全无关；`--spliced` × `--no-spliced` 同时给出、
或 `--no-spliced` 下传伴侣参数，都按意图矛盾报错；无标注的纯 de novo 跑通道
静默跳过（零影响，制式照 fill-gaps 跳过提示）。

**三模式统一默认开**（同一摆放层通道，不做模式分叉）：pan 多参考=逐画布各跑
一趟、各用该画布自己的蛋白库；`--phase`=逐画布重提取各重跑一次 miniprot 并
覆写该画布的 `.spliced.paf`（各画布独立、互不污染，互斥归属判定不因 spliced
摆放改判——端到端夹具实测全 locus lineage 零变化）；`--ploidy`=剂量四律层不
计 spliced 摆放（`dup_dosage` 跳过 Spliced 来源防剂量口径混算；purge 的门只
清 Dna，spliced 行天然免疫），只影响 presence / 列投票层。profile-HMM
（BUSCO 式）通道经评估暂缓——判据与重启条件见
[docs/references.md](docs/references.md) 末节。真批成本实测见「属内收纳 A/B」节。

## 第二步：predict（可选）

第二步不是必须做的。`assembly` 产出的 `target_pseudo.fa` 是标准 FASTA，可以
直接交给其他基因预测工具；`reseq2gene predict` 只是给没有 GPU 的用户提供的
一条本地取道。

选择建议（按推荐顺序）：

| 条件 | 建议 |
|---|---|
| 有 GPU | 首选 **ANNEVO / Helixer / Tiberius** 直接预测 `target_pseudo.fa`，又快又准 |
| 怕漏基因（属内高分歧、多外显子） | assembly 阶段**默认已开**拼接收纳（内置 miniprot，见对应节） |
| 不要求精确基因结构，只求快 | 用 **miniprot / exonerate** 把参考蛋白比对投影到伪基因组 |
| 没有 GPU，但对基因结构精度要求高 | 用本节的 Augustus 训练 + 预测流程（即 `reseq2gene predict`） |
| 只需要编码区序列，不需要基因结构 | 跳过 `predict`，直接用 assembly 产物 |

本节的 Augustus 流程面向**没有 GPU、又需要样本特异基因结构**的场景：它用
样本自身保守基因训练一个样本特异的剪接模型，全程 CPU 可跑，且模型随数据
自训练、不依赖预训练权重；代价是逐条记录预测、速度明显慢于 GPU 方法。
miniprot / exonerate 最轻量、几分钟到几十分钟可完成，但只给出投影式的基因
边界，剪接结构精度低于深度学习方法与自训练模型。本管线的拼接收纳通道（默认开）
与投影工具同引擎同族（miniprot 子进程），差别在块级坐标直接进列投票、内含子
列如实留 N、真删除如实 missing——收纳率实测见「属内收纳 A/B」节。

### 环境

```bash
conda activate reseq2gene

# 如果只需要预测运行时（不含 Rust），可用精简环境：
# conda env create -f environment.predict.yml
# conda activate reseq-predict
```

`predict` 需要当前环境中有 `augustus`、`autoAugTrain.pl`、`gffread`，以及
`$CONDA_PREFIX/config`（或显式设置的 `AUGUSTUS_CONFIG_PATH`）。

### 运行

```bash
# assembly 输出为前缀 out.*
reseq2gene predict out \
    --ref-gff near_species.gff3 \
    --threads 32

# assembly 输出为目录 out/（含 out/reseq.target_pseudo.fa）
reseq2gene predict out/ \
    --ref-gff near_species.gff3 \
    --threads 32

# 复用已有模型，只重新预测
reseq2gene predict out --ref-gff near_species.gff3 --skip-train

# 只准备训练集并训练，不预测
reseq2gene predict out --ref-gff near_species.gff3 --skip-predict
```

默认预测目录：前缀 → `out_predict/`，目录 → `out/predict/`。可用 `--outdir`
覆盖，或用 `--pseudo` / `--manifest` 显式指定输入。

训练集策略（默认值均可调）：

- 只取参考中 `status=full`、覆盖充分、与参考一致性高的基因座；
- 至少 2 个独立 placement，来源包含 DNA 或蛋白锚点；
- 按基因组顺序均匀抽取最多 `--max-genes` 个，去掉重叠 locus；
- 把参考 CDS 平移到伪坐标后用 `gffread` 翻译，只保留起始 M、无内部终止/N/
  移码、长度 ≥50 aa 的基因。

模型训练用 `autoAugTrain.pl --optrounds=0`；预测按伪基因组每条记录拆成独立
任务并行跑 `augustus`，最后合并、统一 gene/transcript ID 并补
`##sequence-region`。

主要产物：

```text
out_predict/
├── training.gff              # 保守 locus 的 CDS-only 训练 GFF（伪坐标）
├── training_genes.tsv        # 被选中的参考基因/坐标/CDS 数/一致性
├── training_proteins.fa      # gffread 翻译出的训练蛋白
├── augustus_config/          # 独立的 Augustus config + 训练出的 species
├── predictions.gff3          # 最终样本基因结构（gene/transcript/exon/CDS）
├── predictions.gtf           # gffread 转出的 GTF
├── predict_summary.json      # 训练/预测计数
├── parts/                    # 按伪记录拆分的 FASTA
└── logs/                     # autoAugTrain / augustus / gffread 日志
```

`predictions.gff3` 的 `seqid` 与 `target_pseudo.fa` 一致，坐标已包含
`--pseudo-pad`。

### 评估

```bash
# 与参考注释比较（gffcompare；--coding-only 只比 CDS exon）
python3 scripts/eval_prediction.py \
    --pseudo out.target_pseudo.fa --ref-gff near_species.gff3 \
    --query out_predict/predictions.gff3 \
    --out-prefix out_predict/eval --coding-only \
    --gffcompare "$(command -v gffcompare)"

# BUSCO（蛋白模式）
conda activate busco
gffread -g out.target_pseudo.fa -y out_predict/proteins.faa out_predict/predictions.gff3
busco -i out_predict/proteins.faa -m proteins \
    -l /path/to/embryophyta_odb10 -c 32 --offline --force \
    --out_path out_predict --out busco
```

`eval_prediction.py` 把参考 GFF 平移到 pseudo 坐标，只保留跨度 N 比例 <5% 的
基因作为真值，输出 gffcompare 的 base/exon/intron/locus 指标和基因级 CDS
覆盖率。

## 实测

某植物基因组 + 近缘种重测序数据（PE 150 bp，约 19×；合作数据，全文以匿名代号 Ref-A 指代该参考）：

- 参考 386 Mb，27,381 个基因；伪基因组 356 MB，482 条记录；
- 2,000 个候选保守基因 → ORF 过滤后 1,805 个（8,219 CDS，2.24 Mb）；
- 训练集自评估 accuracy ≈ 0.606；
- 全伪基因组预测（Augustus）输出 `predictions.gff3` / `.gtf`。

同一伪基因组上的外部对照（ANNEVO，13 分钟，20,824 基因 / 25.96 Mb CDS），
按 CDS 与参考注释比较（只统计非 N 区域的 19,552 个参考基因）：

| 层级 | Sn | Pr | F1 |
|---|---:|---:|---:|
| Base | 86.40 | 81.30 | 83.77 |
| Exon | 74.40 | 71.90 | 73.13 |
| Locus | 46.40 | 45.10 | 45.74 |

基因级 CDS 覆盖：≥50% 78.6%，≥95% 66.7%，中位数 100%。BUSCO
（embryophyta_odb10，蛋白模式）C 86.2% [S 84.6%, D 1.6%]，参考注释本身为
C 82.2%。

### dup 分组全集评测：ANNEVO + BUSCO 三路对比

堆回的目标是"把本该在的基因补上"而不是制造假重复，这话最终得由独立预测器
说了算。同一套 Ref-A 数据的三版伪基因组（不开分组 / internal / jcvi，均全
功能产出），走同一条下游：ANNEVO（Magnoliopsida 模型）基因预测 → gffread
抽蛋白 → BUSCO 6.1（proteins 模式，embryophyta_odb10，n = 1,614）：

| 伪基因组 | 摆放覆盖 | 预测蛋白 | Complete [S / D] | Fragmented | Missing |
|---|---|---|---|---|---|
| 基线（不开分组） | 206.0 Mb | 20,538 | 86.1% [84.4 / 1.6] | 4.1% | 9.9%（159） |
| `--dup-groups` internal | 208.6 Mb | 20,579 | 86.0% [84.3 / 1.7] | 4.3% | 9.7%（157） |
| `--dup-groups` jcvi | 225.2 Mb | 20,948 | 86.1% [84.5 / 1.6] | 4.3% | 9.6%（155） |

- **无副作用**：完整性 C 全程持平（±0.1 pp 是若干 BUSCO 恰在 hmmsearch 阈值
  线上随运行抖动——上节锚点的 86.2% 与基线行 86.1% 之差即此，不构成回归），
  重复率 D 原地不动（1.6%↔1.7%）——借共识填回去的按设计是"同一份基因"，
  BUSCO 的单拷贝预期没有被打碎；
- **方向正确**：Missing 单调下降（159 → 157 → 155），与基因 `missing`
  28 → 15 / 69 → 27、摆放覆盖合计 +2.51 / +19.2 Mb、预测蛋白 +41 / +410
  同向——基因体真落进画布，预测器才多给出全序列。

三路伪基因组都各自过 md5 冻结守护，输入侧无漂移。

### 泛基因组 A/B：四画布 vs 单参考（Ref-B，ANNEVO + BUSCO）

Ref-B 四基因组链的完整性端与上节同款下游（ANNEVO Magnoliopsida 预测 → gffread
抽蛋白 → BUSCO 6.1 proteins，embryophyta_odb10，n = 1,614）；对照是同一份
一份系内样本 reads 以单参考（系内画布）全功能跑的基线：

| 伪基因组 | 墙钟 | 峰值内存 | full / missing 基因 | 摆放覆盖 | 预测蛋白 | Complete [S / D] | F | M |
|---|---:|---:|---|---:|---:|---|---:|---:|
| 单参考基线 | 13 m 02 s | 33.8 GB | 22,092 / 197 | 103.6 Mb | 19,631 | 98.0% [97.1 / 0.9] | 1.3% | 0.7%（11） |
| pan 四画布（系内画布切片） | 1 h 48 m | 33.8 GB | 22,344 / 29 | 104.5 Mb | 19,663 | 98.1% [97.1 / 1.0] | 1.4% | 0.6%（9） |

- **借回是真收益**：manifest missing 197 → 29（−85%），系内画布切片
  `dup_share=xspecies` 142 基因 / 401.6 kb；方向在独立预测器上兑现——BUSCO
  Missing 11 → 9、C +0.1 pp、S 持平；D 15 → 16 是 ±1-BUSCO 的 hmmsearch
  阈值线噪声（与 Ref-A 三路评测同一现象），不构成重复率抬升；
- **成本分布不均、内存零增量（归因修正）**：墙钟 ×8 名义上来自 Phase B 逐画布
  各走一遍（Phase A 仍全局一次），但轮换声明序 + 分段计时证明大头是**某一张
  画布数据特异的 purge 爆炸**（~98%，与声明位置无关；见"画布裁剪"节的归因
  修正条）——按画布数线性外推会高估并行或裁剪的收益；`--allele-pair-budget`
  熔断下同开关复跑四画布墙钟 41 m 22 s；峰值内存与单参考完全同（33.8 GB，
  由 read-cache 主导，与画布数无关）。

### 属内收纳 A/B：拼接收纳（Ref-A 属内批·最难样本）

同一份样本、同一制式（与原始批同款 flags：dup-groups + k25 + flank5000 +
cpu 32）各跑一遍。该样本是属内批缺失最重者：genes_full 3745/27381，missing
3040 位点全部零摆放（本轮二进制复跑，manifest 逐列等于原批）：

| 跑法 | 墙钟 | 峰值内存 | full / partial / missing（全部零摆放） | spliced 摆放 |
|---|---:|---:|---|---|
| `--no-spliced`（=旧默认） | 12 m 56 s | 48.15 GB | 3745 / 20596 / 3040 | — |
| 拼接收纳（**现默认**） | 12 m 39 s | 48.15 GB | 3658 / 20722 / 3001 | 2638 块 · 534 contig（查询库 26232 蛋白，无 cs 记录 0） |

- **救回**：missing 3040 → 3001（−39；翻转矩阵 missing→full 2、missing→
  partial 37、partial→full 9）；1380 行 manifest 新带 `spliced` 来源；
- **成本在噪声内**：墙钟 12 m 56 s → 12 m 39 s、峰值内存 +4 MB——miniprot
  一趟（26232 蛋白 × 534 contig）没抬任何一道台阶；
- **救回幅度为何只有 −1.3%（实测边界）**：该样本的残余缺失在 **contig 层**
  ——3001 个位点连可摆放 contig 都没有（reads 未收/组装缺口/真删除）。
  本通道是**收纳器**不是召回器：它把已组装但零摆放的 contig 捡回位点，
  位点上没有 contig 时任何蛋白层引擎都无中生有不了。profile-HMM 的重启
  判据（references.md 末节）从此有了具体数字形状；
- **full 净 −87 不是回归，是诚实降级**：98 行 full→partial 全部同时新带
  `spliced` 来源且 covered_bp 下降（均值 −141 bp；抽查某位点——ID 匿名——
  covered 1776→1496、identity 反升 0.9758→0.9799，17/98 本就是 dup 组成员）
  ——第二份拷贝进场后列投票把分歧列如实翻 N，full 判定门（covered_frac ≥
  0.9）随之破线。原先那是"全位点单一共识"的谎报形态，现在是两拷贝歧义的
  如实形态；
- **夹具与真批各钉一头**：多外显子链重建（3700 bp 内含子差碎蛋白簇）是
  合成夹具 32/32 验证过的能力面；本最难样本的缺失谱由 contig 层缺口主导。
  两个事实都写在这，不拿对方凑数。

**默认化时的双轨守护实测**（与「性能」节同一数据、同一 FLAGS）：
`--no-spliced` 轨 12 项冻结产物 **ALL12**（wall 15 m 29 s / 43.34 GB——旧默认
路径逐字节无损）；默认轨独立两跑 13 项（12 产物 + `spliced.paf`）**逐字节
自洽**，基线 `bench/baseline_refA_spliced.md5` 冻结入库（首跑 wall 14 m 50 s /
43.52 GB，与守护轨差异在噪声内）。该样本（属内批高召回端）spliced ON 前后
full 20188→20202、partial 5089→5110、missing 2104→2069（−35；banner
3944 块 · 731 contig）——方向与最难样本一致，幅度按样本谱各有不同。兼容臂
`--spliced` 在新二进制上与旧 ON 轨产物 **5/5 逐字节**（纯 no-op 实证）。

## 性能（assembly 实测）

同一份数据（PE 150，3,134 万对 reads；参考 386 Mb / 27,381 基因），`--cpu 64
--k 25`，且开启全部可选功能（`--max-recall --fill-gaps --local-assemble
--alt-pseudo`）：

| 模式 | 总墙钟 | 峰值内存（VmHWM） | 产物一致性 |
|---|---|---|---|
| 基线（v0.1，read-cache 前版本） | 19 min 43 s | **55.3 GB**（unitig 期；计数结束 32.0 GB） | — |
| 默认（`--read-cache ram`） | **15 min 57 s** | **43.5 GB** | 12 项冻结 md5 全同 ✓ |
| 低驻留（`--read-cache disk`） | **14 min 37 s** | **34.2 GB** | 12 项冻结 md5 全同 ✓ |
| 低内存近似（`--count-backend sketch --read-cache disk --max-mem 16G`） | 15 min 18 s | **20.4 GB** | 近似模式（solid 集合含 ≈fp 假阳性、极少数计数 ±1），不做字节对拍 |

计数路径（精确表 → Bloom 门控 solid-only）与 reads 缓存形态（常驻 → 磁盘
流式）是两组正交开关；默认路径保持**字节级可复现**，磁盘缓存反而更快（省去
11 GB 缓冲区的分配与首触）。S3 并行化后默认路径复测 15 min 17 s / 43.4 GB，
阶段拆分（s）：count 247 → unitig 232 → cleanup 34 → scaffold 90 → target 73
→ gapfill 84 → local-asm 131（count 受共享盘 IO 波动约 ±20%）。

参考：Easy353 作者报告每样本 <30 min / <10 GB，但其只处理 353 个位点且任务
定义不同，与上表不构成直接对比；本表为全注释 27,381 基因 + 伪染色体 + 等位
清理 + 二级补洞的全流程。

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
docs/references.md         方法学文献与取舍说明
docs/architecture.svg      原理图（嵌于 README 开头）
docs/pangenome.svg         泛基因组模式图
docs/phase.svg             F1 分相模式图
README.en.md               英文译文（本文件为优先版本）
work/                      基准数据与产物（不入库）
```

## 开发

```bash
cargo test --release
cargo clippy --release
```
