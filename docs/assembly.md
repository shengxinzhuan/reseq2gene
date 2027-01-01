# 第一步：assembly

> ← 返回 [README](../README.md) · 英文版：[en/assembly.md](en/assembly.md)

`assembly` 是主线步骤：先从 reads 做全局 de novo 组装得到 contig，再借助参考
基因组与注释把 contig 定位到参考基因区。定位后的各 contig 按参考坐标逐列
投票，取得多数票的碱基写入样本序列（低于多数阈值的位置填 N），最终输出逐基因
序列与伪基因组。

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

- 位置参数 1 个为单端 reads，2 个为双端 R1/R2；
- `--ref` 与 `--gff` 必须同时提供；
- `-o` 为输出前缀时，产物为 `out.*`；为目录（或以 `/` 结尾）时，产物写入该
  目录并使用固定名 `reseq.*`。

相邻基因在加上两侧 `--flank` 后如果区间重叠，会合并成一个参考区域
（region）；摆放与覆盖统计以区域为单位，`target_gene_manifest.tsv` 仍按每个基因
一行输出。多倍体判定默认是**基因级**（每个基因一个 locus）；旧区域级判定需显式
加 `--ploidy-regions`。

主要产物：

| 文件 | 内容 |
|---|---|
| `out.target_regions.fa` | 每个基因区（基因体 ± flank）的样本序列 |
| `out.target_genes.fa` | 每个基因体的样本序列（按参考基因名） |
| `out.target_placements.tsv` | 每条 contig 的定位明细：区域、朝向、锚点数、来源 |
| `out.target_summary.json` | 区域数、覆盖度以及 dna/protein 来源的统计 |
| `out.target_pseudo.fa` | 伪染色体：按参考坐标填入样本序列，其余为 N，首尾各 1000 N |
| `out.target_pseudo.gff3` | 参考基因在伪染色体上的坐标与状态 |
| `out.target_predict.fa` | 可选（`--polish-reads`）：reads 重新比对并共识修正后的预测用 FASTA（含 SNP/小 indel 修正，不能与 `target_pseudo.gff3` 直接按坐标配对） |
| `out.target_gene_manifest.tsv` | 每个基因一行：状态、覆盖度、一致性、来源 |
| `out.target_purged.fa` | 被清理的等位/冗余 contig（每个 locus 的 alt） |
| `out.target_alleles.tsv` | 等位组明细（primary/alt、一致性、重叠） |
| `out.target_het.tsv` | primary 与 alt 之间的位点差异 |
| `out.target_pseudo_alt.*` | 可选（`--alt-pseudo`）：按 alt 等位构建的第二套伪染色体 |
| `out.contigs.fa` | 招募所用的 contig |
| `out.scaffolds.fa` | scaffold（有双端 reads 输入时） |
| `out.assembly_stats.json` | contig/scaffold 统计 |
| `out.scaffold_placements.tsv` | scaffold 的 PE 链接与 placement 明细 |
| `out.target_novel.fa` / `out.target_novel.gff3` | 无参考同源的救援 contig |
| `out.target_novel_alt.fa` / `out.target_novel_alt.gff3` | 救援 alt 等位 |
| `out.target_novel_alleles.tsv` | 救援等位组明细 |
| `out.kmer_hist.tsv` | `--cov-hist`：k-mer 计数直方图（count, distinct_kmers） |

## 结果怎么读

跑完之后，先看 `target_gene_manifest.tsv`：每个参考基因一行，`status` 列直接
告诉你这个基因拿到了什么——

- `full`（完整）：基因体至少 90% 的位置都有样本序列；
- `partial`（不全）：拿到了一部分序列，但不到 90%；
- `missing`（没拿到）：这个基因没有任何样本序列。

拿一次真实运行举例（28,133 个基因，默认自动 dup 分组开启）：完整 24,926 个
（88.6%），不全 2,255 个（8.0%），没拿到 952 个（3.4%）。`target_summary.json` 也汇总了这三档计数。
同一行里还有覆盖了多长（`covered_bp` / `covered_frac`）、和参考像不像
（`identity`）、有多少条 contig 落上来（`placements`）、来源是 DNA、蛋白、
拼接收纳还是双端（`sources`），想查哪个基因都可以逐行看。

常用参数：

| 参数 | 说明 |
|---|---|
| `--ref FASTA`, `--gff FILE` | 近缘种参考基因组与注释（必需） |
| `--flank INT` | 基因体两侧各保留的长度，默认 5000 |
| `--k INT` | 构建 contig 的 k-mer 长度，默认 25 |
| `--cpu INT` | 线程数，默认使用全部可用核心 |
| `--target-seed-k INT` | 参考锚定 k-mer 长度，默认 21 |
| `--target-min-anchors INT` | 接受一条 contig 所需的最少唯一锚点数，默认 2 |
| `--target-min-majority F` | 位点多数投票阈值，低于该值填 N，默认 0.6 |
| `--max-recall` | recall-first：多数阈值降到 0.34，有覆盖即输出碱基 |
| `--protein-k INT` | 蛋白招募的氨基酸 k-mer 长度，默认 5；设为 0 关闭 |
| `--fill-gaps` | 用 reads 共识填补 region 内仍为 N 的位置（**单参考 assembly 默认开启**；pan 画布需显式 `--fill-gaps`；`--no-fill-gaps` 关闭） |
| `--fill-self-anchor` | 补洞锚定改用 target 自身已投影的样本 contig 序列（迭代把新填碱基当下一轮锚点，不读参考 k-mer/参考碱基；须配 `--fill-gaps`；与 `--phase` 互斥） |
| `--fill-ref-bait` | 仅配 `--fill-self-anchor`：自锚定没命中时再用参考 region k-mer 定位 reads（只借坐标，不写参考碱基） |
| `--indel-aware-paint` | DNA placement 按唯一锚点 offset 分段投影：contig 内有 indel 时在断点拆成多个 colinear 块，避免尾部整体错位及相邻 contig 拼接产生人工重复/缺失；对 ANNEVO/蛋白交付的提升显著，**默认开启**；用 `--no-indel-aware-paint` 回退旧投影 |
| `--local-assemble` | 在区域内做局部组装，填补剩余的长缺口（**单参考 assembly 默认开启**；pan 画布需显式 `--local-assemble`；`--no-local-assemble` 关闭） |
| `--polish-reads` | **备选推荐（opt-in，默认关闭；多数样本不需要）**：把 `target_pseudo.fa` 重新比对回真实 reads，用 `samtools consensus` 修正投影/补洞残留的 SNP 与小 indel，额外输出 `out.target_predict.fa`；建议只在默认流程蛋白 BUSCO 仍偏低、组装高度碎片化/高重复样本上尝试。需要外部可选依赖比对器（默认 `minibwa`，可切 `minimap2`）与 `samtools`（含 consensus 子命令），可建 `environment-polish.yml` 独立环境。原 `target_pseudo.fa` / `target_pseudo.gff3` 坐标契约保持不变 |
| `--polish-aligner S` | `--polish-reads` 短读比对器：`minibwa`（默认，全量大规模短读更快，需先建 BWT 索引）或 `minimap2`（内存索引快、蛋白 BUSCO 略高） |
| `--minimap2-bin P` | `--polish-reads` 的 minimap2 可执行文件（默认查 PATH） |
| `--minibwa-bin P` | `--polish-reads --polish-aligner minibwa` 的 minibwa 可执行文件（默认查 PATH） |
| `--samtools-bin P` | `--polish-reads` 的 samtools 可执行文件（默认查 PATH） |
| `--polish-min-mq INT` | polishing 共识最低比对质量，默认 20 |
| `--polish-min-depth INT` | polishing 共识最低深度，默认 1 |
| `--polish-call-fract F` | polishing 共识主碱基占比阈值，默认 0.75 |
| `--polish-threads INT` | polishing 线程数，默认 0 = 跟随 `--cpu` |
| `--pseudo-mode chrom\|region` | 伪染色体的组织方式（默认 chrom，坐标 = 参考坐标 + pad） |
| `--pseudo-pad INT` | 伪染色体首尾的 N 长度，默认 1000 |
| `--alt-pseudo` | 额外输出第二套等位伪染色体 |
| `--allele-pair-budget INT` | 等位清理的熔断（opt-in，默认 0 = 不限制，与旧行为逐字节一致）：单个 region 的等位 pair 扫描超过预算即放弃该段判定、保留全部定位结果（宁可保留，不删除）；百万级串联阵列画布建议 10000000 |
| `--dup-backend S` | dup 分组后端：`internal`（默认，本仓实现，秒级）或 `jcvi`（外部共线性环境） |
| `--jcvi-python P` | jcvi 后端解释器（空 = 环境变量回退 `python3`） |
| `--no-dup-groups` | 关闭默认自动 dup 分组（回旧默认路径，逐字节等价） |
| `--dup-groups TSV` | 显式覆盖自动分组（`dupscan` 产物）：同一组基因合并为共识域再回填 |

`--contigs FASTA` 可以跳过 contig 的重新构建，直接载入已有的 `out.contigs.fa`
重跑基因区提取；`--links TSV` 用于恢复双端（PE）连接信息。

`--polish-reads` 是**备选的后处理步骤，默认不开启**，多数样本在默认流程下无需
它；推荐用于默认流程之后蛋白 BUSCO 仍偏低、组装高度碎片化或高重复（如多倍化/
WGD）的样本，作为进一步兜底尝试。它只写独立的 `out.target_predict.fa`，不修改
`out.target_pseudo.fa` 或 `out.target_pseudo.gff3`（reads 共识中的 indel 会改变
序列长度，参考坐标契约不再成立）。`out.target_predict.fa` 面向 ANNEVO 等从头
预测器；`samtools consensus` 未输出的记录（例如无 reads 覆盖或全 N 的 contig）
会按原顺序原样补回，header 的 `length=` 字段同步更新；中间 BAM/排序文件写在
`out.target_pseudo.fa.polish_work/` 并在结束后自动清理（不会写入 `/tmp`）。
`--polish-aligner minibwa` 会在同一工作目录内临时构建 BWT 索引后映射，索引随
工作目录一起清理。外部依赖不进入主环境，见 `environment-polish.yml`；当前仅
支持单参考 assembly（不用于多参考 pan 画布）。
