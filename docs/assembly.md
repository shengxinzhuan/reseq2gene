# 第一步：assembly

> ← 返回 [README](../README.md) · 英文版：[en/assembly.md](en/assembly.md)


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
