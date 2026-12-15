# 多倍体位点召回：--ploidy

> ← 返回 [README](../README.md) · 英文版：[en/ploidy.md](en/ploidy.md)


![reseq2gene 多倍体位点召回模式图](ploidy.svg)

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
