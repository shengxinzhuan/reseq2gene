# F1 亚基因组分相：--phase

> ← 返回 [README](../README.md) · 英文版：[en/phase.md](en/phase.md)


![reseq2gene F1 分相模式图](phase.svg)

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
