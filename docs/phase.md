# F1 亚基因组分相：--phase

> ← 返回 [README](../README.md) · 英文版：[en/phase.md](en/phase.md)

![reseq2gene F1 分相模式图](phase.svg)

当样本来自 F1 群体（异源四倍体样，但只有两套遗传信息）时，pan 共识视图反而
是障碍：它会让两条亲本系的等位证据互相借用。`--phase` 将视图反过来——**每条
contig 唯一归属**，为每张画布输出一套纯净切片：

```bash
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz \
    --species c1=g1.fa:g1.gff3 --species c2=g2.fa:g2.gff3 \
    --species c3=g3.fa:g3.gff3 --species c4=g4.fa:g4.gff3 --pan-loci loci.tsv \
    --phase --phase-lineages S1=c1,c2 --phase-lineages S2=c3,c4 -o out
```

- **判定**：对每条 contig，比较它在各画布上定位记录（dna/protein/pe）的
  `anchors` 合计；只在单一画布有定位，或第一名 ≥ `--phase-margin`（默认 2）×
  第二名 → `owner:si`；并列 → `ambig:tie`；不足 margin → `ambig:margin`，
  两者**只输出在表中，不输出序列**；无证据 → `unplaced`，会在每套过滤结果中
  重新拼接（竞争环境改变后可能重新定位）。归属判定在 locus 粒度上：unitig 在
  分歧泡处自然断开，共线性 filler 不投票。
- **产物**：`out.<sp>.phase.target_*` 全套（各用亲本自己的坐标；禁止跨系借用，
  PAV 位点如实为全 N）+ `out.phase.tsv`（`#phase v1`：contig / 归属 / ratio /
  每个画布的 anchors+len，全部可溯源）+ `out.phase_locus.tsv`（与 pan 总表同样
  的单元格 + `lineage` 判定列，命中阈值 = 覆盖 ≥ span/10，防止邻近定位的窗口
  边缘 bleed 假命中）。
- **QC**：`--phase-lineages 系=画布,…` 给出谱系先验（例如 F1 每个 locus 在每个
  系中恰好命中 1 个），运行提示直接报告“恰好命中 1 系的位点数 N / 总 locus”；
  系的成员可以是画布名的任意组合，按谱系定义即可。lineages 是可选 QC 标注，
  不影响输出；修改系属定义后可以从 `out.phase_locus.tsv` 的 covered 列离线
  重算，无需重跑。
- 适用于 2–8 张画布（N 路通用；二倍体/二分场景即 N=2）；不带 `--phase` 的
  共识视图逐字节不变。合成四路 F1 测试数据 14 条断言全部通过：owner 明确的
  位点、串联双拷贝的两系切片各取一份（`S2of2` 被点名）、等距位点 `ambig:tie`、
  系内 4% 分歧下 ratio 1.93 → `ambig:margin` 被剔除、真 PAV 全 N 且共识视图
  照常通过 xspecies 回填（借用只发生在 pan 视图）。

实测一（Ref-B 四套 × 一份系内样本 reads，cpu32：耗时 **2 h 48 m**、峰值内存
**32.2 GB**，约为共识 pan 运行的 1.6 倍）：**切片纯净度全部兑现**——四套
phase 切片中 `dup_share=xspecies` **清零**，manifest full 基因仅减少
0.4–1.0%（系内画布：22,344 → 22,230），窗口内定位量 8.7M → 0.8–1.2M，被剔除
的几乎全是基因窗口外无判别力的碎片；`lineage` 列按谱系定义同时给出逐位点的
可信清单。

实测二（某近缘种杂交 F1 群体，父母本全基因组输入）：群体内**杂合个体**的
contig 归属率 **69%**，margin 从 1.2 扫到 3 曲线**几乎持平**（69→59%，归属者
全是强信号）；同批**亲本与回交个体**同样 reads 只有 **39%**，曲线随 margin
陡降（39→25%）——杂合与纯合基因组的分相指纹清晰可分，据此还可以对群体做 F1
与回交背景的指纹分层。可分的位点数随亲本分歧增大而增加（判别力解析式见
[references.md](references.md)）；此类低分歧材料可用 `--phase-margin 1.2–1.5`
换取回收。共识视图在两种场景下都保持逐字节零回归，两套结果一并交付。
