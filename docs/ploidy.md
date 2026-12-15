# 多倍体位点召回：--ploidy

> ← 返回 [README](../README.md) · 英文版：[en/ploidy.md](en/ploidy.md)

![reseq2gene 多倍体位点召回模式图](ploidy.svg)

默认管线按二倍体处理。给定声明的倍性 `P`（3–16；如自四倍体、合成多倍体等），
`--ploidy` 在每个参考位点按 `P` 做**等位召回**：同一 locus 可以给出多条可区分
的等位拷贝及各自的份数读数，但**不虚报**——k-mer 层只能证明“这个位点有几份、
可区分的形态各有几份”，证明不了“序列完全相同的几份各自长什么样”。四条规则：

1. **序列相同则不可分**：共识一致的拷贝（含参考等位）合并为一个分区，记为
   `collapsed×m`——覆盖度证明份数，证明不了各自的序列，不能把同一序列复制
   多份当作多个分型；
2. **剂量门槛**：独立分簇须满足剂量 `d_i = 体域列均深 ÷ λ̂ ≥ --ploidy-min-dosage`
   （默认 0.6）才计为独立拷贝。λ̂ 为自校准值：有证据位点的体域列均深 q75 ÷ P，
   直接使用 k-mer 覆盖量纲，无需预先知道单拷贝深度；
3. **不得超报**：位点总读数 `> P+0.5` 即判 `ambig`；分簇最多 `P` 个，
   `Σ round(d)` 也不得超过 `P`；
4. **剂量自洽（同源池补账封顶）**：分簇取整之和与位点总读数 `round(D)` 相差
   ≥2 → 整个位点判 `ambig`。差额中“能比对到参考等位但进不了任何分簇”的部分
   记入同源池——但 k-mer 层无法区分“参考等位就是某个分簇的交集”与“参考等位
   是独立的拷贝”，所以同源池只补到总账差额为止（封顶）；宁可封顶，也不虚构
   可区分的拷贝。

判定分六档：`recalled`（≥2 条可区分分簇，输出序列）、`collapsed`（可区分形态
少于份数，输出塌缩后的一条共识）、`single`（1 种形态 × P 份）、`lowdepth`（缺份
如实降级）、`absence`（无证据）、`ambig`（不自洽）。`out.ploidy.tsv`
（`#ploidy v1`，13 列：每簇 `A1:d1.96;A2:d1.96`、位点总剂量、判定、het 位点数、
direct/purged 证据计数、同源池剂量）包含全部位点；`out.ploidy_alleles.fa`
只包含 `recalled` 位点的等位序列。

用法（单参考与泛基因组多画布均支持——在 pan 模式下画布只作为坐标锚，四条
规则逐画布独立成立）：

```bash
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff --ploidy 4 -o out
reseq2gene assembly reads.fq.gz --species c1=r1.fa:g1.gff --species c2=r2.fa:g2.gff \
    --pan-loci loci.tsv --ploidy 4 -o out   # 每画布 out.<sp>.ploidy.tsv + 全画布一个 fasta
```

- 与 `--phase` 互斥（跨画布互斥归属与画布内倍性召回是两种独立机制）；
  二倍体即默认管线，`--ploidy 2` 会被拒绝；
- **不改动主产物**：`--ploidy` 不改变 `target_*` 的任何字节（只在 summary JSON
  追加 `ploidy_*` 键），默认路径零影响（ALL12 守护实测）；
- pan 模式下等位记录名带 `{sp}_locusN_Ai` 画布前缀，坐标和 seqid 各用各画布。

实测（合成四倍体 6 位点测试数据，每个拷贝 6× reads，k=25，λ̂ 自校准读数 5.15；
全程耗时 0.10 s、峰值内存约 0.10 GB）：

| locus | 拓扑 | 判定 | 读数 |
|---|---|---|---|
| L1 | 块分歧双等位 2:2 | `recalled` n=2 | 各份 1.96 / 1.96，het 460 |
| L2 | 四单倍型各 1 份 | `recalled` n=4 | Σ 剂量 3.91 |
| L3 | 四份全同（=参考） | `collapsed` n=1 | 剂量 3.92，fasta 零条（规则 1） |
| L4 | 块分歧等位仅 2/4 份 | `lowdepth` | 缺份如实 + 池 1.96 入账 |
| L5 | PAV 全缺 | `absence` | n=0 |
| L6 | 2 份等位 + 2 份参考等位 | `lowdepth` | 分簇 1.96 + 池封顶 2.96，绝不虚构 n=2 |

pan 测试（同一四倍体样本、两幅字节完全相同的画布）12 条断言全部通过：逐画布
表逐行相等（说明画布确实只作为坐标锚）、全画布 fasta 条数等于两画布 recalled
之和、不改动主产物的承诺逐字节成立。能力边界同样来自实测：cleanup 的泡塌缩
覆盖比阈值（2×）限制了可召回小等位的下限，散点 SNP 型等位在图上碎成同一
分簇——这两类都如实回落为 `collapsed×D`，是规则 1 的另一面，而非缺陷。

## 代表视图：`--ploidy-top2`（opt-in）

完整剂量表主要面向需要复核证据的场景；如果你只想拿“每个位点差异最大的一对
等位”去做下游分析，可加 `--ploidy-top2`（必须配 `--ploidy`；纯投影层——不重算
证据，主产物逐字节不变，`target_*` / `ploidy.*` 不改动主产物的承诺同样成立）：

```bash
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff \
    --ploidy 4 --ploidy-top2 -o out
```

产物三件：

- `out.ploidy_top2.tsv`（契约 `#ploidy-top2 v1`，17 列）：可信判定每位点一行
  ——Recalled 输出 pair 行（等位集合中跨列 Hamming 差异最大的一对；参考等位
  不参与配对选择），Collapsed/Single 如实只出一条；LowDepth/Absence/Ambig
  **不进表**——视图不携带不可信结论。原始 A 序号保留，随时可回主表对账；
- `out.sub1.fa` / `out.sub2.fa`：pair 位点的两条序列，**sub1 = 到参考更近的
  一侧、sub2 = 更远一侧**。定向距离是共识网格上的逐列 Hamming，只在两列皆非
  N 时计分，indel 在网格上即 N 不入账——它是分歧的**下界参考，不是比对
  pident**；距离定不出方向的位点如实标 `sub_tie=1`、按序号定向并明写。

诚实边界（同样印在 fasta 头注释、运行横幅与 `--help` 三处）：sub1/sub2 是
**按位点的局部标签，不是全基因组分相的亚基因组**；要准确的亚基因组归属，请拿
这两套序列建多物种单基因树自证——局部距离证据到此为止。

pan 多画布下合并出一套 `out.ploidy_top2.tsv` + `out.sub1.fa`/`out.sub2.fa`
（canvas 列与记录名前缀标注归属），逐画布 JSON 不注入 top2 键；单参考模式 JSON
追加 `ploidy_top2_rows` / `ploidy_top2_pairs` / `ploidy_top2_sub_ties` 三键。

真批实测（Ref-A 参考，`--ploidy 4 --ploidy-top2`，其余开关同批量全功能参数）。
每个位点先由主表 `ploidy.tsv` 给出判定，top2 视图只把可信的结果转成序列：

| 批次 | 评估位点 | 两条可区分等位（recalled，输出 sub1/sub2） | 纯合塌缩（collapsed，一条共识） | 缺份（lowdepth） | 无证据（absence） | 读数不自洽（ambig，不出序列） |
|---|---:|---:|---:|---:|---:|---:|
| 两亲本混合池（两亲本 reads 等量混合，理论 4 条单倍型） | 6,621 | 1,193（18.0%） | 195（2.9%） | 891 | 630 | 3,712 |
| 亲本样本（二倍体；P=4 标定对照） | 6,621 | 230（3.5%） | 1,063（16.1%） | 650 | 421 | 4,257 |

- **用户看到的计数**：想知道自己拿到了多少成对序列，看 `ploidy.tsv` 的
  `verdict` 列即可——`recalled` 的位点在 `sub1.fa` / `sub2.fa` 中各有一条
  序列（混合池 1,193 对、亲本批 230 对）；`collapsed` 是纯合塌缩位点，只有
  一条共识、不产生 sub 序列；`lowdepth` / `absence` / `ambig` 不产生序列；
- **为什么亲本批 recalled 少、collapsed 多**：亲本样本是二倍体，按 `P=4` 运行
  时多数位点只有两条相同的等位拷贝——四律不虚构拷贝，如实记为塌缩；混合池
  合并两个亲本、等位拷贝数接近 4，recalled 比例随之升高；
- **诚实性检查（供复核）**：非打平对中 sub1 到参考的逐列距离全部严格小于
  sub2（混合池 1,192/1,192、亲本批 230/230）；距离打平仅混合池 1 例
  （`sub_tie=1`，按序号定向并标记）；两批 top2 表与主表逐行对账 OK，主产物与
  不开 `--ploidy-top2` 的运行逐字节相同（零污染）。
