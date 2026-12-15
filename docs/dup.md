# 串联/邻位重复：dupscan + --dup-groups

> ← 返回 [README](../README.md) · 英文版：[en/dup.md](en/dup.md)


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

## 可选 jcvi 后端（`--backend jcvi`）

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
