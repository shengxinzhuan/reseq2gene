# 泛基因组模式：panorth / panloci / assembly --species

> ← 返回 [README](../README.md) · 英文版：[en/pan.md](en/pan.md)

![reseq2gene 泛基因组模式图](pangenome.svg)

只使用一份参考时，只能召回这份参考中存在的基因。当手头有多套近缘基因组时，
让它们互为证据更符合实际：某个基因组缺失或塌缩的拷贝，可以从同一 pan-locus
的其他基因组获得定位证据并补齐（PAV 补洞与剂量对齐）。每一套参考基因组（及
其注释）在下文中称为一幅“画布”。该模式由三条命令组成：

```bash
reseq2gene panorth --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 -o orth.tsv
reseq2gene panloci --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 --orth orth.tsv -o loci.tsv
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz \
    --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 --pan-loci loci.tsv -o out
```

- **panorth**：为每个物种提取基因级蛋白（最长异构体，复用现有的注释层级解析）
  → 两两 LAST 比对（`lastdb -p` 蛋白库 + `lastal -f BlastTab`，N(N−1)/2 对
  并行）→ 双向最佳命中 RBH（互为最佳才保留，pident 默认 ≥60）→ 输出
  `#pan-orth v1`。不依赖 jcvi：其 ortholog 的 P98 锚点过滤在约 3% 分歧的近缘
  物种对上会把证据清零（证伪记录见 [references.md](references.md)），而 RBH
  只需要 LAST。
- **panloci**：用并查集合并跨物种的 RBH 边（orth）∪ 种内重复基因群边（复用
  dupscan，`--dup-backend internal|jcvi`）∪ 孤基因自成一个 locus →
  `#pan-loci v1`（`locus_id species gene seqid lo hi src`）+ `*.stat.tsv`
  PAV 视图。L 编号按（首现物种输入序、seqid、最小 lo）全序排列，**不随物种
  输入顺序改变**（单元测试固定）；单物种输入退化为 dupscan 分组。
- **assembly --species**：Phase A（count → unitig → scaffold）仍然不使用参考，
  只做一次；Phase B 逐物种建立画布（k-mer 索引按物种分片，保持“全局唯一
  计数”的语义）；Phase C 为跨物种回填——某成员在其画布上覆盖不足
  max(100 bp, 基因体长度/2) 时，从同一 locus 中覆盖最充分
  （≥ max(100 bp, 供体基因体长度/2)）的**它物种**成员把画布上的基因体经 5'
  锚定、按链方向平移移植过来（仍然只填补 N，不做重新比对），manifest 记录
  `dup_share=xspecies`（优先级 shared > xspecies > none > direct）；Phase D
  输出按物种切片的 `out.<sp>.target_*`（与单参考产物格式兼容；没有借入序列的
  物种与单参考结果逐字节一致）+ 总表 `out.pan_locus.tsv`（locus × 物种 →
  gene / share / covered / copy，缺席为 MISSING）。只有一个 `--species` 时
  等价于旧的 `--ref/--gff`，默认路径不做任何改动。
- **pan 合并代表序列（非多倍体）**：未开 `--ploidy` 时额外输出
  `out.pan_pseudo.fa` + 坐标表 `out.pan_pseudo.tsv`（`#pan-pseudo v1`）——
  每个 pan-locus 选**一条代表序列**：成员体覆盖比例最高者；平手时锚画布
  （默认第一幅 `--species`，`--pan-anchor` 可改）优先，再按物种声明序 / 基因名。
  序列取自所选成员画布的样本共识（已含 dup 堆回与 xspecies 回填），坐标 =
  该成员基因体（0 基半开、参考正向）；表内给出 species/gene/seqid/start/end/
  length/covered_bp/covered_frac/share 与成员数（无可用成员的 locus 字段记
  `-`、不写 fasta 记录）。下行可直接拿去跑二倍体下游；`--ploidy` 时由代表
  视图（sub1/sub2）承担。
- **pan 联合多倍体（`--ploidy-pan`，opt-in）**：配合 `--ploidy` 时按跨画布 anchors 给 contig 定唯一 owner 画布去重，按 pan-locus 汇总剂量并输出带画布/基因标签的联合等位（`out.pan_ploidy.tsv` / `out.pan_ploidy_alleles.fa`），适用于异源多倍体/多参考亚基因组；详见 [ploidy.md](ploidy.md)。
- 合成端到端测试全部断言通过（含 pan_pseudo 代表序列）：缺失拷贝的物种通过同 locus 的他物种
  成员借得 `dup_share=xspecies`、覆盖 >1,000 bp，而证据充足的一侧与单参考
  基线**逐字节一致**（无影响）。

实测（匿名代号 Ref-B 的四套近缘单倍型基因组，各约 300 Mb / 约 27k 基因）：
panorth 六对 **1 min 53 s，峰值内存 7.6 GB**，产出 **122,920 条 RBH 边**；
panloci **18.0 s / 0.67 GB**，得到 **25,189 个泛基因座**——**78%（19,654）四套
齐全**（单倍型两两近似 1:1，符合预期）、**22%（5,535）为 PAV**，含多个成员的
位点 22,791 个。端到端（系内一份样本 reads，全部功能开关）：单参考基线
**13 m 02 s**，四画布 pan **1 h 48 m**（Phase A 仍只做一次；Phase B 的耗时
主因不是画布位置，而是**某一张画布数据特异的 purge 爆炸**——归因修正与
`--allele-pair-budget` 熔断见下文；同开关加熔断复跑 **41 m 22 s**），峰值内存
两者同为 **33.8 GB**（pan 无增量）；pan 的系内画布切片 missing 基因
**197 → 29**、定位覆盖 **+0.82%**，四个切片各借回 103–202 个基因（manifest
口径）——完整性端的 ANNEVO + BUSCO 评测见 [bench.md](bench.md)「泛基因组 A/B」。

## 画布裁剪：--pan-prune（opt-in）

拼接收纳默认开启后，pan 不可替代的场景收窄为**私有基因与高变异位点**：保守
且锚画布已经定位好的位点，在每个画布上重复定位看起来是纯粹的重复劳动。
`--pan-prune` 省去的正是这部分工作——锚画布先完整运行，其余画布只运行差异
子集。需要注意，它节省的是**非锚画布的重复投影**；真实数据实测（下文与归因
修正）表明 pan 的耗时大头在某张画布数据特异的 purge 爆炸，而不在这层重复上，
所以裁剪以 opt-in 方式提供，暂不设为默认：

```bash
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz \
    --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 \
    --pan-loci loci.tsv --pan-prune --pan-orth orth.tsv -o out
```

- **分箱**（纯函数 `compute_prune_plan`，由单元测试固定）：对于每个非锚画布 X
  和每个 locus，**满足以下任一条件时完整运行**——X 上成员数 ≠ 1（剂量语义）/
  locus 任意处包含 dup 边（结构不稳定）/ X 成员到锚成员没有 pident ≥ τ 的
  RBH 边（分歧大或私有，正是 pan 的本职）/ 锚画布在该 locus covered=0（锚没有
  定位上，其他画布必须自行尝试）。τ 由 `--pan-prune-pident` 指定（默认 0.95，
  范围 [0.5,1.0]；`#pan-orth v1` 中的 pident 为百分数，函数内换算为比例再
  比较，边界含等号，有单元测试）。
- **状态记录**：被裁位点在该画布的 manifest 中输出 `status=unevaluated` 行
  （covered/identity 均为 `-`，**不同于 missing**：未评估，而不是无证据），
  pan 总表对应单元格输出 `pruned` 标记（`pruned` / `absent` / `missing` 严格
  三分），summary JSON 增加 `pruned_regions` 键（裁剪基因数，与 unevaluated
  行数一致）。被裁剪画布的 regions.fa 中不包含这些位点——该画布产物 = 差异
  子集 + unevaluated，不是完整画布；锚画布与未裁剪画布逐字节无变化（测试中
  全套 md5 断言）。
- **互斥边界**：与 `--phase` / `--ploidy` **互斥并直接报错**——分类层（0ofN
  判定、剂量规则）需要每个画布的完整定位证据，裁剪画布会造出假的 0ofN / 剂量。
  锚画布默认为 `--species` 声明顺序的第一个，可用 `--pan-anchor` 更改；只给
  伴侣参数而不给主参数会报错。
- **回归**：不开裁剪时逐字节不变；τ=1.0（所有位点都必须保留）即零裁剪，与未
  裁剪的全部产物逐字节一致（测试中的正对照）。
- **真实数据 A/B**（Ref-B 四画布，使用 `--no-spliced` 轨隔离裁剪变量，其余
  开关与 pan 基线 12-11 相同）：记录全部对上——RBH 边中 pident ≥95% 占
  **99.4%**（122,133/122,920，τ=0.95 与这批单倍型数据匹配，默认值不变）；
  三个非锚画布分别裁掉 **86.3% / 88.1% / 88.5%** 的基因（19,368 / 20,071 /
  19,829，锚画布 0），pan 表中的 `pruned` 单元格与 manifest 的 `unevaluated`
  行 1:1 完全一致（共 59,268），JSON 的 `pruned_regions` 自洽；OFF 臂四画布
  全套产物与 12-11 基线**逐字节相同**（33/33 个文件）。留存行核对（不含 region
  列）：某个非锚画布保留的 31,003 行中，9,352 行（30.2%）有字段差异——原因
  是裁剪后留存的基因集合发生变化，**region 合并窗口（flank 5000）随之改变**，
  判定分布净变化 +40 行，方向是更完整。因此“留存行逐字节不变”只在裁剪集不
  触及合并区时成立；真实数据的语义是**等价而非逐字节**。耗时方面：off
  3 h 54 m 46 s / on 2 h 24 m 01 s（两臂峰值内存同为 32.24 GB），但 5,445 s
  的差值中有 **4,956 s 全部发生在锚画布**（裁剪从不触碰锚画布；两臂锚画布
  工作量相同，但 OFF 臂碰上了他人在场的资源竞争窗口，其 target 阶段 10,389 s
  对比干净基线的 3,937 s 与 on 臂的 5,571 s）。裁剪真正节省的是非锚画布的
  **−613 s（约 −33%）**——**该批次的全局耗时收益并未由裁剪带来**。
- **为什么耗时降不下来（归因已修正；此前“首画布冷启动税 ~78×”的说法是误读）**：
  轮换声明顺序（最慢的画布放最后）并分段计时复跑后，同一批数据中 **3,937 s
  量级的耗时始终跟随着那一张画布，与声明位置无关**——它有 5 个 ≥20 万条定位
  的串联阵列位点（最大 801,383 条），等位 purge 的两两序列比对是单线程
  O(n²)，仅这一段就消耗 **4,788 s**（占该画布 target 阶段的约 98%）；其余三张
  画布 target 阶段全程 51–107 s。所谓“首画布贵”只是那张画布恰好按声明顺序
  排在第一位。裁剪的定义域（非锚画布的重复投影）本来就是便宜的部分，所以
  “裁剪买不到全局耗时”的结论不变，但问题来源改写为**单画布数据特异的 purge
  爆炸**。对应的补丁（当前版本已包含）有两条：① 同集跳过（无条件、可证明
  逐字节等价：已经同分量的 pair 不再做序列比对；本批实测**无独立收益**——
  关闭熔断单独运行该画布 purge 为 5,598.8 s，与原来的 4,788 s 同量级）；
  ② **purge 熔断** `--allele-pair-budget`（opt-in：单个 region 的 pair 扫描
  超过预算即放弃该段的等位判定、保留全部定位，宁可保留不删，summary 记录
  `purge_aborted_regions/placements`）。熔断 @1e7 同参数复跑：该画布 purge
  **4,788.1 → 28.1 s**、target **4,867.9 → 88.7 s**、四画布总耗时 **2 h 04 m
  → 41 m 22 s**（实现 <1 h）；Phase A 产物逐字节相同，触顶段每画布 3–6 个，
  定位全部保留导致 placements/purged 下游按设计发生漂移（最大一段保留 269 万
  条）。默认 0（不开启）同样是实测决定的：Ref-A 守卫批中有 2 个合法串联段
  （13,823 条定位）在 1e7 下触顶，默认开启会破坏产物基线；熔断是给病态阵列
  画布用的工具，不是默认行为。
