# 泛基因组模式：panorth / panloci / assembly --species

> ← 返回 [README](../README.md) · 英文版：[en/pan.md](en/pan.md)


![reseq2gene 泛基因组模式图](pangenome.svg)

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

## 画布裁剪：--pan-prune（opt-in）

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
