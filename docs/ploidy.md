# 多倍体位点召回：--ploidy

> ← 返回 [README](../README.md) · 英文版：[en/ploidy.md](en/ploidy.md)

![reseq2gene 多倍体位点召回模式图](ploidy.svg)

默认管线按二倍体处理。给定声明的倍性 `P`（3–16；如自四倍体、合成多倍体等），
`--ploidy` 默认**按每个基因一个 locus**（基因级：证据按基因体坐标切分、多候选时
dup_hap 归属优先）做**等位召回**：同一个基因可以给出多条可区分的等位拷贝及各自
的份数读数，但**不虚报**——k-mer 层只能证明“这个位点有几份、可区分的形态各有
几份”，证明不了“序列完全相同的几份各自长什么样”。四条规则：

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

判定分六档：**成对**（`recalled`，≥2 条可区分分簇，输出序列）、**纯合塌缩**
（`collapsed`）、**单一形态**（`single`）、**缺份**（`lowdepth`，如实降级）、
**无证据**（`absence`）、**不自洽**（`ambig`）。`collapsed`/`single` 只在
`ploidy_top2.tsv` 留一行元数据，不产生 FASTA 记录。`out.ploidy.tsv`
（`#ploidy v1`，13 列：每簇 `A1:d1.96;A2:d1.96`、位点总剂量、判定、het 位点数、
direct/purged 证据计数、同源池剂量）包含全部位点；`out.ploidy_alleles.fa`
（需 `--ploidy-all`）包含 `recalled` 位点的全部等位序列。

用法（单参考与泛基因组多画布均支持——在 pan 模式下画布只作为坐标锚，四条
规则逐画布独立成立）：

```bash
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff --ploidy 4 -o out
reseq2gene assembly reads.fq.gz --species c1=r1.fa:g1.gff --species c2=r2.fa:g2.gff \
    --pan-loci loci.tsv --ploidy 4 -o out   # 每画布 out.<sp>.ploidy.tsv + 全画布一个 fasta
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff --ploidy 4 --ploidy-regions -o out
```

- **默认输出代表视图**：`out.ploidy.tsv`（全部位点判定）+
  `out.ploidy_top2.tsv` / `out.sub1.fa` / `out.sub2.fa`——每个成对位点写一条进
  sub1、一条进 sub2，所以两个 fasta 条数相同；
- **默认基因级**：每个基因一个 locus，`region` 列/记录名为基因名（pan 为
  `{sp}_{gene}_Ai`），`start/end` 为基因体坐标；旧行为按合并后的参考区域判定
  （装配阶段把相邻基因连同两侧 flank 合并后的区间——本批 28,133 个基因合并为
  6,465 个区域，每区 1–58 个基因、中位 2 个），用 `--ploidy-regions`（opt-in）
  可选，`region` 列/记录名回 `locusN`（pan 为 `{sp}_locusN_Ai`）、坐标=区域窗；
  `--ploidy-genes` 已默认、兼容保留为纯 no-op；
- 需要全部等位拷贝序列时加 `--ploidy-all`，额外写 `out.ploidy_alleles.fa`；
  旧脚本的 `--ploidy-top2` 仍可传，已默认开启、为纯 no-op；
- 与 `--phase` 互斥（跨画布互斥归属与画布内倍性召回是两种独立机制）；
  二倍体即默认管线，`--ploidy 2` 会被拒绝；
- **不改动主产物**：`--ploidy` 不改变 `target_*` 的任何字节（只在 summary JSON
  追加 `ploidy_*` 键），默认路径零影响（ALL12 守护实测）。

实测（合成四倍体 6 位点测试数据，每个拷贝 6× reads，k=25，λ̂ 自校准读数 5.15；
全程耗时 0.10 s、峰值内存约 0.10 GB）：

| locus | 拓扑 | 判定 | 读数 |
|---|---|---|---|
| L1 | 块分歧双等位 2:2 | `recalled` n=2 | 各份 1.96 / 1.96，het 460 |
| L2 | 四单倍型各 1 份 | `recalled` n=4 | Σ 剂量 3.91 |
| L3 | 四份全同（=参考） | `collapsed` n=1 | 剂量 3.92，全量/代表 fasta 均零条（规则 1） |
| L4 | 块分歧等位仅 2/4 份 | `lowdepth` | 缺份如实 + 池 1.96 入账 |
| L5 | PAV 全缺 | `absence` | n=0 |
| L6 | 2 份等位 + 2 份参考等位 | `lowdepth` | 分簇 1.96 + 池封顶 2.96，绝不虚构 n=2 |

pan 测试（同一四倍体样本、两幅字节完全相同的画布）全部断言通过：逐画布
表逐行相等（说明画布确实只作为坐标锚）、`--ploidy-all` 的全画布 fasta 条数
等于两画布 recalled 之和、不改动主产物的承诺逐字节成立。以上夹具默认走基因级；
`--ploidy-regions` 旧区域级在同夹具上给出相同判定、仅 `locusN` 命名不同。能力
边界同样来自实测：cleanup 的泡塌缩覆盖比阈值（2×）限制了可召回小等位的下限，
散点 SNP 型等位在图上碎成同一分簇——这两类都如实回落为 `collapsed×D`，是规则 1
的另一面，而非缺陷。

## 代表视图（默认输出）

完整剂量表主要面向需要复核证据的场景；日常使用只需要“每个位点差异最大的一对
等位”——这就是 `--ploidy` 的默认输出（纯投影层——不重算证据，主产物逐字节
不变，`target_*` / `ploidy.*` 不改动主产物的承诺同样成立）。需要全部等位拷贝
序列时加 `--ploidy-all`。

```bash
# 默认：ploidy.tsv + 代表视图（ploidy_top2.tsv / sub1.fa / sub2.fa），默认基因级
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff --ploidy 4 -o out

# 旧区域级视图（opt-in）：region 列/记录名回 locusN，坐标=合并区域窗
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff --ploidy 4 --ploidy-regions -o out

# 需要全量等位序列：额外写 ploidy_alleles.fa
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff --ploidy 4 --ploidy-all -o out
```

产物三件：

- `out.ploidy_top2.tsv`（契约 `#ploidy-top2 v1`，17 列）：可信判定每位点一行
  ——Recalled 输出 pair 行（等位集合中跨列 Hamming 差异最大的一对；参考等位
  不参与配对选择），Collapsed/Single 如实只出一条；LowDepth/Absence/Ambig
  **不进表**——视图不携带不可信结论。原始 A 序号保留，随时可回主表对账；
- **`fragmented` 列口径**：`0` = 该（对）代表 consensus 的分簇全部由零错配
  重叠或 read 连锁实证连接（高置信）；`1` = 至少一条来自“不可判合并”的
  碎片链并合，consensus 可能是多单倍型/亲本块的嵌合联合，不能当作完整单倍型；
  只要高置信成对可在 `ploidy_top2.tsv` 过滤 `fragmented=0`（本批默认/phase
  分别 355 / 443 对）。
- `out.sub1.fa` / `out.sub2.fa`：成对位点的两条序列，**sub1 = 到参考更近的
  一侧、sub2 = 更远一侧**；每个成对位点各写一条进 sub1、一条进 sub2，两个文件
  条数相同。定向距离是共识网格上的逐列 Hamming，只在两列皆非
  N 时计分，indel 在网格上即 N 不入账——它是分歧的**下界参考，不是比对
  pident**；距离定不出方向的位点如实标 `sub_tie=1`、按序号定向并明写。

诚实边界（同样印在 fasta 头注释、运行横幅与 `--help` 三处）：sub1/sub2 是
**按位点的局部标签，不是全基因组分相的亚基因组**；要准确的亚基因组归属，请拿
这两套序列建多物种单基因树自证——局部距离证据到此为止。

pan 多画布下合并出一套 `out.ploidy_top2.tsv` + `out.sub1.fa`/`out.sub2.fa`
（canvas 列与记录名前缀标注归属），逐画布 JSON 不注入 top2 键；单参考模式 JSON
追加 `ploidy_top2_rows` / `ploidy_top2_pairs` / `ploidy_top2_sub_ties` 三键。
需要全量等位序列时加 `--ploidy-all`，合并写 `out.ploidy_alleles.fa`。

## 真批实测（默认基因级）

Ref-A 参考，`--ploidy 4`（代表视图、默认自动 dup 分组、参考同源池考据开启），
其余开关同批量全功能参数；默认按 28,133 个基因各一个 locus 判定。每个基因先由
主表 `ploidy.tsv` 给出判定，代表视图只把可信的结果变成序列（下表为 16 线程同机
并行负载下的运行；峰值内存优化见 [bench.md](bench.md)）：

| 批次 | 看了多少基因 | 两套等位都拿到（成对） | 几份拷贝一模一样（纯合，只给一条） | 只拿到一部分份数 | 一点证据都没有 | 读数互相矛盾，不给结论 | sub1 / sub2 | 耗时 / 峰值 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 两亲本混合池（两亲本 reads 等量混合，理论 4 条单倍型） | 28,133 | 10,670（37.9%） | 1,933 | 5,390 | 3,500 | 6,640（23.6%） | 10,670 / 10,670 | 1:08:59 / 75.1 GB |
| 亲本样本（二倍体；P=4 标定对照） | 28,133 | 1,969（7.0%） | 11,963 | 2,710 | 1,915 | 9,576（34.0%） | 1,969 / 1,969 | 37:27 / 34.6 GB |

- **想数自己拿到了多少对序列**：看 `ploidy.tsv` 的 `verdict` 列。“成对”
  （`recalled`）的基因，在 `sub1.fa` / `sub2.fa` 里各有一条序列——混合池
  sub1.fa 10,670 条 / sub2.fa 10,670 条（每对一条进 sub1、一条进 sub2），亲本批
  各 1,969 条；“纯合”（`collapsed`）的基因几份拷贝一模一样，只给一条共识，
  不会进 sub 文件；“缺份”“没证据”“对不上”也都不产生序列。
- **为什么亲本样本成对的少、纯合的多**：亲本本身是二倍体，按 P=4 去要四份
  拷贝时，多数位点只有两份一模一样的——工具不会硬凑数，如实记成纯合塌缩。
  混合池是两个亲本混在一起，位点上的拷贝数接近四份，所以成对的比例高。
- **定向可信**：非打平 pair 中 sub1 到参考的距离严格小于 sub2 的占 100%
  （混合池 10,637/10,637、亲本批 1,917/1,917）；打平（`sub_tie`）混合池 33、
  亲本批 52，按序号定向并在表里标记；两批 top2 表都能和主表逐行对上，主产物
  与不带 `--ploidy` 的基线逐字节相同。

### 基因级判定规则（默认）

- **证据切分**：把每个 region 的 placements 与 purged 快照按基因体 overlap（≥
  `min_overlap_bp`）分派到各基因并 rebase 到基因起点；多候选时先看 dup 归属
  （`DupAnnotation.hap` 命中的成员独占），否则归最大 overlap 者、并列最大者
  共同入账。体域 = 基因体（`body_shrink=0`）。
- **规则不变**：λ̂ 标定与四条规则/判定/共识/diff_ref 完全复用区域级实现，只是
  locus 换成基因；`ploidy.tsv` 仍是 `#ploidy v1` 13 列，`region` 列变成基因名、
  `start/end` = 基因体坐标；`ploidy_top2.tsv` 的 `region` 列=基因名；`sub1.fa`/
  `sub2.fa` 记录名 `{gene}_Ai`（pan 为 `{sp}_{gene}_Ai`）；`--ploidy-all` 的
  `ploidy_alleles.fa` 同名规则；`ploidy_loci` = 基因数。
- **banner**：多一行 `ploidy: 判定单位=单个基因——{N} 个基因（每个基因一个 locus）`
  （pan 为 `ploidy[sp]: ...`）。
- **短基因短 contig 证据门**：严格证据（体域交叠 ≥60bp）为空的短基因
  （体域 ≤500bp）可用整条落在基因体内、长度 ≥30bp 的短 contig 入证据，
  配套比较下限降到 30bp；只要基因已有严格证据就完全沿用旧证据集，长基因
  不接收短 contig。λ̂ 标定始终用严格证据口径（不被短证据改变），因此其余
  基因的判定逐字节不变。
- **局部组装 contig 证据（`--local-assemble`）**：开启局部组装时，其产出的
  contig 连同覆盖度作为独立证据源（区域已被 `--fill-gaps` 填满也照常收集），
  首版只补“严格主证据为空”的基因（优先于短 contig 证据，避免与全局 unitig
  双计）；contig 走 DNA 规则融入分簇/同源池/四律，不写入 `target_*` 或主
  placements。局部组装统计仍只记录原本含 N 的区域，不改变无 ploidy 轨产物。
- **零污染**：只动 ploidy 产物与 JSON 追加键，`target_*` 不变。
- **v3 混合池实测（相对上一版默认基因级）**：recalled 8,667 → 8,870
  （+203）、collapsed 1,794 → 1,933、lowdepth 6,814 → 7,190、absence
  4,526 → 3,500（−1,026）、ambig 6,332 → 6,640；仅基线 `direct:0` 的 2,423
  个基因中 1,244 个拿到证据、1,026 个判定改变（203 recalled / 139 collapsed /
  376 lowdepth / 308 ambig），其余 218 个仍 absence；已有证据基因的 verdict
  全部不变，λ̂ 保持 8.14，`target_*` 逐字节相同。亲本批同型：recalled
  1,546 → 1,630（+84）、absence 2,908 → 1,915（−993），λ̂ 保持 5.44、已有
  证据基因全部不变、`target_*` 相同。

### 参考同源池考据（默认开启；`--no-ploidy-ref-allele` 可关）

基础四律把与参考 ≥0.995 一致的摆放归入同源池（`homol` 列），但不自动当作
独立等位输出——因为池中的深度可能是各分簇的保守交集，不见得存在一条独立的
参考样等位。默认开启的参考同源池考据（`--ploidy-ref-allele` 已默认、兼容
no-op；`--no-ploidy-ref-allele` 可回到只出旧四律的 lowdepth 行为；基因级与
`--ploidy-regions` 均适用）只在“本来会判 `lowdepth`”的位点上进一步考据：

- 先由已保留的非参考分簇共识与真参考逐列比较，找出**区分列**（共识与参考
  都可判且碱基不同）；只有同源 DNA 摆放在这些区分列上有覆盖且支持参考碱基
  时，才估计参考样等位剂量（区分列上的加权覆盖深度 ÷ λ̂）。只覆盖保守块、
  不覆盖区分列的同源片段不构成参考等位证据。
- 估计出的参考样等位剂量须 ≥ `--ploidy-min-dosage`，且入簇后的位点总剂量
  落在 `[0.6·P, P+0.5]`，并且连同同源池封顶后的铁律 4 自洽检查通过（否则
  不加这条等位）。满足时把参考样共识作为一条独立等位加入分簇（`contigs`
  取同源摆放、共识在写出阶段与其它等位同一制式生成），可把 `lowdepth`
  升级为 `recalled`；`n_alleles` 仍受 `≤P` 约束。
- 该等位被消费后 `homol` 列置空（表中显示 `-`；与“同源池就是唯一分簇”的
  `pool_only` 记账一致，避免双计）。该开关只接受能升级为 `recalled` 且通过铁律 3/4 的
  候选，不会把 `lowdepth` 改成 `ambig`，也不会改变其它判定路径。
- **真批 A/B（默认开启 vs `--no-ploidy-ref-allele` 旧四律）**：混合池 recalled
  8,870 → **10,670（+1,800，+20.3%）**、lowdepth 7,190 → **5,390（−1,800）**；
  其它判定计数完全不变（collapsed 1,933 / absence 3,500 / ambig 6,640），改判的
  1,800 个基因全部是 `lowdepth → recalled`（无其它路径改动），`n_alleles`
  2/3/4 = 1,537 / 262 / 1，剂量中位 3.8，`homol` 消费后为空，λ̂ 保持 8.14，
  `target_*` 逐字节相同。亲本批 recalled 1,630 → **1,969（+339）**、lowdepth
  3,051 → **2,710（−341）**、collapsed 11,963 / absence 1,915、ambig 9,576、
  λ̂ 保持 5.44，定向自洽 1,917/1,917（52 ties）。

### read-backed 参考等位 fallback（`--ploidy-read-ref`，opt-in）

默认参考同源池考据依赖同源 **contig 摆放**覆盖区分列；当 contig 太碎、同源
片段只盖住保守块或没有跨过区分列时，单簇 `lowdepth` 候选仍拿不到参考样等位
证据。`--ploidy-read-ref`（须配 `--ploidy --fill-gaps`，仅基因级，与
`--ploidy-regions`、`--no-ploidy-ref-allele` 互斥）在补洞阶段复用同一批锚定
reads 做逐列 4 碱基 pileup，为这类候选提供一条 read-backed fallback：

- 只处理本来会判 `lowdepth` 的单簇候选（已保留分簇恰 1 个、基础剂量落在
  `[0.25·P, 0.6·P)`），且 contig 路径的参考同源池考据未能补入参考等位时。
- 把该簇共识与真参考在区分列上逐列比对，取锚定 reads 在对应区域坐标的
  pileup 计数；只采用“干净”的列：总深 ≥4、参考碱基 ≥2、非参考共识碱基
  ≥2、两碱基各占总深 ≥10%、二者合计 ≥80%；至少要有 2 个这样的列且非参考
  碱基读数 >0。参考样等位剂量按 `已保留剂量 × Σ(参考读数) / Σ(非参考读数)`
  估算，参考样共识由同源 contig 共识（缺省 N）在选中列覆盖参考碱基、并用
  非参考共识补齐与参考一致的 N 列（若存在）。
- 入簇仍复用参考同源池考据的同一接受检查：剂量 ≥ `--ploidy-min-dosage`、
  入簇后总剂量落在 `[0.6·P, P+0.5]`、连同同源池封顶后的铁律 4 自洽通过；
  只接受能把 `lowdepth` 升级为 `recalled` 的候选，不会改判 `ambig` 或其它
  路径，消费后 `homol` 同样置空。
- **真批 A/B（默认 vs 加 `--ploidy-read-ref`）**：混合池 recalled 10,670 →
  **11,053（+383，37.9%→39.3%）**、lowdepth 5,390 → **5,007（−383）**；
  亲本批 recalled 1,969 → **2,112（+143）**、lowdepth 2,710 → **2,567
  （−143）**；两批其它判定计数全部不变（collapsed/absence/ambig 零改动），
  新增基因全部是 `lowdepth → recalled` 且 `n_alleles=2`、`homol` 消费为空，
  剂量中位 3.72（混合池）/3.54（亲本），λ̂ 保持 8.14 / 5.44，`target_*` 与
  非 ploidy JSON 逐字节相同。16 线程并行负载下峰值内存不变（混合池约
  74.9 GB、亲本约 34.9 GB）；未加旗标时走旧路径，产物逐字节不变。

### read-backed 组件分相（`--ploidy-read-phase`，opt-in）

`ploidy` 的“不可判合并”在组装碎片化（混池 N50 35 bp）时会把互不重叠的
零错配组件任意并成同一条等位并标 `fragmented`，其 consensus 可能混入多个
单倍型/亲本块。`--ploidy-read-phase`（须配 `--ploidy --local-assemble`，仅
基因级；与 `--ploidy-regions` 互斥）复用 localasm 已按 region 分箱的 reads
增加 read-backed 连锁证据：

- 只对长基因严格口径的 DNA placement（≥60 bp）在序列上每 16 bp 建 canonical
  21-mer 种子；一条 read 与 placement 序列有 ≥40 bp 连续精确匹配（正反向）
  即算支持该 placement（允许 read 只覆盖 contig 端部）。同一 read 支持下，
  参考坐标重叠 <60bp（ploidy 可比阈值，正是未连锁碎片）的相邻坐标簇之间
  生成连锁边；输出 region placement 索引对，排序去重、线程无关确定性。
  localasm 日志追加 `相位连锁: regions_with_links=… links=…`。
- ploidy 侧保留原有零错配组件与冲突边（overlap mismatch 的 placement 对）；
  read 连锁边只有在合并双方当前组件间**没有任何冲突边**时才允许并合，冲突
  组件绝不因 read 连锁被拉平。被 read 连锁并出的组件 `fragmented=false`；
  没有连锁的剩余组件仍按旧“不可判合并”规则合并并记 `fragmented=true`。
- **同模式真批 A/B（`--contigs --links` 复用全量 contigs、全量 reads 参与
  gapfill/localasm，16 线程并行；对照=同模式无 flag）**：混池 recalled 10,678
  → **10,719（+41）**、ambig 6,640 → **6,588（−52）**、collapsed 1,928 →
  1,937、lowdepth 5,381 → 5,387、absence 3,506 → 3,502；top2 pair 中
  `fragmented=0` 从 355 → **443**；λ̂ 保持 8.14，`target_*` 与非 ploidy
  JSON 逐字节不变。亲本批 recalled 1,971 → **1,940（−31）**、ambig 9,572 →
  **9,603（+31）**，collapsed/lowdepth/absence 基本不变，`fragmented=0`
  pair 274 → **335**，λ̂ 保持 5.44。localasm 墙钟混池对照/phase 727.9s/723.7s，
  峰值内存基本不变（复用分箱 reads，无额外解压）。
- **亲本 raw-read 分相评估**（两亲本全量 reads；子序列相对另一条等位特异的
  canonical 25-mer 只在对应亲本 reads 出现才算排他支持，阈值 ≥2 reads；
  干净跨亲本=sub1/sub2 分别排他支持 A/B 且两条都不嵌合）：混池对照
  1,474/10,669 = **13.8%** → phase **1,594/10,708 = 14.9%**（+120 对，
  +1.1 个百分点，相对 +8.1%）；块级干净跨亲本 9.8% → **10.6%**（1,050 →
  1,133 对），至少一条嵌合 pair 75.5% → **74.7%**（8,052 → 7,996）。
- **局限（诊断实测）**：先阶段共生成 957,305 条 read 连锁边（5,637 regions），
  但 55.7 万条进入 gene ev，其中 44.6 万条因端点属于参考同源池（`hom`，不参与
  分簇）被跳过，实际只发生 **104,098 次组件并合**（685,705 → 581,607 个组件），
  远少于把每个基因约 24 个碎片组件收束成两个等位所需；后续旧 merge 仍把
  581,607 合并为 51,801 个组件（其中 37,803 带 `fragmented`）。150 bp 单 read
  只能桥接相邻碎片；要实质提升分相纯度需要 PE/长跨距连锁或只输出
  `fragmented=0` 高置信子集。该 flag 是 opt-in 原型，默认路径不变。


### pan 跨画布联合多倍体召回（`--ploidy-pan`，opt-in）

现有 pan `--ploidy` 把每张画布当独立坐标锚、各自跑一遍四律，画布之间没有
联合；`--ploidy-pan`（须配 `--ploidy`、多画布 `--species` 与 `--pan-loci`，
仅基因级）改为 **pan-locus 粒度的一次联合召回**，支持异源多倍体/多参考亚
基因组场景：

- **contig owner 去重**：对每条 contig 统计它在各画布的 placements anchors
  合计（含 purged 快照），取 anchors 严格最大的画布为唯一 owner（并列=共享保守内容，不归属任何单画布；
  全局完全相同的冗余画布只保留首画布参与竞争以避免重复计数；无摆放=未归属）。每个画布只保留
  owner 为该画布的证据（主 placements + purged），画布间共享的保守碎片不会在
  多张画布上重复计剂量；banner 输出各画布 owner 计数。
- **跨画布 λ̂**：先按 owner 过滤逐画布算每个基因的原始列均深；每个 eligible
  pan-locus 把各画布成员基因的列均深相加（每份拷贝归到唯一 owner 画布，和≈总
  拷贝数×单拷贝深度），取非零 pan-locus 的 q75 ÷ P（与单画布同制式，非零不足
  2 时退回 coverage_peak/2）。
- **每画布等位抽取**：以跨画布 λ̂ 为共同标尺，按 owner 过滤后返回全部非参考
  簇；参考样等位只在“无任何非参考簇（纯合参考样）”或“区分列考据同源摆放
  确实覆盖参考碱基”（与默认 ref-allele 同一判据）时作为独立簇，避免把保守块
  交集重复计成等位。**碎片剂量封顶**：短碎片证据把同一份拷贝拆成多个等位簇时
  各簇都按自身覆盖块均深计剂量会重复累加；跨画布合并前，先按该成员基因的
  原始列均深 ÷ λ̂（该画布观测到的拷贝剂量）对来自该成员的所有簇总剂量做上限
  归一（仅当簇剂量之和超过观测值才等比压低），再执行 `--ploidy-min-dosage`
  过滤，恢复总剂量≈观测拷贝数，避免碎片多簇把总剂量推过 P+0.5 造成 ambig
  洪泛。随后同一 pan-locus 下所有画布的等位簇合并，统一执行剂量门
  （`--ploidy-min-dosage`）、铁律 3 上界（总剂量 ≤ P+0.5 且簇数 ≤P）与
  整数化自洽后给出 recalled/collapsed/single/lowdepth/absence/ambig；每个等位
  带 `画布:基因:Ai:剂量` 标签，等位 consensus 取自其所属画布成员基因的列投票
  （与既有 ploidy 同制式）。
- **产物**：`out.pan_ploidy.tsv`（契约 `#pan-ploidy v1`，列
  `locus_id n_species n_members ploidy verdict n_alleles dosage_total fragmented
  members alleles`，每个 eligible pan-locus 一行）与
  `out.pan_ploidy_alleles.fa`（`recalled` pan-locus 的全部等位 consensus，记录名
  `pan_L{id}_{canvas}_{gene}_{Ai}`，头带 locus/canvas/gene/allele/dosage）。
  本模式不写逐画布 `ploidy.tsv`/旧 `ploidy_top2`（联合结果以新表与 fasta 为准）；
  `<out>.<sp>.target_*` 与 JSON 均不被修改。
- **边界**：每张画布在该 pan-locus 至多 1 个成员才参与联合（多成员拷贝家族
  语义不同，跳过并在 banner 报告 `多成员跳过 N`）；不使用 local-assembly 额外
  contig 证据（跨画布会双计）；与 `--ploidy-regions`、`--ploidy-read-ref`、
  `--ploidy-read-phase` 互斥；默认 pan `--ploidy` 路径逐字节不变。
- **真批实测（两画布近缘种混池，P=4）**：按基因体 21-mer 共享比例≤0.50 的
  6,106 个 1:1 strong pan-locus 评估——碎片剂量封顶前 recalled 1,702/6,106
  （27.9%）、ambig 3,855；封顶后 recalled 3,288（53.8%，高于单画布基线
  49.1%）、ambig 483，全体 recalled 8,049→10,907、ambig 12,177→3,035，
  λ̂=10.63 不变，等位 own-ref identity 中位 0.903→0.934。配
  `--target-seed-k 25`（与 25bp 最短 contig 匹配）后 strong recalled
  3,811（62.4%）、跨画布双等位占 recalled 52.9%（种子 k=21 时 21.9%）、
  own-ref identity 中位 0.961；离线多 k-mer 可分性：1:1 基因体 shared≤0.50
  在 k=15/21/25/31 分别为 17.6%/37.4%/55.9%/78.7%，但 k=31 时 55.3% contig
  （40.3% bp）短于 31bp 无法锚定，故本批 k=25 是覆盖与区分度的折中点。
- **夹具实测**：合成异源四倍体 AABB（两幅全基因组 6% 分歧画布 spA/spB，样本
  =2 份 A 单倍型 + 2 份 B 单倍型，P=4，`--solid/--k25` 全量 reads）：两个
  pan-locus 均 `recalled n=2`、总剂量 3.80/3.80（≈4）、每个 locus 恰一条
  `spA` 等位与一条 `spB` 等位；consensus 与对应画布参考基因体在非 N 列
  100% 一致；相同画布对照（现有 pan 夹具）联合结果与逐画布裁决一致且 owner
  全归首画布去重；`--ploidy-regions`/`--ploidy-read-ref` 组合报错；全部既有
  ploidy/pan/dup/spliced/phase 夹具回归通过。


### 旧区域级视图：`--ploidy-regions`（opt-in）

加 `--ploidy-regions` 回到旧行为：以装配阶段合并后的参考区域（相邻基因连同
两侧 flank 区间重叠合并；本批 28,133 个基因 → 6,465 个区域，每区 1–58 个、
中位 2 个）为判定单位，一个区域共享一个结论，top2 的一对可能跨基因；`region`
列/记录名为 `locusN`（pan 为 `{sp}_locusN_Ai`）、坐标=区域窗，banner 标明区域
口径。区域级真批对照（同一批运行、默认 dup 分组）：

| 批次 | 看了多少区域 | 两套等位都拿到（成对） | 几份拷贝一模一样（纯合，只给一条） | 只拿到一部分份数 | 一点证据都没有 | 读数互相矛盾，不给结论 | 耗时 / 峰值 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 两亲本混合池 | 6,465 | 1,160（17.9%，覆盖 2,911 基因） | 182（2.8%） | 869 | 614 | 3,640（覆盖 22,367 基因） | 1:27:04 / 142.2 GB |
| 亲本样本 | 6,465 | 225（3.5%，覆盖 461 基因） | 1,040（16.1%） | 642 | 402 | 4,156 | 19:59 / 45.8 GB |

- **两口径对照**：基因级 recalled 覆盖基因数混合池 2,911 → 10,670（≈3.7×）、
  亲本批 461 → 1,969（≈4.3×）；混合池 ambig 从覆盖 22,367 个基因降到 6,640
  个基因（23.6%）。多基因区域里的“混算”是主因，按基因切分后大幅改善。
- **区域级定向自洽**：混合池 1,159/1,159 非打平 pair 严格定向、1 个 tie；亲本批
  225/225 全部严格定向。

### 混池样本的已知难处

两亲本混合池包含 4 条单倍型，cDBG 会在每个分歧点分叉：本批混池组装出
6,201 万条 contig、N50 35 bp，只有 0.8% 的碱基位于 ≥1 kb 的 contig（单亲本
批为 5.8%）；每个参考区域中位约 2,300 条、平均约 4,000 条 contig 定位。
碎片越多，逐簇剂量越难与总深度对上，越容易触发保守的 `ambig`——这表示
“证据对不上就不猜”，不是把已分出的等位对判错。另需注意计数阶段的自动覆盖
峰在混池/高杂合样本上可能失真：旧日志中本批混池/某高杂合二倍体样本曾被识别为
λ=2（同种高纯合亲本批 λ=16），基因组粗估 7.76 Gb / 3.86 Gb。根因是直方图精修
窗口可回落到 count=2..4 的低 count 错误峰，且无内部峰时无回退；现 `hist::analyze`
精修下限保持 ≥5，并在无内部峰时用 solid k-mer 平均计数回退 λ（真批某高杂合样本
实测 λ 2→14、粗估 3.86 Gb→552 Mb，单 ref 重跑等位清理 groups 0→28,773、候选
杂合位点 0→115,243，而 manifest full/partial/missing 20,221/6,063/1,849 与组装
contigs 不变）。混池作业前仍应核对覆盖峰与组装碎片度；重复杂阵
区域会由默认的 dup 自动分组先归并（`--dup-backend jcvi` 可换外部共线性后端）。
默认 dup 分组的实际影响有限（旧区域级口径的 A/B：混合池 recalled 1,193→1,160、
ambig 3,712→3,640；亲本批 recalled 230→225、ambig 4,257→4,156）——主因仍是
证据碎片化+多基因区域混算，后者已由默认基因级判定解决（混合池 recalled 基因
2,911 → 10,670、ambig 覆盖基因 22,367 → 6,640）；组装碎片化仍使基因级 ambig
占 23.6%，这是当前的主要瓶颈。
