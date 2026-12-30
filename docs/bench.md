# 实测与性能

> ← 返回 [README](../README.md) · 英文版：[en/bench.md](en/bench.md)

## 实测

某植物基因组 + 近缘种重测序数据（PE 150 bp，约 19×；合作数据，全文以匿名代号
Ref-A 指代该参考）：

- 参考基因组 386 Mb，27,381 个基因；伪基因组 356 MB，482 条记录；
- 2,000 个候选保守基因经 ORF 过滤后剩 1,805 个（8,219 个 CDS，2.24 Mb）；
- 训练集自评估 accuracy ≈ 0.606；
- 全伪基因组 Augustus 预测输出 `predictions.gff3` / `.gtf`。

同一伪基因组上的外部对照（ANNEVO，13 分钟，20,824 个基因 / 25.96 Mb CDS），
按 CDS 与参考注释比较（只统计非 N 区域内的 19,552 个参考基因）：

| 层级 | Sn | Pr | F1 |
|---|---:|---:|---:|
| Base | 86.40 | 81.30 | 83.77 |
| Exon | 74.40 | 71.90 | 73.13 |
| Locus | 46.40 | 45.10 | 45.74 |

基因级 CDS 覆盖：≥50% 占 78.6%，≥95% 占 66.7%，中位数 100%。BUSCO
（embryophyta_odb10，蛋白模式）C 86.2% [S 84.6%, D 1.6%]，参考注释本身为
C 82.2%。

### dup 分组全集评测：ANNEVO + BUSCO 三路对比

回填的目的是补全本应存在的基因，而不是制造假重复；这一判断需要独立的预测器
来检验。同一套 Ref-A 数据生成的三版伪基因组（不开分组 / internal / jcvi，均
为全功能产出），走同一条下游流程：ANNEVO（Magnoliopsida 模型）基因预测 →
gffread 抽蛋白 → BUSCO 6.1（proteins 模式，embryophyta_odb10，n = 1,614）：

| 伪基因组 | 定位覆盖 | 预测蛋白 | Complete [S / D] | Fragmented | Missing |
|---|---|---|---|---|---|
| 基线（`--no-dup-groups`） | 206.0 Mb | 20,538 | 86.1% [84.4 / 1.6] | 4.1% | 9.9%（159） |
| `--dup-groups` internal | 208.6 Mb | 20,579 | 86.0% [84.3 / 1.7] | 4.3% | 9.7%（157） |
| `--dup-groups` jcvi | 225.2 Mb | 20,948 | 86.1% [84.5 / 1.6] | 4.3% | 9.6%（155） |

- **无副作用**：完整性 C 全程持平（±0.1 pp 是若干 BUSCO 恰好落在 hmmsearch
  阈值线上、随运行抖动的结果——上文锚点的 86.2% 与基线行 86.1% 之差即此，
  不构成回归），重复率 D 保持不变（1.6%↔1.7%）——回填按设计补回的是“同一份
  基因”，BUSCO 的单拷贝预期没有被破坏；
- **方向正确**：Missing 单调下降（159 → 157 → 155），与基因 `missing`
  28 → 15 / 69 → 27、定位覆盖合计 +2.51 / +19.2 Mb、预测蛋白 +41 / +410
  同向——基因体真正进入画布后，预测器才给出更多全长模型。

三路伪基因组都各自通过 md5 冻结校验，输入侧无漂移。

### 泛基因组 A/B：四画布 vs 单参考（Ref-B，ANNEVO + BUSCO）

Ref-B 四基因组链的完整性端使用与上节相同的下游流程（ANNEVO Magnoliopsida
预测 → gffread 抽蛋白 → BUSCO 6.1 proteins，embryophyta_odb10，n = 1,614）；
对照为同一份系内样本 reads 以单参考（系内画布）全功能运行的基线：

| 伪基因组 | 耗时 | 峰值内存 | full / missing 基因 | 定位覆盖 | 预测蛋白 | Complete [S / D] | F | M |
|---|---:|---:|---|---:|---:|---|---:|---:|
| 单参考基线 | 13 m 02 s | 33.8 GB | 22,092 / 197 | 103.6 Mb | 19,631 | 98.0% [97.1 / 0.9] | 1.3% | 0.7%（11） |
| pan 四画布（系内画布切片） | 1 h 48 m | 33.8 GB | 22,344 / 29 | 104.5 Mb | 19,663 | 98.1% [97.1 / 1.0] | 1.4% | 0.6%（9） |

- **借回是真实收益**：manifest missing 197 → 29（−85%），系内画布切片有
  142 个基因 / 401.6 kb 以 `dup_share=xspecies` 借回；这一方向在独立预测器上
  得到验证——BUSCO Missing 11 → 9、C +0.1 pp、S 持平；D 15 → 16 是 ±1 个 BUSCO
  的 hmmsearch 阈值线噪声（与 Ref-A 三路评测中的现象相同），不构成重复率上升；
- **成本分布不均、内存无增量（归因已修正）**：8 倍耗时名义上来自 Phase B
  逐画布各运行一遍（Phase A 仍然全局只做一次），但轮换声明顺序 + 分段计时
  表明大头是**某一张画布数据特异的 purge 爆炸**（约 98%，与声明位置无关；
  见 [pan.md](pan.md)「画布裁剪」节的归因修正）——按画布数线性外推会高估
  并行或裁剪的收益；在 `--allele-pair-budget` 熔断下同开关复跑，四画布耗时
  41 m 22 s；峰值内存与单参考完全相同（33.8 GB，由 read-cache 主导，与画布数
  无关）。

### 10-trio 泛基因组结构提升实验（35×，单参考 B vs pan {A,B,C}）

设计：Brassicaceae 13 物种面板中按 mash 距离挑出 10 组三元组 `((A,B),C)`，
每组以 B 为焦点物种（其 35× reads 重建后与归档 `d35x` 段数逐组核对），对照臂
= 单参考 B，试验臂 = pan `{A,B,C}`（`--pan-loci loci.tsv`），两臂同用默认
flags（`--cpu 16 --miniprot-bin`，k=25 / flank=5000 / spliced 默认开）。评估把
参考注释结构投影到 `target_pseudo.fa`（`ref_struct_eval.py`）：ORF 完整（ATG
起、长度 3 倍数、无内部终止、末终止）、exon 错配碱基数、exact-to-ref
transcript、剪接位点二核苷酸一致数。

| 版本 | ΔORF-intact 均值 | 胜/平/负（组） | Δ错配 bp 均值 | 改善组数 | Δexact 合计 | Δsplice 合计 |
|---|---:|---|---:|---:|---:|---:|
| 初版（pan-loci gang 全合并） | −183.6 | 0 / 0 / 10 | +93,663.9 | 0/10 | −587 | −2,251 |
| 修复 `dup_groups_for_species` 近邻切分 | −3.9 | 0 / 3 / 7 | +4,639.6 | 1/10 | −5 | −64 |
| 旧默认（pan-loci gang）+ xspecies 同步进 `target_pseudo.fa` | +2.30 | 7 / 0 / 3 | −155,168.5 | 10/10 | +10 | +293 |
| **现默认**：auto dupscan 分组（与单参考同源）+ xspecies 同步 | **+6.30** | **9 / 1 / 0** | **−167,569.9** | **10/10** | **+15** | **+371** |
| **最终版**：现默认 + exon-aware xspecies + ORF 门（10-trio xp4） | **+10.40** | **10 / 0 / 0** | **−230,459.5** | **10/10** | **+24** | **+2,519** |
| **新最终版**：xspecies CdsN 触发（放宽高覆盖 CDS 缺口）+ 掩码 ORF 门（10-trio xr_xp） | **+1,119.50** | **10 / 0 / 0** | **−425,218.0** | **10/10** | **+1,360** | **+7,226** |

- **根因与修复**：初版 `dup_groups_for_species` 把同 seqid 上相距数十 Mb 的
  pan-locus 成员也并成 tandem gang，`merge_gang_regions` 的凸包会吸收中间
  整段 region（如 atha 画布 965→418 region 的实测极端）；改为按相邻成员间隙
  > `DupParams::default().window_bp`（500 kb）切分局部簇后，ΔORF-intact 均值
  −183.6 → −3.9（3 组持平），Δ错配 +93.7 kb → +4.6 kb。本节之前的 pan 实测
  （Ref-B 泛基因组 A/B、pan-prune、pan-assist A/B）在画布内分组默认切换为
  auto dupscan 之前采集（旧 pan-loci gang；`RESEQ_PAN_DUP_LOCI=1` 可恢复旧
  分组；xspecies→pseudo 同步为后加改动）。
- **xspecies 之前为什么进不了伪基因组**：Phase C 的 xspecies 回填只写画布
  region 共识（manifest/genes/regions 可见），`target_pseudo.fa` 由
  placements 涂色 + （仅 `--fill-gaps`/`--local-assemble` 时）
  `fill_pseudo_from_region` 生成——默认 flags 下借来的碱基不会出现在 pseudo，
  依赖 pseudo 的预测器因此看不到任何 pan 增益。新增
  `DupAnnotation::xfill_pos` 记录 xspecies 实际填过的坐标，`write_pseudo` 在
  未开 `--fill-gaps`/`--local-assemble` 时把这些坐标按"只填 N"同步进 primary
  pseudo（第二套等位 pseudo 不混入；非 pan / 无 xspecies 填充时为空操作，
  产物逐字节不变）。
- **结果**：10 组 ΔORF-intact 均值由 −3.9 转 **+2.30**（7 胜 / 0 平 / 3 负：
  +6 / +4 / −2 / +13 / +2 / +9 / +2 / −8 / −4 / +1），exon 错配 **10/10 组
  下降**（均值 −155,168.5 bp），exact-to-ref +10、splice 一致 +293；manifest
  增益与修复版持平（full 均值 +415.3、missing −193.4、xspecies 合计 8,695
  个基因）。残余 3 组负值来自画布内 dup 分组方式（pan-loci gang vs 单参考
  auto dupscan）的差异；**现默认**已把 pan 画布的种内 dup 分组统一为
  auto dupscan（与单参考 ctrl 同源，`--dup-backend` 可选 jcvi、
  `--no-dup-groups` 关闭），10 组 ΔORF-intact 均值 **+6.30**（9 胜 / 1 平 /
  0 负：+7 / +7 / +1 / +13 / +15 / +16 / +2 / +1 / 0 / +1），错配 10/10 组
  下降（均值 −167,569.9 bp），exact +15、splice +371；该底座下 manifest 增益
  为 full 均值 +327.0、missing −194.2、xspecies 合计 9,074 个基因（与旧
  分组底座 +415.3 的差异来自 ctrl 分组基线不同，同底座纯 xspecies 效应即
  本行）。
- **消融（pilot B=ahal）**：
  - `--fill-gaps` 底座（读段共识补洞也进 pseudo）：CTRL 11,721 → CTRL_FG
    14,128（+2,407），错配 5,134,926 → 4,496,826（−638,100）；在 CTRL_FG 上
    `pan_fg_auto`（xspecies + auto dupscan 分组）14,128 → 14,145（**+17，
    0 失**）、错配 −112,156 bp、exact 1,121 → 1,123、splice +54——纯 xspecies
    净贡献；pan-loci 分组版本 `pan_fg` 为 14,150（得 29 / 失 7）。
  - 默认 flags + auto dupscan 分组（现默认）：pan 11,721 →
    11,728（+7，0 失），错配 −138,388 bp，exact +1，splice +64；同组旧
    pan-loci 分组版本 pan_xp 为 11,725（+4，含 4 失）——旧表残余负组即来自
    这一分组差异。
- **exon-aware xspecies + ORF 门（本轮）**：`xspecies_backfill` 改为按供受体
  注释的外显子块逐块 5' 锚定投影（块间独立重置），内含子块按 5'/3' 两端各
  锚定一半；供体按受体 CDS 的 ORF 质量择优，并拒绝新引入内部终止的供体
  （宁留 N）；若全部供体被拒则回退为只填非 CDS 位点。默认 flags pilot
  （B=ahal）：11,721 → 11,733（**+12，0 失**；旧 auto 分组 +7），错配
  5,134,926 → 4,952,044（−182,882 bp；旧 −138,388），exact +1，splice
  84,658 → 84,993（+335；旧 +64）；xspecies 758 基因 / 793,249 bp。ORF 门
  非 CDS 回退 + pseudo GFF `xspecies_bp=` 属性（xp4/fg4）在 pilot 上进一步
  使 manifest full 增益 +347→+349、+291→+295，missing −121→−122、−102→−108，
  xspecies 基因 753→769、496→537（intact / 错配不变）。
- **最终版 10-trio 全量结果（xp4/fg4；默认与 `--fill-gaps` 两轨各 10 组）**：
  最终版代码（exon-aware xspecies + ORF 门/非 CDS 回退 + auto dupscan +
  pseudo GFF `xspecies_bp=`）在 10 组全部重跑；单参考 ctrl 臂自检重跑 21/21
  产物 md5 与既有 ctrl 一致后复用。
  - 默认轨（xp4）：ΔORF-intact 均值 **+10.40**，**10 胜 / 0 平 / 0 负**
    （+16 / +12 / +5 / +19 / +23 / +21 / +3 / +2 / +2 / +1），错配均值
    **−230,459.5 bp**（10/10 改善），exact 合计 **+24**、splice 合计
    **+2,519**；manifest full 均值 **+305.9**、missing **−191.7**、xspecies
    合计 **9,004** 个基因。
  - `--fill-gaps` 轨（fg4，表见下）：ΔORF-intact 均值 **+30.30**（**9 胜 /
    1 平 / 0 负**：+64 / +44 / +2 / +32 / +88 / +65 / +1 / +4 / +3 / 0），
    错配均值 **−204,634.8 bp**（10/10 改善），exact 合计 **+33**、splice
    合计 **+3,057**；manifest full 均值 **+341.6**、missing **−170.9**、
    xspecies 合计 **6,604** 个基因。
  - 与旧版相比，默认轨错配 −167,569.9 → −230,459.5 bp、splice 合计 +371 →
    +2,519，结构正确度增益明显扩大；ORF 门宁可留 N，因此 manifest full
    增量略降（+327.0 → +305.9），这是“结构优先于多填碱基”的预期取舍。
- **新最终版 10-trio（xr_xp/xr_fg；CdsN 触发 + 掩码 ORF 门）**：xspecies
  受体触发从“仅低覆盖”放宽为“低覆盖或 CDS 仍含 N”（高覆盖基因的 CDS 小缺口
  也借回）；ORF 门改为只掩掉会新引入内部终止的 CDS 密码子（宁留 N，其余位点
  照常借入），不再整供体拒绝/整段回退。10 组全部重跑（单参考 ctrl 复用同一
  二进制自检）：
  - 默认轨（xr_xp）：ΔORF-intact 均值 **+1,119.50**，**10 胜 / 0 平 / 0 负**
    （+775 / +980 / +379 / +2,500 / +3,091 / +1,385 / +482 / +925 / +400 /
    +278），错配均值 **−425,218.0 bp**（10/10 改善），exact 合计 **+1,360**、
    splice 合计 **+7,226**；manifest full 均值 **+2,948.3**、missing
    **−194.2**、xspecies 合计 **146,366** 个基因。
  - `--fill-gaps` 轨（xr_fg，表见下）：ΔORF-intact 均值 **+374.00**（**10 胜 /
    0 平 / 0 负**：+547 / +432 / +92 / +474 / +922 / +508 / +89 / +578 / +33 /
    +65），错配均值 **−310,775.6 bp**（10/10 改善），exact 合计 **+191**、
    splice 合计 **+5,838**；manifest full 均值 **+982.9**、missing
    **−174.9**、xspecies 合计 **35,400** 个基因。
- **10-trio `--fill-gaps` A/B（最终版 fg4；两臂同开 `--fill-gaps`）**：

  | 底座 | ΔORF-intact 均值 | 胜/平/负（组） | Δ错配 bp 均值 | 改善组数 | Δexact 均值 | Δsplice 均值 |
  |---|---:|---|---:|---:|---:|---:|
  | 单参考 `--fill-gaps` → pan `--fill-gaps`（最终版 fg4） | **+30.30** | **9 / 1 / 0** | **−204,634.8** | **10/10** | **+3.3** | **+305.7** |
  | 单参考 `--fill-gaps` → pan `--fill-gaps`（新最终版 xr_fg） | **+374.00** | **10 / 0 / 0** | **−310,775.6** | **10/10** | **+19.1** | **+583.8** |

  逐组 ΔORF-intact：+64 / +44 / +2 / +32 / +88 / +65 / +1 / +4 / +3 / 0
  （0 组 intact 丢失）；manifest full 均值 +341.6、missing −170.9、xspecies
  合计 6,604 个基因。同底座 pilot 上旧 xspecies 代码仅 +17 / −112,156 bp；
  回退前 fg 10 组均值为 −204,605.7 bp / splice 均值 +292.4（最终版略优）。

### pan 辅助解图 A/B：延迟裁决（Ref-B 四画布）

同一份系内样本 reads × 同一四画布 `loci4.tsv`（25,189 个 pan-locus / 122,920
条 RBH 边，见 [pan.md](pan.md)），`--no-spliced` + `--allele-pair-budget 1e7`
（对齐 prune 与熔断两批先例），其余开关 `--k 25 --flank 5000 --alt-pseudo
--max-recall --fill-gaps --local-assemble --read-cache ram`；16 线程/臂、两臂
并发（≤2 并发）。OFF 臂不加旗标，ON 臂加 `--pan-graph-assist`（默认
`--pan-graph-assist-min-len 60`）：

| 臂 | 耗时 | 峰值内存 | 坟场账本 | 锚定命中 | 复活（行/条目） | 填 N |
|---|---:|---:|---:|---:|---:|---:|
| OFF | 55 m 33 s | 24.19 GB | — | — | — | — |
| ON | 1 h 00 m 16 s | 24.20 GB | 730,903 | 28,877 | 16 / 15 | 682 bp |

- **坟场账本构成**：cleanup 败者 730,903 条——`tip_left` 320,760 / `tip_right`
  186,608 / `bubble_lost` 223,535；长度 25–338 bp（中位 36；<100 bp 占
  728,281，≥500 bp 为零）——典型 de Bruijn 图端点 fray 与短泡，符合预期。
  98.9% 短于默认 min-len 60（691,132 `reject_short`），候选 39,771 条。
- **复活率低是实测边界（不预调参）**：候选对四画布问题位点（问题 region 数
  191 / 194 / 189 / 165）共产生 28,877 次 `place_contig` 锚定命中（≥2 锚点、
  2× 支配），但只有 **16 行 / 15 条**（全部 `bubble_lost`，长 60–137 bp）通过
  "必须真实提高此前非 full 基因体 covered"校验并回写（回滚的命中不追加
  摆放），累计 682 bp（按声明序画布：10 行 / 524 bp、3 / 96、1 / 3、2 / 59）；
  短 tip 无一通过（长度与锚点/支配门）。其余命中落在侧翼或已覆盖位置。
- **对 manifest 的影响（15 个基因）**：`sources` 出现 `panrescue` 的行共 15
  （9 / 3 / 1 / 2）；其中 2 行 partial→full（第一画布），其余为 covered /
  identity / placements 的数值改善。四画布 full/partial/missing 仅第一画布
  +2 / −2 / 0（22066/539/32 → 22068/537/32），其余三画布不变。成本在噪声内：
  ON 1 h 00 m 16 s vs OFF 55 m 33 s（+8.5%，两臂并发共享 IO），峰值内存
  24.19 → 24.20 GB（+10 MB）；Phase A 产物（contigs/scaffolds/
  scaffold_placements）两臂逐字节相同。
- **P1 剂量门（expect_copies）漂移只落在被声明为多拷贝的 region**：
  `expect_copies_for_regions` 给出 expect ≥2 的 region 431 / 512 / 495 / 398
  （约 12%）；这些 region 上 OFF 的 allele 组 5,167 / 4,421 / 4,707 / 5,060
  在 ON 只剩 22 / 20 / 30 / 18（其余拷贝对不再被二倍体先验当等位合并，宁留
  勿删）。expect=1 的 region 两臂 allele_groups **完全一致**（11,532 / 12,074
  / 11,851 / 10,495）→ 无外溢漂移。四画布合计（第一画布例）allele_groups
  16,699 → 11,554、purged_placements 16,756 → 11,591、het_sites 57,202 →
  39,355、定位数 +5,175；consensus 影响极小：covered_bp 合计 +447 bp（含
  复活 524 bp），manifest 行漂移 ~1000/画布几乎全是 placements +1..+15 与
  identity ±0.02 内（covered_bp 有变化的行仅 12 / 6 / 6 / 4 行），无 status
  回归；dup 相关漂移行（`dup_dosage` 列）23 / 22 / 23 / 25 行。
- **漂移产物集**：OFF 臂无 `out.pan_graveyard.tsv`、无 `panrescue` 来源、无
  `pan_*` 键（与不带旗标基线逐字节）；ON 臂每画布 12 个 target 产物 +
  `pan_locus.tsv` / `pan_pseudo.*` / `assembly_stats.json` 漂移，Phase A 的
  contigs / scaffolds / scaffold_placements 逐字节相同。merge 语义是"等价而非
  逐字节"（同 prune 先例）：见 [pan.md](pan.md)「辅助解图」节的漂移边界。
- **复现性**：ON 臂独立第二跑（同参、16 线程）49 m 23 s / 24.31 GB，76 个产物
  md5 与首跑**逐文件全同**（自检脚本 `work/pan_assist_ab/check_on2.py`），新基线
  冻结为 `work/pan_assist_ab/on.md5`；首跑 1 h 00 m 16 s 含与 OFF 并发共享 IO
  的窗口，与第二跑之差不是语义漂移。

### 属内收纳 A/B：拼接收纳（Ref-A 属内批·最难样本）

同一份样本、同一制式（与原始批相同的参数：dup-groups + k25 + flank5000 +
cpu 32）各运行一遍。该样本是属内批中缺失最重的：genes_full 3745/27381，
3040 个 missing 位点全部零定位（本轮二进制复跑，manifest 逐列等于原批）：

| 跑法 | 耗时 | 峰值内存 | full / partial / missing（全部零定位） | spliced 定位 |
|---|---:|---:|---|---|
| `--no-spliced`（=旧默认） | 12 m 56 s | 48.15 GB | 3745 / 20596 / 3040 | — |
| 拼接收纳（**现默认**） | 12 m 39 s | 48.15 GB | 3658 / 20722 / 3001 | 2638 块 · 534 contig（查询库 26232 蛋白，无 cs 记录 0） |

- **救回**：missing 3040 → 3001（−39；翻转矩阵：missing→full 2、missing→
  partial 37、partial→full 9）；1380 行 manifest 新带 `spliced` 来源；
- **成本在噪声内**：耗时 12 m 56 s → 12 m 39 s、峰值内存 +4 MB——miniprot
  一趟（26232 蛋白 × 534 contig）没有抬升任何一道阶段；
- **救回幅度为何只有 −1.3%（实测边界）**：该样本的残余缺失在 **contig 层**
  ——3001 个位点连可定位的 contig 都没有（reads 未收集/组装缺口/真删除）。
  本通道是**收纳器**而不是**召回器**：它把已组装但零定位的 contig 捡回位点；
  位点上没有 contig 时，任何蛋白层引擎都无法凭空生成序列。这也是
  profile-HMM 重启判据（[references.md](references.md) 末节）所对应的具体
  数字形态；
- **full 净减少 87 不是回归，而是诚实降级**：98 行 full→partial 全部同时新带
  `spliced` 来源且 covered_bp 下降（均值 −141 bp；抽查某位点——编号匿名——
  covered 1776→1496、identity 反而升高 0.9758→0.9799，17/98 本就是 dup 组
  成员）——第二份拷贝进场后，列投票把分歧列如实翻为 N，full 判定门
  （covered_frac ≥ 0.9）随之破线。原先那是“全位点单一共识”的虚报形态，现在
  是两拷贝歧义的如实形态；
- **测试数据与真实数据各说明一端**：多外显子链重建（3700 bp 内含子差导致
  蛋白簇碎裂）是合成测试数据 32/32 验证过的能力面；本最难样本的缺失谱由
  contig 层缺口主导。两个事实同时列出，不互相替代。

**默认化时的双轨守护实测**（与「性能」节同一数据、同一组参数）：
`--no-spliced` 轨 12 项冻结产物 **ALL12**（耗时 15 m 29 s / 43.34 GB——旧默认
路径逐字节无损）；默认轨独立运行两次，13 项（12 产物 + `spliced.paf`）**逐
字节自洽**，基线 `bench/baseline_refA_spliced.md5` 冻结入库（首次运行 14 m
50 s / 43.52 GB，与守护轨的差异在噪声内）。该样本（属内批高召回端）spliced
ON 前后 full 20188→20202、partial 5089→5110、missing 2104→2069（−35；提示
3944 块 · 731 contig）——方向与最难样本一致，幅度因样本谱各异。兼容臂
`--spliced` 在新二进制上与旧 ON 轨产物 **5/5 逐字节一致**（实测为纯 no-op）。

## 性能（assembly 实测）

> 本节性能表与上方初始锚点在默认化之前测得，口径为 `--no-dup-groups`（旧默认
> 路径仍可用 `--no-dup-groups` 逐字节复现）；开启默认 dup 分组后的 A/B 见
> [dup.md](dup.md) 的实测节。冻结基线：旧无分组轨
> `bench/baseline_refA_local_fast.md5` / `bench/baseline_refA_spliced.md5`
> （`--no-dup-groups` 逐字节命中），新默认轨 `bench/baseline_refA_dup.md5` /
> `bench/baseline_refA_spliced_dup.md5`（两跑自洽后冻结）。

同一份数据（PE 150，3,134 万对 reads；参考 386 Mb / 27,381 个基因），
`--cpu 64 --k 25`，并开启全部可选功能（`--max-recall --fill-gaps
--local-assemble --alt-pseudo`）：

| 模式 | 总耗时 | 峰值内存（VmHWM） | 产物一致性 |
|---|---|---|---|
| 基线（v0.1，read-cache 前版本） | 19 min 43 s | **55.3 GB**（unitig 期；计数结束 32.0 GB） | — |
| 默认（`--read-cache ram`） | **15 min 57 s** | **43.5 GB** | 12 项冻结 md5 全同 ✓ |
| 低驻留（`--read-cache disk`） | **14 min 37 s** | **34.2 GB** | 12 项冻结 md5 全同 ✓ |
| 低内存近似（`--count-backend sketch --read-cache disk --max-mem 16G`） | 15 min 18 s | **20.4 GB** | 近似模式（solid 集合含约 fp 假阳性、极少数计数 ±1），不做字节对拍 |

计数路径（精确表 → Bloom 门控 solid-only）与 reads 缓存形式（常驻 → 磁盘
流式）是两组正交开关；默认路径保持**字节级可复现**，磁盘缓存反而更快（省去
11 GB 缓冲区的分配与首次访问开销）。S3 并行化后默认路径复测 15 min 17 s /
43.4 GB，各阶段耗时（s）：count 247 → unitig 232 → cleanup 34 → scaffold 90 →
target 73 → gapfill 84 → local-asm 131（count 受共享盘 IO 影响波动约 ±20%）。

参考：Easy353 作者报告每样本 <30 min / <10 GB，但其只处理 353 个位点且任务
定义不同，与上表不构成直接对比；本表为全注释 27,381 个基因 + 伪染色体 + 等位
清理 + 二级补洞的全流程。

**混合池（两亲本等量混合，四单倍型）内存优化实测**：该批计数表恰为 2^32 槽，
旧 `slot_mode` 边界把满表误判成"槽号放不进 u32"，unitig 阶段退回 u64 键集合
（64 分片重插）导致瞬态峰值。分步同口径（混合池全功能 flags）单跑结果：
1. 修 `slot_mode` 边界 + 提前释放 `keys`/`visited`：VmHWM **141.9 → 99.5 GB**
   （−42.4 GB）；27 个产物逐字节一致；
2. RAM read-cache 紧致编码（2-bit ACGT + 稀疏异常表/4-bit 回退，解码到可复用
   缓冲）+ unitig 拼接先去 `keys`、原地 dedup、块内向量收缩：VmHWM **99.5 →
   80.6 GB**（−18.9 GB），该步 27 个产物仍逐字节一致；
3. 固定计数分片 64 + unitig 分块 64（不再绑定 `--cpu`，output 跨线程数确定；
   16 线程守卫与历史 `--cpu 64` 冻结基线 ALL12/ALL13/ALL13/ALL14 + ALL5
   逐字节命中）：最终 16 线程混合池 VmHWM **75.0 GB**（**累计 141.9 → 75.0 GB，
   −66.9 GB / −47.1%**），count HWM 63.6→45.8 GB、unitig HWM 141.9→75.0 GB，
   ploidy 计数与优化前一致（recalled 8,870 / collapsed 1,933 / lowdepth 7,190 /
   absence 3,500 / ambig 6,640）。墙钟：16 线程 60:11（48 线程 45:31，线程数
   不同不可直接比）；残余峰值主要来自精确计数表 42.95 GB、紧致 read-cache
   约 5.5 GB 与 unitig 临时；需要更低内存时可用已有的 `--read-cache disk` /
   低内存近似后端。
