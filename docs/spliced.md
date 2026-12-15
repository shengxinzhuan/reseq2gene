# 拼接收纳引擎：默认开启（`--no-spliced` 关闭）

> ← 返回 [README](../README.md) · 英文版：[en/spliced.md](en/spliced.md)

![reseq2gene 拼接收纳模式图](spliced.svg)

为什么需要这个通道：在 Ref-A 属内批（31 个样本，属内点分歧约 10–25%）中，
genes_full 随样本在 4%–56% 之间波动，且 missing 位点 100% 为零定位；“覆盖
≥0.9 但 identity <0.9”全批最多 16 例——丢失发生在**锚定层**，而不是阈值层：
DNA 唯一 k-mer（k=21/25）与蛋白 ≥8aa 连续种子在点分歧下碎裂，多外显子基因在
“整条 contig 一个起点 + 无间隙投影 `pl.start+i`”的列投票模型中无法串联。
该通道默认调用 **miniprot** 子进程（与 `predict` 外调 python、dupscan 外调
jcvi 的做法相同）：对**零定位**的 contig（≥300 bp，未被 DNA、蛋白或 PE 通道
定位）与基因蛋白库（GFF 的多 CDS 拼接翻译）运行
`miniprot -t CPU -G <max_intron>` 做蛋白到基因组的剪接比对，沿 `cs:Z` 比对串
在能够完全配平的断点切出**无缺口外显子块**，带 `qstart` 进入同一套列投票。
内含子列如实留 N（不计入 covered）；块内 indel 强制断块，所以下游列坐标不随
参考投影漂移；真删除位点保持零定位、如实为 missing——不虚报的语义与默认通道
完全一致。

```bash
reseq2gene assembly r1.fq.gz r2.fq.gz \
    --ref ref.fa --gff ref.gff3 --dup-groups ref.dup_groups.tsv \
    --k 25 --flank 5000 --cpu 32 -o out/reseq        # 无需旗标：默认开启
reseq2gene assembly … --no-spliced -o out/reseq      # 关闭：回到旧默认路径
```

| 参数 | 默认 | 含义 |
|---|---|---|
| `--no-spliced` | 关（即通道开启） | 关闭拼接收纳；关闭后的全部产物与开启前默认路径逐字节一致 |
| `--spliced` | —（兼容保留） | 通道已默认开启，写出为纯 no-op（兼容旧脚本） |
| `--miniprot-bin` | `miniprot` | 引擎路径（裸名查 PATH；带目录按文件解析） |
| `--spliced-min-contig` | 300 | 交给引擎的最小 contig 长度（bp） |
| `--spliced-min-block` | 24 | 进入列投票的最小定位块长度（密码子数） |
| `--spliced-max-intron` | 200000 | 最大内含子（直传 miniprot `-G`） |

产物与可观测性：stderr 提示 `spliced: miniprot 摆放块=N 本通道放置 contig=N
查询库=N`；JSON 键 `spliced_placements` / `spliced_contigs` /
`spliced_queries` / `spliced_no_cs` 仅在开启时写入；工件
`<out>[.画布].spliced.paf` 与这些键同生同灭；manifest 的 `sources` 列新增
独立标识 `spliced`（与其他来源并列）。

边界与已知行为：默认开启后引擎预检**提前**——找不到 miniprot 时 `assembly`
在开始即报错退出（rc≠0），并提示 `--miniprot-bin`（先于输入文件检查），不会
静默降级；`--no-spliced` 的产物与引擎完全无关；同时给出 `--spliced` 与
`--no-spliced`，或在 `--no-spliced` 下传入伴侣参数，都会按意图矛盾报错；无
注释的纯 de novo 运行会静默跳过该通道（零影响，与 fill-gaps 的跳过提示同理）。

**三种模式统一默认开启**（同一定位层通道，不做模式分叉）：pan 多参考 = 每张
画布各运行一趟，各用该画布自己的蛋白库；`--phase` = 每张画布重新提取、各重跑
一次 miniprot 并覆写该画布的 `.spliced.paf`（每张画布独立、互不影响，互斥
归属判定不因 spliced 定位而改变——端到端测试中所有 locus 的 lineage 均无
变化）；`--ploidy` = 剂量规则层不计入 spliced 定位（`dup_dosage` 跳过 Spliced
来源，避免剂量口径混算；purge 的门只清理 Dna，spliced 行天然不受影响），只
影响 presence 与列投票层。profile-HMM（BUSCO 式）通道经过评估暂缓——判据与
重启条件见 [references.md](references.md) 末节。真实数据的成本实测见
[bench.md](bench.md)「属内收纳 A/B」节。
