# 拼接收纳引擎：默认开启（--no-spliced 退出）

> ← 返回 [README](../README.md) · 英文版：[en/spliced.md](en/spliced.md)


![reseq2gene 拼接收纳模式图](spliced.svg)

为什么加：Ref-A 属内批（31 样本，属内点分歧 ~10–25%）实测 genes_full 属内
波动 4%–56%，且 missing 位点 100% 零摆放；"覆盖≥0.9 但 identity<0.9"全批
≤16 例——丢点在**锚定层**而非阈值层：DNA 唯一 k-mer（k=21/25）与蛋白 ≥8aa
连续种子在点分歧下碎裂，多外显子基因在"整条 contig 一个起点 + 无间隙投影
`pl.start+i`"的列投票模型里链不起来。通道默认外挂 **miniprot** 子进程
（照 `predict` 外调 python、dupscan 外调 jcvi 的既有制式）：对**零摆放**的
contig（≥300 bp，未被 DNA/蛋白/PE 任何通道放置）× 基因蛋白库（GFF 多 CDS
拼接翻译），以 `miniprot -t CPU -G <max_intron>` 做蛋白到基因组的拼接受纳，
沿 `cs:Z` 纸带在可全账平处切出**无缺口外显子块**，带 `qstart` 进同一列投票
池。内含子列如实留 N（不计 covered）、块内 indel 强制断块故下游列坐标不随
参考投影漂移、真删除位点仍零摆放如实 missing——不谎报语义与默认通道完全一致。

```bash
reseq2gene assembly r1.fq.gz r2.fq.gz \
    --ref ref.fa --gff ref.gff3 --dup-groups ref.dup_groups.tsv \
    --k 25 --flank 5000 --cpu 32 -o out/reseq        # 无需旗标：默认收纳
reseq2gene assembly … --no-spliced -o out/reseq      # 逃生口：回旧默认路径
```

| 参数 | 默认 | 含义 |
|---|---|---|
| `--no-spliced` | 关（即通道开启） | 退出拼接收纳；开启下全部产物逐字节等于开启前默认路径 |
| `--spliced` | —（兼容保留） | 已默认开启，写出为纯 no-op（脚本兼容用） |
| `--miniprot-bin` | `miniprot` | 引擎路径（裸名查 PATH；带目录按文件解析） |
| `--spliced-min-contig` | 300 | 交给引擎的最小 contig 长度（bp） |
| `--spliced-min-block` | 24 | 入列投票的最小摆放块长度（密码子数） |
| `--spliced-max-intron` | 200000 | 最大内含子（直传 miniprot `-G`） |

产物与可观测性：stderr banner `spliced: miniprot 摆放块=N 本通道放置
contig=N 查询库=N`；JSON 键 `spliced_placements` / `spliced_contigs` /
`spliced_queries` / `spliced_no_cs` 仅开启时注入；工件
`<out>[.画布].spliced.paf` 与键同生同灭；manifest `sources` 列新增独立
token `spliced`（行内与其他来源并列）。

边界与已知行为：默认化后引擎预检**前移**——找不到 miniprot 在 `assembly` 起步
即 rc≠0（报 `--miniprot-bin` 提示，先于输入文件检查），不静默降级；
`--no-spliced` 的产物与引擎完全无关；`--spliced` × `--no-spliced` 同时给出、
或 `--no-spliced` 下传伴侣参数，都按意图矛盾报错；无标注的纯 de novo 跑通道
静默跳过（零影响，制式照 fill-gaps 跳过提示）。

**三模式统一默认开**（同一摆放层通道，不做模式分叉）：pan 多参考=逐画布各跑
一趟、各用该画布自己的蛋白库；`--phase`=逐画布重提取各重跑一次 miniprot 并
覆写该画布的 `.spliced.paf`（各画布独立、互不污染，互斥归属判定不因 spliced
摆放改判——端到端夹具实测全 locus lineage 零变化）；`--ploidy`=剂量四律层不
计 spliced 摆放（`dup_dosage` 跳过 Spliced 来源防剂量口径混算；purge 的门只
清 Dna，spliced 行天然免疫），只影响 presence / 列投票层。profile-HMM
（BUSCO 式）通道经评估暂缓——判据与重启条件见
[docs/references.md](references.md) 末节。真批成本实测见 [bench.md](bench.md)「属内收纳 A/B」节。
