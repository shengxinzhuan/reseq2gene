# 串联/邻近重复基因：dupscan（默认自动）

> ← 返回 [README](../README.md) · 英文版：[en/dup.md](en/dup.md)

参考注释中位置相近的近同拷贝（例如串联三拷贝，或紧邻其母基因的一个复制
基因）会干扰逐位点的独立投票：两个拷贝的锚点证据几乎相同，同一位点会收到
两种“同样正确”的碱基；多数投票无法通过，碱基被判为 N，假杂合位点数量陡增，
等位清理还可能把真正的旁系同源拷贝当作冗余序列删除。**`assembly` 默认自动做
dup 分组**（单参考直接自动扫描；pan/phase 的每画布分组来自 panloci），做法是
**先归并、联合招募、完成后再回填**：

```bash
# 默认：自动分组（internal 后端），写 out.dup_groups.tsv 与 manifest dup 列
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz --ref ref.fa --gff ref.gff3 -o out

# 后端选择（唯一要选的）：外部共线性后端 jcvi
reseq2gene assembly ... --dup-backend jcvi \
    --jcvi-python $CONDA_PREFIX/envs/reseq2gene-jcvi/bin/python -o out
```

- **后端与开关**：默认 `internal`（本仓 Rust 实现，秒级，只比“同染色体 + 邻近
  窗口”内的基因）；`--dup-backend jcvi` 改用外部共线性证据，需
  `--jcvi-python` 或 `RESEQ2GENE_JCVI_PYTHON` / `RESEQ2GENE_PYTHON` 回退；
  pan 的每画布分组由 `panloci` 生成，后端在 `panloci --dup-backend` 上选。
  `--dup-groups FILE` 直接读显式分组表（覆盖自动扫描）；`--no-dup-groups`
  关闭自动分组、回到旧默认路径（逐字节等价，双轨守卫钉死）；0 组时不写
  `out.dup_groups.tsv`、不追加 manifest 四列与 JSON 键。单独跑
  `reseq2gene dupscan --ref ... --gff ... -o groups.tsv` 仍可用于出表与参数调优。
- **算法（dupscan，内部后端，结果确定、不依赖外部工具）**：把 GFF 的 CDS 按基因
  聚合 → 构建 canonical DNA k-mer（默认 17，可容忍 2–3% 分歧）的 bottom-32
  MinHash 签名 → 只在“同一染色体 + 邻近窗口（10 个基因 / 500 kb）”内两两比较
  Jaccard 相似度 → 以连通分量为一个重复基因群（gang）；成员间间隙 ≤ 50 kb 记为
  tandem，否则记为 proximal；成员再沿注释层级解析回基因名。全基因组范围的远端
  共线性不在内部后端的能力范围内（可使用 jcvi 等外部后端，产出同格式的结果
  文件）。
- **联合招募**：同一个重复基因群的基因区在参考坐标上合并为一个凸包范围
  （为了保持 k-mer 的全局唯一计数，与该范围相交的邻近基因区也会被一并纳入；
  它们照常输出，但不计为群成员）。投影、补洞与局部组装都在该范围上进行，各
  成员照常切回，坐标体系不变。全部完成后做一次**回填**：把覆盖最充分成员的
  基因体共识序列按 5' 端锚定、平移对齐，只填补 N 位点，复制给覆盖不足的兄弟
  成员——不做重新比对，因此由 indel 造成的错位仍然保留为 N；manifest 用
  `dup_group` / `dup_share`（direct / shared / none）如实记录每个基因的序列
  来源。
- **群内相位**：等位清理（purge）只在合并域内比较“同一位点的两条等位”。如果
  一对定位结果分别属于**不同成员拷贝**（判定条件：单条定位覆盖该成员基因体
  的 ≥50%，且主导优势 ≥2× 次位），则不再互相清理——这类定位正是塌缩串联区
  产生假杂合的根源。manifest 相应追加 `dup_hap`（携带该成员 primary 定位的
  contig 编号，编号相同表示同一份共识来源）与 `dup_dosage`（成员基因体上保留
  定位的 k-mer 覆盖均值 ÷ 样本 λ：双等位 ≈1，n 拷贝塌缩 ≈n，样本缺失该拷贝
  ≈0；λ 未知时输出 `-`）。

实测（匿名代号 Ref-A 的真实参考，386 Mb / 27,381 个基因，同一份 PE150 数据，
`--cpu 64` 全功能；以下 A/B 在默认化之前测量，基线 = 不带分组、现用
`--no-dup-groups` 复现，internal = 现在的默认）：dupscan 耗时 **1.5 s /
524 MB**，检出 **368 个重复基因群（tandem 317 / proximal 51），涉及 795 个
基因（3.0%）**。开启分组后总耗时 **15 min 28 s / 43.2 GB**（无分组基线
16 min 07 s，12 项冻结 md5 **全部一致 ✓**）：region 7,060 → 6,811（吸收邻近区域 67 个），定位数
**+17,512**（近同拷贝区域不再因跨拷贝歧义而丢失锚点），覆盖总量 **+2.51 Mb**；
成员基因 `full` 467 → **586**，`missing` 28 → **15**，覆盖合计 **+84,815 bp
（+5.3%）**，回填为 **359 个成员借入 140,216 bp 共识**（`dup_share=shared`）。
非成员的 26,586 行中有 778 行（2.9%）覆盖变化约 1 bp 至数百 bp 不等——这是
共享域被吸收及 contig 跨域重新择优分配的正常结果。剂量列：**795/795 个成员
均有值**，中位 **0.88**，p95 **2.34**；**51 个成员剂量 ≈0**（样本缺失该拷贝
——正是回填与提示列要暴露的情形）。`dup_hap` 标注 17/795（其余成员的定位不足
以形成“单条定位覆盖基因体 ≥50%”的主导判定，即宁可不标）。**同群豁免在 Ref-A
上触发 0 次**：等位比较门（重叠 ≥0.8× 较短者）几乎只在同槽位的定位之间触发，
而 Ref-A 的串联拷贝 contig 多为跨拷贝塌缩的骑缝定位（主导判定为二义，按设计
不予豁免）。因此开启分组后的 purged +117 / het +400 仍属同槽位歧义范畴，解决
方向是基于拷贝私有 k-mer 的起源归属；豁免机制的语义由单元测试与合成端到端
测试固定，在拷贝间距小、contig 长的物种上能够生效。

**默认化后的守卫 A/B**（Ref-A 守卫数据，`--no-spliced` 轨，27,381 基因）：
无分组 `full` 20,188 / `partial` 5,089 / `missing` 2,104 → 默认自动分组
`full` 20,284 / `partial` 5,006 / `missing` 2,091；manifest 的 `dup_share`
为 direct 421 / shared 359 / none 15，自动分组表 368 组覆盖 795 个基因。

## jcvi 后端（`--dup-backend jcvi`）

内部后端只比较“同一染色体 + 邻近窗口”内的基因；分歧更大或窗口外的旁系扩张
可以改用外部共线性证据（需要单独的环境 `environment-jcvi.yml`：jcvi + LAST）：

```bash
conda env create -f environment-jcvi.yml
# assembly 直接选后端：
reseq2gene assembly ... --dup-backend jcvi \
    --jcvi-python $CONDA_PREFIX/envs/reseq2gene-jcvi/bin/python -o out
# 或单独出表再显式喂给 assembly（覆盖自动分组）：
reseq2gene dupscan --ref ref.fa --gff ref.gff3 -o groups.tsv \
    --backend jcvi --jcvi-python $CONDA_PREFIX/envs/reseq2gene-jcvi/bin/python
reseq2gene assembly ... --dup-groups groups.tsv -o out
```

分工如下：LAST 做 CDS 全对全比对（与 jcvi ortholog 相同的参数，但**不**启用其
P98 锚点过滤——串联拷贝的相似度常低于 98%，该过滤会把证据清零）；jcvi
`catalog tandem` 按 MCScan 式邻近判据分组（注释秩窗口 + hitlen/evalue 门槛）；
本项目负责安全的 ID 映射、tandem/proximal 坐标分类与 min_sim 补全（内部
MinHash 签名），输出与内部后端**相同的 TSV 格式**，下游无需改动。合成测试中
两个后端给出的分组文件逐字节一致。

Ref-A 全量实测（同一数据）：jcvi 后端 dupscan 仅耗时 **24.3 s**，检出 **1,724
个重复基因群（tandem 1,438 / proximal 286），涉及 5,346 个基因（20.1%）**
——其秩窗口 + 比对门的判据明显比内部后端的邻近窗口更宽（368 / 795）。下游
照常使用该 TSV：默认路径 12 项冻结 md5 **全部一致 ✓**；分组运行 **17 min 31 s
/ 43.4 GB**，region 7,060 → 5,495（吸收 266 个），成员覆盖合计 **+529,645
bp**，`full` 4,425 → 5,022、`missing` 69 → 27，回填为 **1,723 个成员借入
759,834 bp 共识**（内部后端对应 359 / 140,216），剂量中位 1.35。值得注意的是：
**内部成员集（795）是 jcvi 成员集（5,346）的严格子集**；jcvi 额外纳入的
4,551 个基因在覆盖指标上没有退化，但它们之间的误合并无法仅凭参考验证。因此
定位是：**internal 是严格的默认后端，jcvi 是高召回后端**；两者输出同一格式，
可以互相替换、对照（pan 下后端在 `panloci --dup-backend` 选）。

三版伪基因组的下游全集评测（ANNEVO + BUSCO 三路对比）见 [bench.md](bench.md)
「dup 分组全集评测」：**有方向性的收益，无假重复副作用**。
