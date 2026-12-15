# 第二步：predict（可选）

> ← 返回 [README](../README.md) · 英文版：[en/predict.md](en/predict.md)

第二步不是必需步骤。`assembly` 产出的 `target_pseudo.fa` 是标准 FASTA，可以
直接交给其他基因预测工具；`reseq2gene predict` 主要面向没有 GPU、希望在本地
完成预测的用户。

选择建议（按推荐顺序）：

| 条件 | 建议 |
|---|---|
| 有 GPU | 首选 **ANNEVO / Helixer / Tiberius** 直接预测 `target_pseudo.fa`，速度快、精度高 |
| 担心漏基因（属内高分歧、多外显子） | assembly 阶段**默认已开启**拼接收纳（内置 miniprot，见 [spliced.md](spliced.md)） |
| 不要求精确基因结构，只求速度 | 用 **miniprot / exonerate** 把参考蛋白比对投影到伪基因组 |
| 没有 GPU，但对基因结构精度要求较高 | 使用本节的 Augustus 训练 + 预测流程（即 `reseq2gene predict`） |
| 只需要编码区序列，不需要基因结构 | 跳过 `predict`，直接使用 assembly 产物 |

本节的 Augustus 流程面向**没有 GPU、又需要样本特异基因结构**的场景：它用
样本自身的保守基因训练样本特异的剪接模型，全程可在 CPU 上运行，且模型由数据
自训练、不依赖预训练权重；代价是逐条记录预测，速度明显慢于 GPU 方法。
miniprot / exonerate 最轻量，几分钟到几十分钟即可完成，但只给出投影式的基因
边界，剪接结构精度低于深度学习方法与自训练模型。本管线的拼接收纳通道（默认
开启）与这些投影工具使用同族引擎（miniprot 子进程），区别在于块级坐标直接
进入列投票、内含子列如实留 N、真删除如实为 missing——收纳率实测见
[bench.md](bench.md)「属内收纳 A/B」节。

## 环境

```bash
conda activate reseq2gene

# 如果只需要预测运行时（不含 Rust），可使用精简环境：
# conda env create -f environment.predict.yml
# conda activate reseq-predict
```

`predict` 需要当前环境中有 `augustus`、`autoAugTrain.pl`、`gffread`，以及
`$CONDA_PREFIX/config`（或显式设置的 `AUGUSTUS_CONFIG_PATH`）。

## 运行

```bash
# assembly 输出使用前缀 out.*
reseq2gene predict out \
    --ref-gff near_species.gff3 \
    --threads 32

# assembly 输出使用目录 out/（其中含 out/reseq.target_pseudo.fa）
reseq2gene predict out/ \
    --ref-gff near_species.gff3 \
    --threads 32

# 复用已有模型，只重新预测
reseq2gene predict out --ref-gff near_species.gff3 --skip-train

# 只准备训练集并训练，不预测
reseq2gene predict out --ref-gff near_species.gff3 --skip-predict
```

默认预测目录：前缀 → `out_predict/`，目录 → `out/predict/`。可用 `--outdir`
覆盖，或用 `--pseudo` / `--manifest` 显式指定输入。

训练集策略（默认值均可调整）：

- 只取参考中 `status=full`、覆盖充分、与参考一致性高的基因座；
- 至少 2 个独立定位（placement），来源包含 DNA 或蛋白锚点；
- 按基因组顺序均匀抽取最多 `--max-genes` 个，去掉重叠 locus；
- 把参考 CDS 平移到伪坐标后用 `gffread` 翻译，只保留起始为 M、无内部终止/N/
  移码、长度 ≥50 aa 的基因。

模型训练使用 `autoAugTrain.pl --optrounds=0`；预测按伪基因组的每条记录拆成
独立任务并行运行 `augustus`，最后合并结果、统一 gene/transcript ID 并补上
`##sequence-region`。

主要产物：

```text
out_predict/
├── training.gff              # 保守 locus 的 CDS-only 训练 GFF（伪坐标）
├── training_genes.tsv        # 被选中的参考基因/坐标/CDS 数/一致性
├── training_proteins.fa      # gffread 翻译出的训练蛋白
├── augustus_config/          # 独立的 Augustus config + 训练出的 species
├── predictions.gff3          # 最终样本基因结构（gene/transcript/exon/CDS）
├── predictions.gtf           # gffread 转出的 GTF
├── predict_summary.json      # 训练/预测计数
├── parts/                    # 按伪记录拆分的 FASTA
└── logs/                     # autoAugTrain / augustus / gffread 日志
```

`predictions.gff3` 的 `seqid` 与 `target_pseudo.fa` 一致，坐标已包含
`--pseudo-pad`。

## 评估

```bash
# 与参考注释比较（gffcompare；--coding-only 只比较 CDS exon）
python3 scripts/eval_prediction.py \
    --pseudo out.target_pseudo.fa --ref-gff near_species.gff3 \
    --query out_predict/predictions.gff3 \
    --out-prefix out_predict/eval --coding-only \
    --gffcompare "$(command -v gffcompare)"

# BUSCO（蛋白模式）
conda activate busco
gffread -g out.target_pseudo.fa -y out_predict/proteins.faa out_predict/predictions.gff3
busco -i out_predict/proteins.faa -m proteins \
    -l /path/to/embryophyta_odb10 -c 32 --offline --force \
    --out_path out_predict --out busco
```

`eval_prediction.py` 把参考 GFF 平移到伪坐标，只保留跨度 N 比例 <5% 的基因
作为真值，输出 gffcompare 的 base/exon/intron/locus 指标和基因级 CDS 覆盖率。
