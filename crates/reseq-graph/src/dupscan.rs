//! `dupscan`：参考注释内的串联/邻位重复基因扫描（internal 后端）。
//!
//! 动机：串联/邻位拷贝的基因彼此近同，招募阶段两者的锚点证据几乎相同，
//! 逐位点各自画布投票会制造"同位两版碱基"的不一致（投影 N/假杂合爆炸），
//! 且会被 `purge_alleles` 当成等位冗余错杀。正确做法是把它们归并成一个
//! gang（组）做域级共识，再按参考坐标堆回各成员。本模块只负责产出
//! 分组契约（TSV），流水线消费在 `--dup-groups`（见 target.rs）。
//!
//! 算法（无外部依赖，确定性）：
//! 1. GFF 的 CDS 按 parent 聚成基因，每条 CDS 区间取 canonical DNA k-mer；
//! 2. 每个基因保留 bottom-[`sketch`] 的 64-bit 哈希（MinHash）；
//! 3. 只在"同染色体 + 位置邻近窗口"内两两比较（tandem/proximal 的定义
//!    就是邻近；全基因组远端共线性由可选 jcvi 后端负责，见 docs/references.md）；
//! 4. Jaccard(估算) ≥ `min_jaccard` 连边，并查集连通分量 ≥2 → gang；
//! 5. 成员按坐标排布：相邻间隙 ≤ `tandem_bp` 且覆盖全部成员 → tandem，
//!    否则 proximal。
//!
//! k 默认 17：2–3% 序列分歧下 0.97^17≈0.6，仍能稳定连通；分歧再高会漏
//! （由 `--dup-k` 下调，或未来蛋白层扩展）。

use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

use rayon::prelude::*;

use reseq_common::error::CommonError;

use crate::protein::Cds;
use crate::target::RefRecord;

#[derive(Debug, Clone)]
pub struct DupParams {
    /// DNA canonical k-mer 长度（4..=31）
    pub k: usize,
    /// MinHash sketch 宽度（bottom-k）
    pub sketch: usize,
    /// 建组的最小 Jaccard 估计
    pub min_jaccard: f64,
    /// 窗口：同染色体最多向后看这么多基因
    pub window_genes: usize,
    /// 窗口：坐标距离上限（bp）
    pub window_bp: i64,
    /// tandem 分类：成员相邻间隙上限（bp）
    pub tandem_bp: i64,
}

impl Default for DupParams {
    fn default() -> Self {
        Self {
            k: 17,
            sketch: 32,
            min_jaccard: 0.35,
            window_genes: 10,
            window_bp: 500_000,
            tandem_bp: 50_000,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DupClass {
    Tandem,
    Proximal,
}

#[derive(Debug, Clone)]
pub struct DupGroup {
    pub id: usize,
    pub seqid: String,
    /// gang 域（参考坐标，含所有成员）
    pub lo: i64,
    pub hi: i64,
    pub class: DupClass,
    /// 成员基因名（按坐标序）
    pub members: Vec<String>,
    /// 成员间边上的最小 Jaccard（组内最弱证据）
    pub min_sim: f64,
}

#[derive(Debug, Default, Clone)]
pub struct DupStats {
    pub genes: usize,
    pub genes_skipped_short: usize,
    pub edges: usize,
    pub groups: usize,
    pub tandem_groups: usize,
    pub proximal_groups: usize,
    pub grouped_genes: usize,
    /// jcvi 后端：`catalog tandem` 返回的家族数（内部又按 seqid 分段）
    pub jcvi_families: usize,
    /// jcvi 后端：fam.txt 中回映射失败的成员名个数（整行丢弃）
    pub jcvi_unknown_ids: usize,
}

/// 单基因签名：bottom-k 哈希（升序、定容）+ CDS 总长。
struct Sig {
    vals: Vec<u64>,
    len: i64,
}

#[inline]
pub(crate) fn mix64(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// MinHash 插入：保持升序、截断到 cap；返回是否进入集合。
#[inline]
pub(crate) fn bottom_push(vals: &mut Vec<u64>, cap: usize, h: u64) {
    if vals.len() == cap {
        let last = *vals.last().unwrap();
        if h >= last {
            return;
        }
        vals.pop();
    }
    if let Err(p) = vals.binary_search(&h) {
        vals.insert(p, h); // Ok(_) = 重复哈希（同 k-mer 两次出现），忽略
    }
}

/// bottom-k Jaccard 估计。
pub(crate) fn jac(a: &[u64], b: &[u64]) -> f64 {
    let mut i = 0usize;
    let mut j = 0usize;
    let mut inter = 0usize;
    let mut un = 0usize;
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Less => {
                i += 1;
                un += 1;
            }
            std::cmp::Ordering::Greater => {
                j += 1;
                un += 1;
            }
            std::cmp::Ordering::Equal => {
                i += 1;
                j += 1;
                inter += 1;
                un += 1;
            }
        }
    }
    un += (a.len() - i) + (b.len() - j);
    if un == 0 {
        0.0
    } else {
        inter as f64 / un as f64
    }
}

/// 基因表行：(parent 名, ref_idx, CDS 区间集)
pub(crate) type GeneRow = (String, usize, Vec<(i64, i64)>);

/// 基因表：CDS 按 (seqid, parent) 聚合成 GeneRow。
/// 首现序输出（确定性）；越界/倒序 CDS 剔除。internal 与 jcvi 后端共用。
pub(crate) fn build_gene_table(refs: &[RefRecord], cds: &[Cds]) -> Vec<GeneRow> {
    let seq_idx: HashMap<&str, usize> =
        refs.iter().enumerate().map(|(i, r)| (r.accession.as_str(), i)).collect();
    let mut genes: Vec<GeneRow> = Vec::new();
    let mut gidx: HashMap<(&str, &str), usize> = HashMap::new();
    for c in cds {
        let Some(&ri) = seq_idx.get(c.seqid.as_str()) else { continue };
        if c.start < 0 || c.end as usize > refs[ri].seq.len() || c.end <= c.start {
            continue;
        }
        let key = (c.seqid.as_str(), c.parent.as_str());
        let gi = *gidx.entry(key).or_insert_with(|| {
            genes.push((c.parent.clone(), ri, Vec::new()));
            genes.len() - 1
        });
        genes[gi].2.push((c.start, c.end));
    }
    genes
}

/// 核心扫描：refs + CDS（任意分组序）→ gang 列表（按 seqid/lo 排序）+ 统计。
pub fn scan(refs: &[RefRecord], cds: &[Cds], p: &DupParams) -> (Vec<DupGroup>, DupStats) {
    let mut st = DupStats::default();
    // 基因 = parent 聚合的 CDS 区间集
    let genes: Vec<GeneRow> = build_gene_table(refs, cds);
    st.genes = genes.len();

    // 并行算签名
    let sigs: Vec<Option<Sig>> = genes
        .par_iter()
        .map(|(_, ri, ivals)| {
            let total: i64 = ivals.iter().map(|(s, e)| e - s).sum();
            if total < p.k as i64 {
                return None;
            }
            let mut vals: Vec<u64> = Vec::with_capacity(p.sketch + 1);
            for &(s, e) in ivals {
                let seq = &refs[*ri].seq[s as usize..e as usize];
                reseq_kmer::kmer::for_each_kmer(seq, p.k, |code| {
                    bottom_push(&mut vals, p.sketch, mix64(code));
                });
            }
            if vals.is_empty() {
                return None;
            }
            Some(Sig { vals, len: total })
        })
        .collect();
    st.genes_skipped_short = sigs.iter().filter(|s| s.is_none()).count();

    // 窗口候选：按 (ri, start) 排序后向后看
    let mut order: Vec<usize> = (0..genes.len()).collect();
    order.sort_unstable_by(|&x, &y| {
        (genes[x].1, genes[x].2.iter().map(|v| v.0).min().unwrap_or(0))
            .cmp(&(genes[y].1, genes[y].2.iter().map(|v| v.0).min().unwrap_or(0)))
    });

    // 并查集直接建在"排序位"上（窗口遍历就是排序位下标，无二次查找）
    let mut uf: Vec<usize> = (0..order.len()).collect();
    fn find(uf: &mut [usize], mut i: usize) -> usize {
        while uf[i] != i {
            uf[i] = uf[uf[i]];
            i = uf[i];
        }
        i
    }
    // 每个排序位记录参与边的最小 Jaccard（组证据强度）
    let mut min_sim = vec![1.0f64; order.len()];

    for pi in 0..order.len() {
        let gi = order[pi];
        let Some(sa) = &sigs[gi] else { continue };
        let a_start = genes[gi].2.iter().map(|v| v.0).min().unwrap();
        for pj in pi + 1..order.len() {
            let gj = order[pj];
            if genes[gj].1 != genes[gi].1 {
                break; // 换染色体
            }
            if pj - pi > p.window_genes {
                break;
            }
            let b_start = genes[gj].2.iter().map(|v| v.0).min().unwrap();
            if b_start - a_start > p.window_bp {
                break;
            }
            let Some(sb) = &sigs[gj] else { continue };
            // 太短的基因签名噪声大，跳过
            if sa.len.min(sb.len) < (p.k * 4) as i64 {
                continue;
            }
            let jd = jac(&sa.vals, &sb.vals);
            if jd >= p.min_jaccard {
                let (ra, rb) = (find(&mut uf, pi), find(&mut uf, pj));
                if ra != rb {
                    uf[ra.max(rb)] = ra.min(rb);
                }
                min_sim[pi] = min_sim[pi].min(jd);
                min_sim[pj] = min_sim[pj].min(jd);
            }
        }
    }

    // ---- 以排序位重建分量 ----
    let mut comp: HashMap<usize, Vec<usize>> = HashMap::new();
    for pos in 0..order.len() {
        let r = find(&mut uf, pos);
        comp.entry(r).or_default().push(pos);
    }
    let mut groups: Vec<DupGroup> = Vec::new();
    for (_root, mut positions) in comp {
        positions.sort_unstable();
        if positions.len() < 2 {
            continue;
        }
        let members: Vec<String> = positions.iter().map(|&pos| genes[order[pos]].0.clone()).collect();
        let ri = genes[order[positions[0]]].1;
        let lo = positions
            .iter()
            .map(|&pos| genes[order[pos]].2.iter().map(|v| v.0).min().unwrap())
            .min()
            .unwrap();
        let hi = positions
            .iter()
            .map(|&pos| genes[order[pos]].2.iter().map(|v| v.1).max().unwrap())
            .max()
            .unwrap();
        let mut msim = 1.0f64;
        for &pos in &positions {
            msim = msim.min(min_sim[pos]);
        }
        // tandem：相邻间隙全部 ≤ tandem_bp
        let mut starts: Vec<i64> = positions
            .iter()
            .map(|&pos| genes[order[pos]].2.iter().map(|v| v.0).min().unwrap())
            .collect();
        starts.sort_unstable();
        let gap_max = starts.windows(2).map(|w| w[1] - w[0]).max().unwrap_or(0);
        let class = if gap_max <= p.tandem_bp { DupClass::Tandem } else { DupClass::Proximal };
        groups.push(DupGroup {
            id: 0,
            seqid: refs[ri].accession.clone(),
            lo,
            hi,
            class,
            members,
            min_sim: msim,
        });
    }
    // HashMap 遍历序不定：全键排序（含成员名）保证输出与线程/随机种子无关
    groups.sort_by(|a, b| {
        (&a.seqid, a.lo, a.hi, a.members.first().map(String::as_str))
            .cmp(&(&b.seqid, b.lo, b.hi, b.members.first().map(String::as_str)))
    });
    for (i, g) in groups.iter_mut().enumerate() {
        g.id = i;
    }
    st.edges = groups.iter().map(|g| g.members.len() - 1).sum();
    st.groups = groups.len();
    st.tandem_groups = groups.iter().filter(|g| g.class == DupClass::Tandem).count();
    st.proximal_groups = groups.len() - st.tandem_groups;
    st.grouped_genes = groups.iter().map(|g| g.members.len()).sum();
    (groups, st)
}

/// 写组契约文件（`--dup-groups` 消费）：
/// ```text
/// #dup-groups v1
/// group_id<TAB>seqid<TAB>lo<TAB>hi<TAB>class<TAB>min_sim<TAB>members(comma)
/// ```
/// members 为 `resolve_members_to_genes` 解析后的 gene 显示名（扁平注释时为
/// CDS parent 原名）——即 assembly `target::parse_gff` 使用的同一套名字。
pub fn write_groups(path: &Path, groups: &[DupGroup]) -> Result<(), CommonError> {
    let mut w = std::io::BufWriter::new(file_create_with_parent(path)?);
    writeln!(w, "#dup-groups v1")?;
    writeln!(
        w,
        "#\tgroup_id\tseqid\tlo\thi\tclass\tmin_sim\tmembers"
    )?;
    for g in groups {
        writeln!(
            w,
            "g{}\t{}\t{}\t{}\t{}\t{:.4}\t{}",
            g.id,
            g.seqid,
            g.lo,
            g.hi,
            match g.class {
                DupClass::Tandem => "tandem",
                DupClass::Proximal => "proximal",
            },
            g.min_sim,
            g.members.join(",")
        )?;
    }
    w.flush()?;
    Ok(())
}

fn file_create_with_parent(path: &Path) -> std::io::Result<std::fs::File> {
    if let Some(d) = path.parent() {
        if !d.as_os_str().is_empty() {
            std::fs::create_dir_all(d)?;
        }
    }
    std::fs::File::create(path)
}

/// 解析 `--dup-groups` / dupscan 产物。返回 (groups, 契约版本错误信息)。
pub fn read_groups(path: &Path) -> Result<Vec<DupGroup>, CommonError> {
    let text = std::fs::read_to_string(path)?;
    let mut out = Vec::new();
    let mut version_checked = false;
    for line in text.lines() {
        if line.is_empty() {
            continue;
        }
        if line.starts_with('#') {
            if !version_checked {
                if line.trim_end() != "#dup-groups v1" {
                    return Err(CommonError::Param(format!(
                        "dup-groups 契约版本不符（需要 '#dup-groups v1'）: {line}"
                    )));
                }
                version_checked = true;
            }
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != 7 {
            return Err(CommonError::Param(format!("dup-groups 行字段数错误: {line}")));
        }
        out.push(DupGroup {
            id: f[0]
                .trim_start_matches('g')
                .parse()
                .map_err(|_| CommonError::Param(format!("group id: {}", f[0])))?,
            seqid: f[1].to_string(),
            lo: f[2].parse().map_err(|_| CommonError::Param("lo 需要整数".into()))?,
            hi: f[3].parse().map_err(|_| CommonError::Param("hi 需要整数".into()))?,
            class: match f[4] {
                "tandem" => DupClass::Tandem,
                "proximal" => DupClass::Proximal,
                other => return Err(CommonError::Param(format!("class: {other}"))),
            },
            min_sim: {
                let v: f64 = f[5]
                    .parse()
                    .map_err(|_| CommonError::Param(format!("min_sim 需要数值: {}", f[5])))?;
                if !v.is_finite() || !(0.0..=1.0).contains(&v) {
                    return Err(CommonError::Param(format!("min_sim 越界: {v}")));
                }
                v
            },
            members: f[6].split(',').map(|s| s.to_string()).collect(),
        });
    }
    if !version_checked {
        return Err(CommonError::Param("dup-groups 缺少 '#dup-groups v1' 头".into()));
    }
    Ok(out)
}

/// 把组内 transcript 名解析回 gene 名（写产物前调用）：
/// 沿 GFF 层级 CDS parent(mRNA) → mRNA Parent(gene) → gene 显示名
/// （`Name`/`gene_name`/`gene`/`ID`，与 `target::parse_gff` 同优先级）。
/// 解析不到（扁平注释）时保留原名；同 gene 的多 transcript 去重；
/// 去重后 <2 成员的组丢弃。输出按坐标序重排并重新编号。
pub fn resolve_members_to_genes(
    gff_path: &Path,
    groups: &[DupGroup],
    dropped: &mut usize,
) -> Result<Vec<DupGroup>, CommonError> {
    use crate::target::parse_attrs;
    use std::io::Read;
    let mut text = String::new();
    reseq_common::io_util::open_maybe_gz(gff_path)?.read_to_string(&mut text)?;
    // transcript id -> gene id；gene id -> 显示名
    let mut tx2gene: HashMap<String, String> = HashMap::new();
    let mut gene_disp: HashMap<String, String> = HashMap::new();
    for line in text.lines() {
        if line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let attrs = parse_attrs(f[8]);
        let id = match attrs.get("ID") {
            Some(v) => v.as_str(),
            None => continue,
        };
        match f[2] {
            "gene" => {
                let disp = ["Name", "gene_name", "gene", "ID"]
                    .iter()
                    .find_map(|k| attrs.get(*k).map(|s| s.replace(char::is_whitespace, "_")))
                    .unwrap_or_else(|| id.to_string());
                gene_disp.insert(id.to_string(), disp);
            }
            "mRNA" | "transcript" => {
                if let Some(p) = attrs.get("Parent") {
                    tx2gene.insert(id.to_string(), p.clone());
                }
            }
            _ => {}
        }
    }
    let sanitize = |s: &str| -> String {
        // transcript→gene 链；断链保留原名（扁平注释时 parse_gff 也取该名）
        match tx2gene.get(s).and_then(|g| gene_disp.get(g)).cloned() {
            Some(g) => g,
            None => s.replace(char::is_whitespace, "_"),
        }
    };
    let mut out: Vec<DupGroup> = Vec::new();
    for g in groups {
        let mut seen: std::collections::HashSet<String> = std::collections::HashSet::new();
        let mut members: Vec<String> = Vec::new();
        for m in &g.members {
            let r = sanitize(m);
            if seen.insert(r.clone()) {
                members.push(r);
            }
        }
        if members.len() < 2 {
            *dropped += 1;
            continue;
        }
        let mut g2 = g.clone();
        g2.members = members;
        out.push(g2);
    }
    out.sort_by(|a, b| {
        (&a.seqid, a.lo, a.hi, a.members.first().map(String::as_str))
            .cmp(&(&b.seqid, b.lo, b.hi, b.members.first().map(String::as_str)))
    });
    for (i, g) in out.iter_mut().enumerate() {
        g.id = i;
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::protein::Cds;

    fn lcg(seed: u64) -> impl FnMut() -> u64 {
        let mut x = seed;
        move || {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            x >> 33
        }
    }
    fn rand_seq(n: usize, seed: u64) -> Vec<u8> {
        let mut r = lcg(seed);
        (0..n).map(|_| b"ACGT"[r() as usize % 4]).collect()
    }
    fn rc(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => b'N',
            })
            .collect()
    }
    fn mutate(s: &mut [u8], rate: f64, seed: u64) {
        let mut r = lcg(seed);
        for b in s.iter_mut() {
            if (r() as f64 / (1u64 << 31) as f64) < rate {
                *b = b"ACGT"[r() as usize % 4];
            }
        }
    }
    fn cds(seqid: &str, s: i64, e: i64, minus: bool, parent: &str) -> Cds {
        Cds {
            seqid: seqid.into(),
            start: s,
            end: e,
            minus,
            phase: 0,
            parent: parent.into(),
        }
    }
    fn refrec(acc: &str, seq: Vec<u8>) -> RefRecord {
        RefRecord { accession: acc.into(), seq }
    }

    /// 参考：单序列，3 个串联拷贝（2% 分歧）+ 1 个单例。
    fn tandem_setup() -> (Vec<RefRecord>, Vec<Cds>) {
        let a = rand_seq(2000, 101);
        let mut b = a.clone();
        mutate(&mut b, 0.02, 102);
        let mut c = a.clone();
        mutate(&mut c, 0.02, 103);
        let uniq = rand_seq(1500, 200);
        let mut seq = Vec::new();
        seq.extend(std::iter::repeat_n(b'N', 500));
        seq.extend(a.iter()); // geneA 500..2500
        seq.extend(&rand_seq(1000, 300));
        seq.extend(b.iter()); // geneB 3500..5500
        seq.extend(&rand_seq(1000, 301));
        seq.extend(c.iter()); // geneC 6500..8500
        seq.extend(&rand_seq(2500, 302));
        seq.extend(uniq.iter()); // geneD 10500..12000（序列总长 12000）
        let mut refs = Vec::new();
        refs.push(refrec("chr1", seq));
        let cds = vec![
            cds("chr1", 500, 2500, false, "geneA"),
            cds("chr1", 3500, 5500, false, "geneB"),
            cds("chr1", 6500, 8500, false, "geneC"),
            cds("chr1", 10500, 12000, false, "geneD"),
        ];
        (refs, cds)
    }

    #[test]
    fn read_groups_rejects_missing_header_and_bad_min_sim() {
        let dir = std::env::temp_dir().join(format!("dupg_neg_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let nohead = dir.join("nohead.tsv");
        std::fs::write(&nohead, "g1\tchr1\t0\t100\ttandem\t0.5\tg1,g2\n").unwrap();
        assert!(read_groups(&nohead).is_err());
        let badsim = dir.join("badsim.tsv");
        std::fs::write(&badsim, "#dup-groups v1\ng1\tchr1\t0\t100\ttandem\tNaN\tg1,g2\n").unwrap();
        assert!(read_groups(&badsim).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn finds_tandem_triplet_only() {
        let (refs, cds) = tandem_setup();
        let (groups, st) = scan(&refs, &cds, &DupParams::default());
        assert_eq!(groups.len(), 1, "应只有一个 gang: {groups:?}");
        let g = &groups[0];
        assert_eq!(g.members, vec!["geneA", "geneB", "geneC"]);
        assert_eq!(g.class, DupClass::Tandem);
        assert_eq!(st.genes, 4);
        // 2% 独立分歧 × k=17：理论 Jaccard ≈ s/(2−s) ≈ 0.43（s=0.97^17≈0.6），
        // bottom-32 采样噪声 ±0.1；断言"显著高于建组阈值"即可。
        assert!(g.min_sim > 0.35, "2% 分歧下 Jaccard 估计应高于阈值: {}", g.min_sim);
    }

    #[test]
    fn inverted_duplicate_is_found() {
        let a = rand_seq(2000, 101);
        let b = rc(&a);
        let mut seq = Vec::new();
        seq.extend(a.iter());
        seq.extend(&rand_seq(800, 5));
        seq.extend(b.iter());
        let refs = vec![refrec("c", seq)];
        let cds = vec![
            cds("c", 0, 2000, false, "fwd"),
            cds("c", 2800, 4800, true, "rev"),
        ];
        let (groups, _) = scan(&refs, &cds, &DupParams::default());
        assert_eq!(groups.len(), 1, "反向重复应被 canonical k-mer 捕捉");
        assert_eq!(groups[0].members, vec!["fwd", "rev"]);
    }

    #[test]
    fn distant_identical_pair_is_proximal_or_undetected() {
        // 600 kb 间距 > 默认 window_bp：不该成组（窗口即 tandem/proximal 定义）
        let a = rand_seq(2000, 101);
        let mut seq = a.clone();
        seq.extend(&rand_seq(600_000, 7));
        seq.extend(a.iter());
        let refs = vec![refrec("c", seq)];
        let cds = vec![
            cds("c", 0, 2000, false, "g1"),
            cds("c", 602_000, 604_000, false, "g2"),
        ];
        let (groups, _) = scan(&refs, &cds, &DupParams::default());
        assert!(groups.is_empty(), "超出邻近窗口的全等拷贝由 jcvi 后端负责");
    }

    #[test]
    fn two_copies_high_divergence_not_grouped() {
        let a = rand_seq(2000, 101);
        let mut b = a.clone();
        mutate(&mut b, 0.15, 102); // 15% 分歧 → k=17 Jaccard≈0
        let mut seq = a.clone();
        seq.extend(&rand_seq(500, 9));
        seq.extend(&b);
        let refs = vec![refrec("c", seq)];
        let cds = vec![
            cds("c", 0, 2000, false, "g1"),
            cds("c", 2500, 4500, false, "g2"),
        ];
        let (groups, _) = scan(&refs, &cds, &DupParams::default());
        assert!(groups.is_empty(), "高分歧旁系不误并");
    }

    #[test]
    fn members_resolve_transcript_to_gene() {
        let gff = "\
c\tt\tgene\t101\t200\t.\t+\t.\tID=G1;Name=gene_one
c\tt\tmRNA\t101\t200\t.\t+\t.\tID=t1;Parent=G1
c\tt\tmRNA\t110\t200\t.\t+\t.\tID=t1b;Parent=G1
c\tt\tgene\t301\t400\t.\t+\t.\tID=G2
c\tt\tmRNA\t301\t400\t.\t+\t.\tID=t2;Parent=G2
";
        let path = std::env::temp_dir().join(format!("dupgff_{}.gff3", std::process::id()));
        std::fs::write(&path, gff).unwrap();
        let mk = |id: usize, members: &[&str]| DupGroup {
            id,
            seqid: "c".into(),
            lo: 0,
            hi: 1,
            class: DupClass::Tandem,
            members: members.iter().map(|s| s.to_string()).collect(),
            min_sim: 0.9,
        };
        let input = vec![
            mk(0, &["t1", "t2"]),      // → gene_one, G2
            mk(1, &["t1", "t1b"]),     // 同一 gene 的多转录本 → 去重后 <2 丢弃
            mk(2, &["flatA", "flatB"]), // 扁平注释：链断，保留原名
        ];
        let mut dropped = 0;
        let out = resolve_members_to_genes(&path, &input, &mut dropped).unwrap();
        let _ = std::fs::remove_file(&path);
        assert_eq!(dropped, 1);
        assert_eq!(out.len(), 2);
        assert_eq!(out[0].members, vec!["flatA", "flatB"]); // (seqid,lo,hi) 相同 → 按成员名排序
        assert_eq!(out[1].members, vec!["gene_one", "G2"]);
        assert_eq!(out[0].id, 0);
        assert_eq!(out[1].id, 1);
    }

    #[test]
    fn tsv_roundtrip() {
        let (refs, cds) = tandem_setup();
        let (groups, _) = scan(&refs, &cds, &DupParams::default());
        let path = std::env::temp_dir().join(format!("dupg_{}.tsv", std::process::id()));
        write_groups(&path, &groups).unwrap();
        let back = read_groups(&path).unwrap();
        assert_eq!(back.len(), groups.len());
        assert_eq!(back[0].members, groups[0].members);
        assert_eq!(back[0].class, groups[0].class);
        let _ = std::fs::remove_file(&path);
    }
}
