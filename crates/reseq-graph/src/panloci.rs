//! `reseq2gene panloci`：跨物种同源图 = union-find（orth 边 ∪ 种内 dup gang 边）。
//!
//! 输入：`--species` 列表 + [`crate::panorth`] 的 `#pan-orth v1` 契约。
//! 每个物种内部先跑 [`crate::dupscan`]（internal 或 jcvi 后端）拿种内 gang，
//! 然后与正系边一起做并查集：节点 = (species, gene)，连通分量 = pan-locus
//! （泛基因座）。这补上了 RBH 的结构性缺口——串联旁系在 winner-take-all 下
//! 跨物种只剩单边，拷贝之间的边由 gang 提供，两边拼出完整基因座。
//!
//! 编号确定性：locus 按成员规范键 `(sp_name, seqid, lo, gene)` 的最小值全序
//! 分配 `L{n}`——与 `--species` 输入顺序无关（置换不变）。
//!
//! 产物契约 `#pan-loci v1`（列间真实 TAB；供 assembly --pan-loci 消费）：
//! ```text
//! #pan-loci v1
//! #  locus_id  species  gene    seqid  lo      hi      src
//! L1   spA      gA0      chr1    5000   8000    orth
//! ```
//! src = orth（有正系边）| dup（仅种内 gang）| single（孤儿基因）。
//! 另有 `*.stat.tsv`（`#pan-loci-stat v1`）：locus × 物种存在性/成员，PAV 视图。

use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

use reseq_common::error::CommonError;

use crate::dupjcvi::{scan_jcvi, JcviParams};
use crate::dupscan::{resolve_members_to_genes, scan, DupGroup, DupParams};
use crate::panorth::{gene_proteins, OrthEdge, SpeciesInput};
use crate::protein::parse_cds;
use crate::target::{dup_share_of, read_reference, TargetResult};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LocusSrc {
    /// 至少参与一条跨物种正系边
    Orth,
    /// 仅通过种内 dup gang 入座
    Dup,
    /// 既无正系也无 gang：单基因独座
    Single,
}

impl LocusSrc {
    pub fn as_str(self) -> &'static str {
        match self {
            LocusSrc::Orth => "orth",
            LocusSrc::Dup => "dup",
            LocusSrc::Single => "single",
        }
    }
    fn parse(s: &str) -> Result<Self, CommonError> {
        match s {
            "orth" => Ok(LocusSrc::Orth),
            "dup" => Ok(LocusSrc::Dup),
            "single" => Ok(LocusSrc::Single),
            other => Err(CommonError::Param(format!("pan-loci src: {other}"))),
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct LocusMember {
    pub species: String,
    pub gene: String,
    pub seqid: String,
    pub lo: i64,
    pub hi: i64,
    pub src: LocusSrc,
}

#[derive(Debug, Clone, PartialEq)]
pub struct PanLocus {
    pub id: usize,
    pub members: Vec<LocusMember>,
}

impl PanLocus {
    /// 成员规范序：(物种名, seqid, lo, gene)。
    fn member_key(m: &LocusMember) -> (&str, &str, i64, &str) {
        (&m.species, &m.seqid, m.lo, &m.gene)
    }
    fn canon_sort(&mut self) {
        self.members.sort_by(|a, b| Self::member_key(a).cmp(&Self::member_key(b)));
    }
    fn min_key(&self) -> (&str, &str, i64, &str) {
        Self::member_key(self.members.iter().min_by(|a, b| Self::member_key(a).cmp(&Self::member_key(b))).unwrap())
    }
}

#[derive(Debug, Default, Clone)]
pub struct PanlociStats {
    /// 每物种基因数
    pub genes: Vec<usize>,
    /// 每物种 gang 数（resolve 之后）
    pub gangs: Vec<usize>,
    /// 两端都回映射成功的正系边数
    pub orth_used: usize,
    /// 因基因名对不上被丢弃的正系边数
    pub orth_unmapped: usize,
    /// 因基因名对不上被丢弃的 gang 成员次数
    pub dup_unmapped: usize,
    pub loci: usize,
    /// 出现在 ≥2 物种的 locus 数
    pub multi_species: usize,
    /// 成员 ≥2 的 locus 数
    pub multi_member: usize,
}

#[derive(Debug, Clone)]
pub struct PanlociParams {
    pub dup: DupParams,
    /// "internal" | "jcvi"
    pub backend: String,
    /// backend=jcvi 时生效
    pub jcvi: JcviParams,
}

impl Default for PanlociParams {
    fn default() -> Self {
        Self {
            dup: DupParams::default(),
            backend: "internal".into(),
            jcvi: JcviParams::default(),
        }
    }
}

/// 并查集（路径压缩；11 万节点规模线性足够）
struct Uf {
    parent: Vec<usize>,
}

impl Uf {
    fn new(n: usize) -> Self {
        Self { parent: (0..n).collect() }
    }
    fn find(&mut self, x: usize) -> usize {
        let mut root = x;
        while self.parent[root] != root {
            root = self.parent[root];
        }
        let mut cur = x;
        while self.parent[cur] != root {
            let nxt = self.parent[cur];
            self.parent[cur] = root;
            cur = nxt;
        }
        root
    }
    fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra != rb {
            // 大者下标挂小者：结果与 union 顺序无关（配合规范编号）
            let (lo, hi) = if ra < rb { (ra, rb) } else { (rb, ra) };
            self.parent[hi] = lo;
        }
    }
}

/// 纯装配：基因表（per 物种，顺序 = names）+ gang（per 物种）+ 正系边
/// （a/b = names 下标）→ pan-locus 列表（已编号、成员已规范序）。无 IO。
pub fn assemble_loci(
    names: &[String],
    genes: &[Vec<crate::panorth::GeneProt>],
    gangs: &[Vec<DupGroup>],
    orth: &[OrthEdge],
    st: &mut PanlociStats,
) -> Vec<PanLocus> {
    let n_total: usize = genes.iter().map(|v| v.len()).sum();
    let mut offsets = vec![0usize; names.len() + 1];
    for (i, v) in genes.iter().enumerate() {
        offsets[i + 1] = offsets[i] + v.len();
    }
    let mut gid_of: Vec<HashMap<&str, usize>> = Vec::with_capacity(names.len());
    for (si, v) in genes.iter().enumerate() {
        let mut m = HashMap::with_capacity(v.len());
        for (li, g) in v.iter().enumerate() {
            m.insert(g.name.as_str(), offsets[si] + li);
        }
        gid_of.push(m);
    }
    let mut uf = Uf::new(n_total);
    let mut has_orth = vec![false; n_total];
    let mut has_dup = vec![false; n_total];

    // gang 与物种的对应靠数组下标（DupGroup 契约本身单参考）
    for (si, groups) in gangs.iter().enumerate() {
        for group in groups {
            let mut resolved: Vec<usize> = Vec::with_capacity(group.members.len());
            for mname in &group.members {
                match gid_of[si].get(mname.as_str()) {
                    Some(&gid) => resolved.push(gid),
                    None => st.dup_unmapped += 1,
                }
            }
            if resolved.len() < 2 {
                continue;
            }
            for &g in &resolved {
                has_dup[g] = true;
            }
            for w in resolved.windows(2) {
                uf.union(w[0], w[1]);
            }
        }
    }
    for e in orth {
        let qa = gid_of[e.a].get(e.gene_a.as_str()).copied();
        let sb = gid_of[e.b].get(e.gene_b.as_str()).copied();
        match (qa, sb) {
            (Some(q), Some(s)) => {
                uf.union(q, s);
                has_orth[q] = true;
                has_orth[s] = true;
                st.orth_used += 1;
            }
            _ => st.orth_unmapped += 1,
        }
    }

    // 分量收集
    let mut comps: HashMap<usize, Vec<usize>> = HashMap::new();
    for gid in 0..n_total {
        comps.entry(uf.find(gid)).or_default().push(gid);
    }
    let mut loci: Vec<PanLocus> = Vec::with_capacity(comps.len());
    for members in comps.into_values() {
        let mut ms: Vec<LocusMember> = Vec::with_capacity(members.len());
        for &gid in &members {
            // species 段查找：offsets 单调，线性 ≤32 步
            let mut si = 0usize;
            while si + 1 < names.len() && gid >= offsets[si + 1] {
                si += 1;
            }
            let g = &genes[si][gid - offsets[si]];
            ms.push(LocusMember {
                species: names[si].clone(),
                gene: g.name.clone(),
                seqid: g.seqid.clone(),
                lo: g.lo,
                hi: g.hi,
                src: if has_orth[gid] {
                    LocusSrc::Orth
                } else if has_dup[gid] {
                    LocusSrc::Dup
                } else {
                    LocusSrc::Single
                },
            });
        }
        let mut locus = PanLocus { id: 0, members: ms };
        locus.canon_sort();
        loci.push(locus);
    }
    // 编号：按成员规范键最小值全序（与输入顺序无关）
    loci.sort_by(|a, b| a.min_key().cmp(&b.min_key()));
    for (i, l) in loci.iter_mut().enumerate() {
        l.id = i + 1;
        st.loci += 1;
        let sps: std::collections::HashSet<&str> =
            l.members.iter().map(|m| m.species.as_str()).collect();
        if sps.len() > 1 {
            st.multi_species += 1;
        }
        if l.members.len() > 1 {
            st.multi_member += 1;
        }
    }
    loci
}

/// 主入口：读 orth 契约 → 逐物种（基因组+注释）抽 gang 与基因表 → 装配。
pub fn run_panloci(
    species: &[SpeciesInput],
    orth_path: &Path,
    p: &PanlociParams,
) -> Result<(Vec<PanLocus>, PanlociStats), CommonError> {
    if species.len() < 2 {
        return Err(CommonError::Param("panloci 需要至少 2 个 --species".into()));
    }
    let names: Vec<String> = species.iter().map(|s| s.name.clone()).collect();
    for (i, a) in names.iter().enumerate() {
        for b in &names[i + 1..] {
            if a == b {
                return Err(CommonError::Param(format!("物种名重复: {a}")));
            }
        }
    }
    let orth = crate::panorth::read_orth(orth_path, &names)?;

    let mut st = PanlociStats::default();
    let mut gene_sets: Vec<Vec<crate::panorth::GeneProt>> = Vec::with_capacity(species.len());
    let mut gang_sets: Vec<Vec<DupGroup>> = Vec::with_capacity(species.len());
    for sp in species {
        // 一套基因组只读一次：gang 与基因表共用 refs/cds
        let refs = read_reference(&sp.genome)?;
        let cds = parse_cds(&sp.gff)?;
        let mut text = String::new();
        {
            use std::io::Read;
            reseq_common::io_util::open_maybe_gz(&sp.gff)?.read_to_string(&mut text)?;
        }
        let gps = gene_proteins(&refs, &text, &cds);
        let (mut groups, _ds) = if p.backend == "jcvi" {
            let mut jp = p.jcvi.clone();
            jp.sim = p.dup.clone();
            jp.threads = p.jcvi.threads.max(1);
            scan_jcvi(&refs, &cds, &jp)?
        } else {
            scan(&refs, &cds, &p.dup)
        };
        let mut dropped = 0usize;
        groups = resolve_members_to_genes(&sp.gff, &groups, &mut dropped)?;
        st.genes.push(gps.len());
        st.gangs.push(groups.len());
        gene_sets.push(gps);
        gang_sets.push(groups);
    }
    let loci = assemble_loci(&names, &gene_sets, &gang_sets, &orth, &mut st);
    Ok((loci, st))
}

fn create_with_parent(path: &Path) -> std::io::Result<std::fs::File> {
    if let Some(d) = path.parent() {
        if !d.as_os_str().is_empty() {
            std::fs::create_dir_all(d)?;
        }
    }
    std::fs::File::create(path)
}

/// 写 `#pan-loci v1` 主表（成员逐行）。
pub fn write_loci(path: &Path, loci: &[PanLocus]) -> Result<(), CommonError> {
    let mut w = std::io::BufWriter::new(create_with_parent(path)?);
    writeln!(w, "#pan-loci v1")?;
    writeln!(w, "#\tlocus_id\tspecies\tgene\tseqid\tlo\thi\tsrc")?;
    for l in loci {
        for m in &l.members {
            writeln!(
                w,
                "L{}\t{}\t{}\t{}\t{}\t{}\t{}",
                l.id, m.species, m.gene, m.seqid, m.lo, m.hi, m.src.as_str()
            )?;
        }
    }
    w.flush()?;
    Ok(())
}

/// 写 PAV 视角统计表（与主表同 stem + `.stat.tsv`）：
/// locus_id / n_species / n_members / present(逗号物种) / members(sp:gene;…)
pub fn write_loci_stat(path: &Path, loci: &[PanLocus]) -> Result<(), CommonError> {
    let mut w = std::io::BufWriter::new(create_with_parent(path)?);
    writeln!(w, "#pan-loci-stat v1")?;
    writeln!(w, "#\tlocus_id\tn_species\tn_members\tpresent\tmembers")?;
    for l in loci {
        let mut seen: Vec<&str> = Vec::new();
        for m in &l.members {
            if !seen.contains(&m.species.as_str()) {
                seen.push(&m.species);
            }
        }
        let mem = l
            .members
            .iter()
            .map(|m| format!("{}:{}", m.species, m.gene))
            .collect::<Vec<_>>()
            .join(";");
        writeln!(
            w,
            "L{}\t{}\t{}\t{}\t{}",
            l.id,
            seen.len(),
            l.members.len(),
            seen.join(","),
            mem
        )?;
    }
    w.flush()?;
    Ok(())
}

/// 为 `target::xspecies_backfill` 构造输入：仅输出**跨物种**（≥2 个物种有
/// 成员）的 locus；locus 按 id 数字序，成员按 (物种索引, 基因名) 全序并去重
/// ——同一 (物种,基因) 在同一 locus 出现两次是上游 bug，去重保确定性。
/// 物种名不在 `names` 里时整个 locus 跳过（读入表已经校验过，防御性处理）。
pub type BackfillGroup = (String, Vec<(usize, String)>);

pub fn group_for_backfill(loci: &[PanLocus], names: &[String]) -> Vec<BackfillGroup> {
    let mut out: Vec<(usize, BackfillGroup, )> = Vec::new();
    for l in loci {
        let mut ms: Vec<(usize, String)> = Vec::new();
        let mut ok = true;
        for m in &l.members {
            match names.iter().position(|n| *n == m.species) {
                Some(i) => ms.push((i, m.gene.clone())),
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if !ok {
            continue;
        }
        ms.sort();
        ms.dedup();
        let n_sp = ms.iter().map(|(i, _)| *i).collect::<std::collections::BTreeSet<usize>>().len();
        if n_sp < 2 {
            continue;
        }
        out.push((l.id, (format!("L{}", l.id), ms)));
    }
    out.sort_by_key(|(id, _)| *id);
    out.into_iter().map(|(_, g)| g).collect()
}

/// pangenome 总表 `out.pan_locus.tsv`：locus × 逐物种的借还视图。
/// 每个物种 4 列：`<sp>:gene`（成员名，多成员逗号连接；缺=MISSING）、
/// `<sp>:share`（复用 manifest 语义 direct/shared/xspecies/none/absent）、
/// `<sp>:covered`（成员体画布非 N 碱基合计）、`<sp>:copy`（拷贝数提示 =
/// 成员体摆放 cov_mean/λ；缺失成员留空）。
/// pan 总表单元格取数器：(物种索引, 成员) → (dup_share 值, 成员体覆盖, 剂量)。
pub type PanCell<'a> = dyn Fn(usize, &LocusMember) -> (String, u64, Option<f64>) + 'a;

pub fn write_pan_locus_tsv(
    path: &Path,
    names: &[String],
    loci: &[PanLocus],
    cell: &PanCell<'_>,
) -> Result<(), CommonError> {
    use std::io::Write;
    let mut w = std::io::BufWriter::new(create_with_parent(path)?);
    writeln!(w, "#pan-locus-table v1")?;
    let mut head = String::from("locus_id\tn_species\tn_members");
    for n in names {
        head.push_str(&format!("\t{n}:gene\t{n}:share\t{n}:covered\t{n}:copy"));
    }
    writeln!(w, "{head}")?;
    let mut loci: Vec<&PanLocus> = loci.iter().collect();
    loci.sort_by_key(|l| l.id);
    for l in loci {
        let mut present: Vec<&str> = Vec::new();
        for m in &l.members {
            if !present.contains(&m.species.as_str()) {
                present.push(&m.species);
            }
        }
        let mut line = format!("L{}\t{}\t{}", l.id, present.len(), l.members.len());
        for (si, n) in names.iter().enumerate() {
            let mine: Vec<&LocusMember> = l.members.iter().filter(|m| m.species == *n).collect();
            if mine.is_empty() {
                line.push_str("\tMISSING\tabsent\t0\t-");
                continue;
            }
            let genes = mine.iter().map(|m| m.gene.as_str()).collect::<Vec<_>>().join(",");
            let mut shares = Vec::new();
            let mut cov = 0u64;
            let mut cps: Vec<String> = Vec::new();
            for m in &mine {
                let (sh, cv, cp) = cell(si, m);
                shares.push(sh);
                cov += cv;
                cps.push(cp.map_or_else(|| "-".into(), |d| format!("{d:.2}")));
            }
            line.push_str(&format!("\t{genes}\t{}\t{cov}\t{}", shares.join(","), cps.join(",")));
        }
        writeln!(w, "{line}")?;
    }
    w.flush()?;
    Ok(())
}

/// 从 pan-loci 拆出**某物种的种内分组**（`--phase` 分相路径的 Inline gang 输入，
/// 语义等价 --dup-groups 文件；assembly --species 默认改用单参考同源的
/// auto dupscan）：同一 locus 内该物种成员 ≥2 才成组；成员跨
/// seqid 时按 seqid 拆开（gang 域严格单序列的既有契约）。id 保留 locus 数字号。
pub fn dup_groups_for_species(loci: &[PanLocus], species: &str) -> Vec<crate::dupscan::DupGroup> {
    use crate::dupscan::{DupClass, DupGroup};
    // 近邻切分阈值 = 单参考 dupscan 的窗口上限（window_bp，默认 500 kb）。
    // pan-locus 会把易位/远距旁系经跨物种正系边传递进同一 locus；若把同 seqid 上
    // 相距数十 Mb 的成员也当成一个 tandem gang，`merge_gang_regions` 的凸包会
    // 把中间成千上万个 region 全部吸收（影响参考结构投影）。故按相邻成员间隙
    // 切分为局部簇，仅局部 ≥2 成员成组。
    let win_bp = crate::dupscan::DupParams::default().window_bp;
    let mut ls: Vec<&PanLocus> = loci.iter().collect();
    ls.sort_by_key(|l| l.id);
    let mut out: Vec<DupGroup> = Vec::new();
    for l in ls {
        let mut mine: Vec<&LocusMember> = l.members.iter().filter(|m| m.species == species).collect();
        if mine.len() < 2 {
            continue;
        }
        mine.sort_by_key(|m| (m.seqid.as_str(), m.lo, m.gene.as_str()));
        let mut i = 0usize;
        while i < mine.len() {
            let j = mine[i..]
                .iter()
                .position(|m| m.seqid != mine[i].seqid)
                .map_or(mine.len(), |p| i + p);
            let g = &mine[i..j];
            let mut s = 0usize;
            for k in 1..=g.len() {
                // 段内按 lo 排序：相邻间隙 > win_bp 即切开（只合并近邻簇）
                if k == g.len() || g[k].lo - g[k - 1].hi > win_bp {
                    let sub = &g[s..k];
                    if sub.len() >= 2 {
                        out.push(DupGroup {
                            id: l.id,
                            seqid: sub[0].seqid.clone(),
                            lo: sub.iter().map(|m| m.lo).min().unwrap_or(0),
                            hi: sub.iter().map(|m| m.hi).max().unwrap_or(0),
                            class: DupClass::Tandem,
                            members: sub.iter().map(|m| m.gene.clone()).collect(),
                            min_sim: 0.0,
                        });
                    }
                    s = k;
                }
            }
            i = j;
        }
    }
    out
}

/// pan 合并代表序列（非多倍体 pan 输出）：每个 pan-locus 从成员中选一条代表
/// 序列——成员体覆盖比例最高；平手时锚画布优先，再按物种声明序 / 基因名。
/// 序列取自该成员所在画布的样本共识（已含 dup 堆回与 xspecies 回填），坐标
/// 为该成员基因体（0 基半开、参考正向，与 manifest/ploidy 一致）。
/// 产物：`{fa}`（`>L{id} species=... gene=... seqid=... start=... end=...
/// length=... covered_bp=... covered_frac=... share=...`，60 列折行；无可用成员
/// 的 locus 不写序列）与 `{tsv}`（`#pan-pseudo v1` + `#columns`，逐 locus 一行，
/// 无可用成员字段记 `-`）。返回 (代表序列条数, locus 行数)。
pub fn write_pan_pseudo(
    fa_path: &Path,
    tsv_path: &Path,
    names: &[String],
    targets: &[TargetResult],
    loci: &[PanLocus],
    anchor: Option<&str>,
) -> Result<(usize, usize), CommonError> {
    fn tok(s: &str) -> String {
        s.chars()
            .map(|c| {
                if c.is_ascii_graphic() && c != '>' && c != '|' {
                    c
                } else {
                    '_'
                }
            })
            .collect()
    }
    let sp_index: HashMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, n)| (n.as_str(), i))
        .collect();
    let anchor_idx = anchor.and_then(|a| sp_index.get(a).copied()).unwrap_or(0);
    let mut gene_idx: Vec<HashMap<String, (usize, usize)>> = Vec::with_capacity(targets.len());
    for t in targets {
        let mut m: HashMap<String, (usize, usize)> = HashMap::new();
        for (ri, r) in t.regions.iter().enumerate() {
            for (gi, g) in r.def.genes.iter().enumerate() {
                m.entry(g.name.clone()).or_insert((ri, gi));
            }
        }
        gene_idx.push(m);
    }
    let mut wf = std::io::BufWriter::new(create_with_parent(fa_path)?);
    let mut wt = std::io::BufWriter::new(create_with_parent(tsv_path)?);
    writeln!(wt, "#pan-pseudo v1")?;
    writeln!(
        wt,
        "#columns\tlocus_id\tspecies\tgene\tseqid\tstart\tend\tlength\tcovered_bp\tcovered_frac\tshare\tn_members"
    )?;
    let mut order: Vec<&PanLocus> = loci.iter().collect();
    order.sort_by_key(|l| l.id);
    struct Cand<'a> {
        si: usize,
        sp: &'a str,
        gene: &'a str,
        seqid: &'a str,
        ri: usize,
        gi: usize,
        a: usize,
        b: usize,
        covered: u64,
        len: u64,
        share: String,
    }
    let mut nrec = 0usize;
    for l in &order {
        let mut best: Option<Cand<'_>> = None;
        for m in &l.members {
            let Some(&si) = sp_index.get(m.species.as_str()) else {
                continue;
            };
            let Some(&(ri, gi)) = gene_idx[si].get(m.gene.as_str()) else {
                continue;
            };
            let t = &targets[si];
            let r = &t.regions[ri];
            let g = &r.def.genes[gi];
            let sl = r.seq.len() as i64;
            let a = (g.start - r.def.start).max(0).min(sl) as usize;
            let b = (g.end - r.def.start).max(0).min(sl) as usize;
            if b <= a {
                continue;
            }
            let covered = r.seq[a..b].iter().filter(|&&c| c != b'N').count() as u64;
            let len = (b - a) as u64;
            let share = dup_share_of(t, ri, &m.gene).0;
            let c = Cand {
                si,
                sp: &m.species,
                gene: &m.gene,
                seqid: &m.seqid,
                ri,
                gi,
                a,
                b,
                covered,
                len,
                share,
            };
            let better = match &best {
                None => true,
                Some(cur) => {
                    // 覆盖比例高者胜（整数交叉乘）；平手锚画布优先，再物种序/基因名
                    let lhs = c.covered * cur.len;
                    let rhs = cur.covered * c.len;
                    if lhs != rhs {
                        lhs > rhs
                    } else if (c.si == anchor_idx) != (cur.si == anchor_idx) {
                        c.si == anchor_idx
                    } else if c.si != cur.si {
                        c.si < cur.si
                    } else {
                        c.gene < cur.gene
                    }
                }
            };
            if better {
                best = Some(c);
            }
        }
        match best {
            Some(c) => {
                let r = &targets[c.si].regions[c.ri];
                let g = &r.def.genes[c.gi];
                let frac = c.covered as f64 / c.len.max(1) as f64;
                writeln!(
                    wf,
                    ">L{} species={} gene={} seqid={} start={} end={} length={} covered_bp={} covered_frac={:.4} share={}",
                    l.id,
                    tok(c.sp),
                    tok(c.gene),
                    tok(c.seqid),
                    g.start,
                    g.end,
                    c.len,
                    c.covered,
                    frac,
                    tok(&c.share)
                )?;
                for chunk in r.seq[c.a..c.b].chunks(60) {
                    wf.write_all(chunk)?;
                    wf.write_all(b"\n")?;
                }
                writeln!(
                    wt,
                    "L{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}",
                    l.id,
                    c.sp,
                    c.gene,
                    c.seqid,
                    g.start,
                    g.end,
                    c.len,
                    c.covered,
                    frac,
                    c.share,
                    l.members.len()
                )?;
                nrec += 1;
            }
            None => {
                writeln!(
                    wt,
                    "L{}\t-\t-\t-\t-\t-\t0\t0\t0.0000\t-\t{}",
                    l.id,
                    l.members.len()
                )?;
            }
        }
    }
    wf.flush()?;
    wt.flush()?;
    Ok((nrec, order.len()))
}

/// 读主表（assembly --pan-loci 消费）。物种名须能按当前 names 定位。
pub fn read_loci(path: &Path, names: &[String]) -> Result<Vec<PanLocus>, CommonError> {
    let text = std::fs::read_to_string(path)?;
    let mut version_checked = false;
    let mut by_id: HashMap<usize, PanLocus> = HashMap::new();
    let mut order: Vec<usize> = Vec::new();
    for line in text.lines() {
        if line.is_empty() {
            continue;
        }
        if line.starts_with('#') {
            if !version_checked {
                if line.trim_end() != "#pan-loci v1" {
                    return Err(CommonError::Param(format!(
                        "pan-loci 契约版本不符（需要 '#pan-loci v1'）: {line}"
                    )));
                }
                version_checked = true;
            }
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != 7 {
            return Err(CommonError::Param(format!("pan-loci 行字段数错误: {line}")));
        }
        let Some(id) = f[0].strip_prefix('L').and_then(|s| s.parse::<usize>().ok()) else {
            return Err(CommonError::Param(format!("pan-loci locus id: {}", f[0])));
        };
        if names.iter().all(|n| *n != f[1]) {
            return Err(CommonError::Param(format!(
                "pan-loci 物种名不在当前 --species 列表: {}",
                f[1]
            )));
        }
        let (Ok(lo), Ok(hi)) = (f[4].parse::<i64>(), f[5].parse::<i64>()) else {
            return Err(CommonError::Param(format!("pan-loci 坐标列: {line}")));
        };
        if lo < 0 || hi < lo {
            return Err(CommonError::Param(format!("pan-loci 坐标越界: {line}")));
        }
        let m = LocusMember {
            species: f[1].to_string(),
            gene: f[2].to_string(),
            seqid: f[3].to_string(),
            lo,
            hi,
            src: LocusSrc::parse(f[6])?,
        };
        by_id.entry(id).or_insert_with(|| {
            order.push(id);
            PanLocus { id, members: Vec::new() }
        }).members.push(m);
    }
    let mut loci: Vec<PanLocus> = order.iter().filter_map(|i| by_id.remove(i)).collect();
    for l in &mut loci {
        l.canon_sort();
    }
    if !version_checked {
        return Err(CommonError::Param("pan-loci 缺少 '#pan-loci v1' 头".into()));
    }
    Ok(loci)
}

/// G4 画布裁剪计划：`per_species[i]` = 第 i 幅画布可裁的基因集（与物种名数组
/// 对齐；锚画布恒为空）。纯函数——输入只有 loci 分区、RBH 边（含 pident）、
/// 锚画布的位点覆盖证据，产物层决策不含任何 IO。
pub struct PrunePlan {
    pub per_species: Vec<std::collections::BTreeSet<String>>,
    /// 全计划被裁基因总数（banner 记账）
    pub total: usize,
    /// 分箱判定过的「保守且锚已摆」候选 locus 数（用于解释裁剪率）
    pub candidates: usize,
}

/// G4 分箱：对非锚画布 X、位点 L，**保留全量跑**当且仅当踩中任一条：
/// ① L 在 X 上成员数 ≠1（串联/邻位拷贝 = 画布内剂量语义，必须实测）；
/// ② L 任意成员 src==Dup（gang 结构跨画布不稳定）；
/// ③ X 成员到锚成员不存在 pident ≥ τ 的 RBH 边（分歧大 / 私有，正是 pan 的本职）；
/// ④ 锚画布上 L 覆盖 = 0（锚都没摆上，别的画布必须自己试——不裁"借不到证据"的位点）。
/// 其余 = 保守直系且锚已摆上 → 在 X 上裁剪（产物如实记 unevaluated）。
/// 注：loci.tsv 按 union-find 把每基因分进恰好一个 locus（分区），故无需
/// 跨 locus 保护；不在任何 locus 的基因根本不会进候选集（保守不裁）。
pub fn compute_prune_plan(
    loci: &[PanLocus],
    edges: &[OrthEdge],
    tau: f64,
    species: &[String],
    anchor: &str,
    anchor_covered: &HashMap<usize, u64>,
) -> PrunePlan {
    use std::collections::BTreeSet;
    let ai = species.iter().position(|s| s == anchor).expect("锚须为声明物种（CLI 已校验）");
    // RBH 边按有向两向展开：key = (物种下标, 基因, 对侧物种下标, 对侧基因)。
    // 单位归一：#pan-orth v1 的 pident 是百分数（93.87 式，契约例），τ 是
    // 比例（0.95 式，CLI 域 [0.5,1.0]）→ 边权统一除以 100 再比。
    let mut pid: HashMap<(usize, String, usize, String), f64> = HashMap::new();
    for e in edges {
        let frac = e.pident / 100.0;
        for (k, v) in [
            ((e.a, e.gene_a.clone(), e.b, e.gene_b.clone()), frac),
            ((e.b, e.gene_b.clone(), e.a, e.gene_a.clone()), frac),
        ] {
            let slot = pid.entry(k).or_insert(-1.0);
            *slot = slot.max(v);
        }
    }
    let mut per_species: Vec<BTreeSet<String>> = species.iter().map(|_| BTreeSet::new()).collect();
    let mut total = 0usize;
    let mut candidates = 0usize;
    for l in loci {
        let dup_any = l.members.iter().any(|m| m.src == LocusSrc::Dup);
        let anchor_g: Vec<&str> =
            l.members.iter().filter(|m| m.species == anchor).map(|m| m.gene.as_str()).collect();
        let anchored = anchor_covered.get(&l.id).copied().unwrap_or(0) > 0;
        if dup_any || anchor_g.is_empty() || !anchored {
            continue; // 保 ①②④：该 locus 所有非锚画布全量跑
        }
        for xi in 0..species.len() {
            if xi == ai {
                continue;
            }
            let xs: Vec<&LocusMember> =
                l.members.iter().filter(|m| m.species == species[xi]).collect();
            if xs.len() != 1 {
                continue; // 保 ①（画布内多成员）
            }
            let g = xs[0].gene.as_str();
            // 保 ③：X 成员 g 到任一锚成员须有 pident≥τ 的 RBH 边
            let conserved = anchor_g
                .iter()
                .any(|h| pid.get(&(xi, g.to_string(), ai, h.to_string())).copied().unwrap_or(-1.0) >= tau);
            if conserved {
                candidates += 1;
                per_species[xi].insert(g.to_string());
                total += 1;
            }
        }
    }
    PrunePlan { per_species, total, candidates }
}

/// `--pan-graph-assist` P1 剂量门供给：每个 region 的**跨画布期望拷贝数**。
///
/// region→gene→L→期望：region 内每个基因名 g 在本画布物种 `species` 的 pan
/// locus 成员中查找；该 locus 的期望拷贝数 = 它在 `names` 声明画布上的
/// **最大成员数**（同一画布内按 (物种, 基因) 去重计数；不在 `names` 里的
/// 成员不计）。region 命中多个基因/多个 locus 时取最大；无命中记 1
/// （= 不放松剂量门，等价二倍体先验）。返回长度与 `regions` 逐项对齐，值 ≥1。
pub fn expect_copies_for_regions<S: AsRef<str>>(
    loci: &[PanLocus],
    names: &[String],
    species: &str,
    regions: &[Vec<S>],
) -> Vec<u32> {
    use std::collections::{HashMap, HashSet};
    let declared: HashSet<&str> = names.iter().map(|n| n.as_str()).collect();
    // 每 locus 的跨画布最大成员数（去重后计数）
    let mut max_copies: Vec<u32> = Vec::with_capacity(loci.len());
    for l in loci {
        let mut per_sp: HashMap<&str, HashSet<&str>> = HashMap::new();
        for m in &l.members {
            if declared.contains(m.species.as_str()) {
                per_sp
                    .entry(m.species.as_str())
                    .or_default()
                    .insert(m.gene.as_str());
            }
        }
        let mx = per_sp.values().map(|s| s.len()).max().unwrap_or(0) as u32;
        max_copies.push(mx.max(1));
    }
    // (本画布物种, 基因) → locus 下标
    let mut by_gene: HashMap<&str, Vec<usize>> = HashMap::new();
    for (li, l) in loci.iter().enumerate() {
        for m in &l.members {
            if m.species == species {
                let v = by_gene.entry(m.gene.as_str()).or_default();
                if !v.contains(&li) {
                    v.push(li);
                }
            }
        }
    }
    regions
        .iter()
        .map(|gs| {
            let mut e = 1u32;
            for g in gs {
                if let Some(ls) = by_gene.get(g.as_ref()) {
                    for &li in ls {
                        e = e.max(max_copies[li]);
                    }
                }
            }
            e
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dupscan::DupClass;
    use crate::panorth::GeneProt;

    fn gp(name: &str, seqid: &str, lo: i64, hi: i64) -> GeneProt {
        GeneProt {
            name: name.into(),
            seqid: seqid.into(),
            lo,
            hi,
            prot: b"M".to_vec(),
        }
    }
    fn gang(seqid: &str, lo: i64, hi: i64, members: &[&str]) -> DupGroup {
        DupGroup {
            id: 0,
            seqid: seqid.into(),
            lo,
            hi,
            class: DupClass::Tandem,
            members: members.iter().map(|s| s.to_string()).collect(),
            min_sim: 0.9,
        }
    }

    fn fixture() -> (Vec<String>, Vec<Vec<GeneProt>>, Vec<Vec<DupGroup>>, Vec<OrthEdge>) {
        // spA: 串联对 gA0/gA1 + 单拷贝 covA + 孤儿 onlyA
        // spB: 串联对 gB0/gB1 + 单拷贝 covB
        let names = vec!["spA".to_string(), "spB".to_string()];
        let genes = vec![
            vec![gp("gA0", "cA", 100, 600), gp("gA1", "cA", 700, 1200), gp("covA", "cA", 2000, 2500), gp("onlyA", "cA", 3000, 3400)],
            vec![gp("gB0", "cB", 150, 650), gp("gB1", "cB", 900, 1400), gp("covB", "cB", 2100, 2600)],
        ];
        let gangs = vec![
            vec![gang("cA", 100, 1200, &["gA0", "gA1"])],
            vec![gang("cB", 150, 1400, &["gB0", "gB1"])],
        ];
        let orth = vec![
            OrthEdge { a: 0, gene_a: "gA0".into(), b: 1, gene_b: "gB0".into(), pident: 97.0, bits: 800.0 },
            OrthEdge { a: 0, gene_a: "covA".into(), b: 1, gene_b: "covB".into(), pident: 99.0, bits: 700.0 },
        ];
        (names, genes, gangs, orth)
    }

    #[test]
    fn read_loci_rejects_missing_header_and_bad_coords() {
        let names = vec!["a".to_string(), "b".to_string()];
        let dir = std::env::temp_dir().join(format!("panloci_neg_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let nohead = dir.join("nohead.tsv");
        std::fs::write(&nohead, "L1\ta\tg1\tchr1\t0\t100\torth\n").unwrap();
        assert!(read_loci(&nohead, &names).is_err());
        let badcoord = dir.join("badcoord.tsv");
        std::fs::write(&badcoord, "#pan-loci v1\nL1\ta\tg1\tchr1\t100\t0\torth\n").unwrap();
        assert!(read_loci(&badcoord, &names).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn orth_and_dup_merge_into_shared_loci() {
        let (names, genes, gangs, orth) = fixture();
        let mut st = PanlociStats::default();
        let loci = assemble_loci(&names, &genes, &gangs, &orth, &mut st);
        assert_eq!(st.orth_used, 2);
        assert_eq!(st.orth_unmapped, 0);
        assert_eq!(st.dup_unmapped, 0);
        assert_eq!(st.loci, 3, "串联联合座 + 共享单拷贝座 + 孤儿座");
        assert_eq!(st.multi_species, 2);
        // L 编号按最小成员键：spA:cA:100 的联合座第一
        assert_eq!(loci[0].id, 1);
        assert_eq!(
            loci[0].members.iter().map(|m| (m.species.as_str(), m.gene.as_str(), m.src)).collect::<Vec<_>>(),
            vec![
                ("spA", "gA0", LocusSrc::Orth),
                ("spA", "gA1", LocusSrc::Dup),
                ("spB", "gB0", LocusSrc::Orth),
                ("spB", "gB1", LocusSrc::Dup),
            ]
        );
        // 单物种孤儿座
        let orph = loci.iter().find(|l| l.members.len() == 1).unwrap();
        assert_eq!(orph.members[0].src, LocusSrc::Single);
        assert_eq!(orph.members[0].gene, "onlyA");
    }

    #[test]
    fn loci_numbering_is_permutation_invariant() {
        let (names, genes, gangs, orth) = fixture();
        let mut st1 = PanlociStats::default();
        let loci1 = assemble_loci(&names, &genes, &gangs, &orth, &mut st1);
        // 物种输入顺序完全反转（orth 边下标随之交换）
        let names2: Vec<String> = names.iter().rev().cloned().collect();
        let genes2: Vec<Vec<GeneProt>> = genes.iter().rev().cloned().collect();
        let gangs2: Vec<Vec<DupGroup>> = gangs.iter().rev().cloned().collect();
        let orth2: Vec<OrthEdge> = orth
            .iter()
            .map(|e| OrthEdge {
                a: names.len() - 1 - e.a,
                gene_a: e.gene_a.clone(),
                b: names.len() - 1 - e.b,
                gene_b: e.gene_b.clone(),
                pident: e.pident,
                bits: e.bits,
            })
            .collect();
        let mut st2 = PanlociStats::default();
        let loci2 = assemble_loci(&names2, &genes2, &gangs2, &orth2, &mut st2);
        let dump = |ls: &[PanLocus]| {
            ls.iter()
                .map(|l| {
                    format!(
                        "L{}\t{}",
                        l.id,
                        l.members
                            .iter()
                            .map(|m| format!("{}:{}:{}", m.species, m.gene, m.src.as_str()))
                            .collect::<Vec<_>>()
                            .join(";")
                    )
                })
                .collect::<Vec<_>>()
                .join("\n")
        };
        assert_eq!(dump(&loci1), dump(&loci2));
    }

    #[test]
    fn loci_tsv_roundtrip() {
        let (names, genes, gangs, orth) = fixture();
        let mut st = PanlociStats::default();
        let loci = assemble_loci(&names, &genes, &gangs, &orth, &mut st);
        let path = std::env::temp_dir().join(format!("panloci_rt_{}.tsv", std::process::id()));
        write_loci(&path, &loci).unwrap();
        let back = read_loci(&path, &names).unwrap();
        assert_eq!(back, loci);
        let stat = path.with_extension("stat.tsv");
        write_loci_stat(&stat, &loci).unwrap();
        let txt = std::fs::read_to_string(&stat).unwrap();
        assert!(txt.contains("L1\t2\t4\tspA,spB\tspA:gA0;spA:gA1;spB:gB0;spB:gB1"), "{txt}");
        std::fs::remove_file(&path).unwrap();
        std::fs::remove_file(&stat).unwrap();
    }

    #[test]
    fn unmapped_members_are_counted_not_fatal() {
        let (names, mut genes, gangs, mut orth) = fixture();
        // 抹掉 spB 的 gB1：gang 成员与 orth 目标之一都不存在时按计数降级
        genes[1].retain(|g| g.name != "gB1");
        orth.push(OrthEdge {
            a: 0,
            gene_a: "gA0".into(),
            b: 1,
            gene_b: "ghost".into(),
            pident: 90.0,
            bits: 1.0,
        });
        let mut st = PanlociStats::default();
        let loci = assemble_loci(&names, &genes, &gangs, &orth, &mut st);
        assert_eq!(st.orth_unmapped, 1);
        assert_eq!(st.dup_unmapped, 1);
        // gA0 与 gB0 仍经 gang∩orth 连通；ghost 不产生成员
        let l1 = &loci[0];
        assert!(l1.members.iter().any(|m| m.gene == "gB0") && l1.members.iter().any(|m| m.gene == "gA1"));
    }

    #[test]
    fn group_for_backfill_filters_and_orders() {
        let (names, genes, gangs, orth) = fixture();
        let mut st = PanlociStats::default();
        let mut loci = assemble_loci(&names, &genes, &gangs, &orth, &mut st);
        for l in &mut loci {
            l.canon_sort();
        }
        let g = group_for_backfill(&loci, &names);
        // 4 成员串联 joint locus + covA/covB 共享 locus 都是跨物种；onlyA 单物种被滤
        assert_eq!(g.len(), 2, "joint + cov 两个跨物种 locus");
        // 数字序：joint=L1?（编号按 min member key，fixture 顺序联合族在前）
        for (lid, ms) in &g {
            assert!(lid.starts_with('L'));
            let mut sorted = ms.clone();
            sorted.sort();
            assert_eq!(sorted, *ms, "成员须 (物种索引,基因) 全序: {lid}");
            assert!(ms.windows(2).any(|w| w[0].0 != w[1].0), "{lid} 至少两个物种");
        }
        let joint = &g[0].1;
        assert_eq!(joint.len(), 4, "串联 joint locus 4 成员");
        // 未知物种名 → 整 locus 跳过
        let other = vec!["nope".to_string()];
        assert!(group_for_backfill(&loci, &other).is_empty());
    }

    #[test]
    fn dup_groups_for_species_splits_by_seqid_and_size() {
        let (names, genes, gangs, orth) = fixture();
        let mut st = PanlociStats::default();
        let loci = assemble_loci(&names, &genes, &gangs, &orth, &mut st);
        let gs = dup_groups_for_species(&loci, "spA");
        assert_eq!(gs.len(), 1, "只有串联 joint locus 给出种内组");
        assert_eq!(gs[0].members, vec!["gA0".to_string(), "gA1".to_string()]);
        assert_eq!(dup_groups_for_species(&loci, "spB").len(), 1);
        // 同 locus 同物种但两个 seqid、各 1 成员：不构成组
        let cross = PanLocus {
            id: 99,
            members: vec![
                LocusMember { species: "spA".into(), gene: "x1".into(), seqid: "c1".into(), lo: 1, hi: 2, src: LocusSrc::Orth },
                LocusMember { species: "spA".into(), gene: "x2".into(), seqid: "c2".into(), lo: 1, hi: 2, src: LocusSrc::Orth },
                LocusMember { species: "spB".into(), gene: "y1".into(), seqid: "c9".into(), lo: 5, hi: 9, src: LocusSrc::Single },
            ],
        };
        assert!(dup_groups_for_species(std::slice::from_ref(&cross), "spA").is_empty());
        assert!(dup_groups_for_species(std::slice::from_ref(&cross), "spB").is_empty());
    }

    /// 近邻切分：同 seqid 同 locus 的远距成员（易位/远距旁系）不能并成 tandem gang，
    /// 否则 merge_gang_regions 的凸包会吸收中间全部 region；按 window_bp 切局部簇。
    #[test]
    fn dup_groups_for_species_locality_split() {
        let mk = |id: usize, gene: &str, lo: i64, hi: i64| PanLocus {
            id,
            members: vec![LocusMember {
                species: "spA".into(),
                gene: gene.into(),
                seqid: "c1".into(),
                lo,
                hi,
                src: LocusSrc::Orth,
            }],
        };
        let mut l = mk(7, "a1", 1_000, 2_000);
        l.members.push(LocusMember {
            species: "spA".into(),
            gene: "a2".into(),
            seqid: "c1".into(),
            lo: 8_000,
            hi: 9_000,
            src: LocusSrc::Orth,
        });
        l.members.push(LocusMember {
            species: "spA".into(),
            gene: "a3".into(),
            seqid: "c1".into(),
            lo: 20_000_000,
            hi: 20_001_000,
            src: LocusSrc::Orth,
        });
        let gs = dup_groups_for_species(std::slice::from_ref(&l), "spA");
        assert_eq!(gs.len(), 1, "只有近邻 a1+a2 成组，远距 a3 被切掉");
        assert_eq!(gs[0].members, vec!["a1".to_string(), "a2".to_string()]);
        assert_eq!((gs[0].lo, gs[0].hi), (1_000, 9_000));
        // 只有远距两人（间隔 20 Mb > window_bp）→ 不成组
        let mut far = mk(8, "b1", 1_000, 2_000);
        far.members.push(LocusMember {
            species: "spA".into(),
            gene: "b2".into(),
            seqid: "c1".into(),
            lo: 20_000_000,
            hi: 20_001_000,
            src: LocusSrc::Orth,
        });
        assert!(dup_groups_for_species(std::slice::from_ref(&far), "spA").is_empty());
    }

    // ---- G4 分箱纯函数 ----
    fn lm(sp: &str, g: &str, src: LocusSrc) -> LocusMember {
        LocusMember { species: sp.into(), gene: g.into(), seqid: "c".into(), lo: 0, hi: 100, src }
    }
    fn edge(sa: usize, ga: &str, sb: usize, gb: &str, p: f64) -> OrthEdge {
        OrthEdge { a: sa, gene_a: ga.into(), b: sb, gene_b: gb.into(), pident: p, bits: 1.0 }
    }
    fn sps() -> Vec<String> {
        vec!["A".to_string(), "B".to_string(), "C".to_string()]
    }

    #[test]
    fn prune_plan_binning() {
        use std::collections::BTreeSet;
        let loci = vec![
            // 0: A/B 保守直系 + 锚已摆 → B 裁
            PanLocus { id: 0, members: vec![lm("A", "g0", LocusSrc::Orth), lm("B", "g0", LocusSrc::Orth)] },
            // 1: pident 0.94 < τ → 保
            PanLocus { id: 1, members: vec![lm("A", "g1", LocusSrc::Orth), lm("B", "g1", LocusSrc::Orth)] },
            // 2: 边界 pident == τ → 裁（含等号）
            PanLocus { id: 2, members: vec![lm("A", "g2", LocusSrc::Orth), lm("B", "g2", LocusSrc::Orth)] },
            // 3: 锚没摆上（covered=0）→ 保
            PanLocus { id: 3, members: vec![lm("A", "g3", LocusSrc::Orth), lm("B", "g3", LocusSrc::Orth)] },
            // 4: B 双成员（剂量语义）→ 保
            PanLocus { id: 4, members: vec![
                lm("A", "g4", LocusSrc::Orth), lm("B", "g4a", LocusSrc::Orth), lm("B", "g4b", LocusSrc::Orth)] },
            // 5: C 成员带 Dup 边（结构跨画布不稳）→ 全体保
            PanLocus { id: 5, members: vec![
                lm("A", "g5", LocusSrc::Orth), lm("B", "g5", LocusSrc::Orth), lm("C", "g5", LocusSrc::Dup)] },
            // 6: 锚画布缺席（pan 表 MISSING 语义）→ 无裁决依据，保 B
            PanLocus { id: 6, members: vec![lm("B", "g6", LocusSrc::Single)] },
            // 7: B/C 保守但锚无对应成员 → 保（同 6：借不到锚证据）
            PanLocus { id: 7, members: vec![lm("B", "g7", LocusSrc::Orth), lm("C", "g7", LocusSrc::Orth)] },
            // 8: 私有 A 单员 → 锚自身永不裁
            PanLocus { id: 8, members: vec![lm("A", "g8", LocusSrc::Single)] },
        ];
        // 边权用契约单位（百分数）：94.0/100 < 0.95，95.0/100 == 0.95（含等号）
        let edges = vec![
            edge(0, "g0", 1, "g0", 97.0),
            edge(0, "g1", 1, "g1", 94.0),
            edge(0, "g2", 1, "g2", 95.0),
            edge(0, "g3", 1, "g3", 99.0),
            edge(0, "g4", 1, "g4a", 99.0),
            edge(0, "g4", 1, "g4b", 99.0),
            edge(0, "g5", 1, "g5", 99.0),
            edge(1, "g6", 2, "g6", 99.0),
            edge(1, "g7", 2, "g7", 99.0),
        ];
        let cov: HashMap<usize, u64> =
            [(0usize, 700u64), (1, 700), (2, 700), (3, 0), (4, 700), (5, 700), (6, 0), (7, 0), (8, 500)]
                .into_iter()
                .collect();
        let plan = compute_prune_plan(&loci, &edges, 0.95, &sps(), "A", &cov);
        assert_eq!(plan.per_species[0], BTreeSet::new(), "锚画布恒不裁");
        assert_eq!(plan.per_species[1], BTreeSet::from(["g0".to_string(), "g2".to_string()]));
        assert!(plan.per_species[2].is_empty());
        assert_eq!(plan.total, 2);
        assert_eq!(plan.candidates, 2);
    }

    #[test]
    fn expect_copies_cross_canvas_max() {
        let loci = vec![
            // L0：A 1 员，B 2 员 → 跨画布 max = 2
            PanLocus {
                id: 0,
                members: vec![
                    lm("A", "gA", LocusSrc::Orth),
                    lm("B", "gB1", LocusSrc::Orth),
                    lm("B", "gB2", LocusSrc::Orth),
                ],
            },
            // L1：A 2 员，B 1 员 → max = 2
            PanLocus {
                id: 1,
                members: vec![
                    lm("A", "hA1", LocusSrc::Orth),
                    lm("A", "hA2", LocusSrc::Orth),
                    lm("B", "hB", LocusSrc::Orth),
                ],
            },
            // L2：双画布各 1 员 → max = 1
            PanLocus {
                id: 2,
                members: vec![lm("A", "kA", LocusSrc::Orth), lm("B", "kB", LocusSrc::Orth)],
            },
            // L3：C 三员串联族 → max = 3
            PanLocus {
                id: 3,
                members: vec![
                    lm("C", "c1", LocusSrc::Dup),
                    lm("C", "c2", LocusSrc::Dup),
                    lm("C", "c3", LocusSrc::Dup),
                ],
            },
            // L4：未声明画布 Z 有 3 员、A 1 员 → 只数声明画布 max = 1
            PanLocus {
                id: 4,
                members: vec![
                    lm("A", "zA", LocusSrc::Orth),
                    lm("Z", "z1", LocusSrc::Orth),
                    lm("Z", "z2", LocusSrc::Orth),
                    lm("Z", "z3", LocusSrc::Orth),
                ],
            },
            // L5：重复成员行（同一 (物种,基因) 两行）→ 去重后 1
            PanLocus {
                id: 5,
                members: vec![lm("A", "dA", LocusSrc::Orth), lm("A", "dA", LocusSrc::Orth)],
            },
        ];
        let names = sps(); // A, B, C
                           // 画布 A：混入不在任何 locus 的基因/空 region 均不抬期望
        let reg_a: Vec<Vec<&str>> = vec![
            vec!["gA"],         // L0 → 2
            vec!["hA1", "hA2"], // L1 → 2
            vec!["kA"],         // L2 → 1
            vec![],             // 无基因 → 1
            vec!["nope"],       // 不在任何 locus → 1
            vec!["zA"],         // L4（Z 未声明）→ 1
            vec!["dA"],         // L5 重复行去重 → 1
            vec!["kA", "c_x"],  // 混合：max(1, 1) = 1
        ];
        assert_eq!(
            expect_copies_for_regions(&loci, &names, "A", &reg_a),
            vec![2, 2, 1, 1, 1, 1, 1, 1]
        );
        // 画布 B：L0 两成员同 region → 2；hB → L1 跨画布 max 2
        let reg_b: Vec<Vec<String>> = vec![
            vec!["gB1".to_string(), "gB2".to_string()],
            vec!["hB".to_string()],
            vec!["kB".to_string()],
        ];
        assert_eq!(
            expect_copies_for_regions(&loci, &names, "B", &reg_b),
            vec![2, 2, 1]
        );
        // 画布 C：三员串联族 → 3（对应 allele 剂量门 P=3 放松）
        let reg_c: Vec<Vec<&str>> = vec![vec!["c1"], vec!["c2", "c3"]];
        assert_eq!(
            expect_copies_for_regions(&loci, &names, "C", &reg_c),
            vec![3, 3]
        );
        // 空 region 列表 → 空
        let empty: Vec<Vec<String>> = Vec::new();
        assert!(expect_copies_for_regions(&loci, &names, "C", &empty).is_empty());
    }
}
