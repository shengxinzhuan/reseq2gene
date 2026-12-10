//! DNA k-mer 2-bit 编码与 canonical（双向合并）工具。
//!
//! 编码: A=0, C=1, G=2, T=3（标准 2-bit DNA 编码；与 Trinity 的 G=0/A=1/T=2/C=3
//! 不同，本项目自 v0.1.0 起独立定义）。互补 = `x ^ 3`。
//! canonical k-mer = min(forward, revcomp)，使正反两条链的同一物理 k-mer 落到同一键。
//! k ≤ 31（u64 可容纳 62 bit；k=32 时 2k=64 也可用掩码全 1，本实现保守限 31）。

pub const MAX_K: usize = 31;

#[inline]
pub fn base_to_int(c: u8) -> Option<u8> {
    match c {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

#[inline]
pub fn int_to_base(v: u8) -> u8 {
    [b'A', b'C', b'G', b'T'][(v & 3) as usize]
}

/// 低 2k 位全 1 掩码。
#[inline]
pub fn mask(k: usize) -> u64 {
    debug_assert!(k <= 32);
    if k >= 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    }
}

/// 定长（≤MAX_K）序列编码；含非 ACGT 返回 None。
pub fn encode(seq: &[u8]) -> Option<u64> {
    if seq.len() > MAX_K {
        return None;
    }
    let mut v = 0u64;
    for &c in seq {
        v = (v << 2) | base_to_int(c)? as u64;
    }
    Some(v)
}

/// 解码为字符串（大写）。
pub fn decode(mut kmer: u64, k: usize) -> Vec<u8> {
    let mut out = vec![0u8; k];
    for i in (0..k).rev() {
        out[i] = int_to_base((kmer & 3) as u8);
        kmer >>= 2;
    }
    out
}

/// 反向互补（2k 位域内）。
pub fn revcomp(mut kmer: u64, k: usize) -> u64 {
    let mut r = 0u64;
    for _ in 0..k {
        r = (r << 2) | (3 - (kmer & 3));
        kmer >>= 2;
    }
    r
}

/// canonical = min(fwd, revcomp)。
#[inline]
pub fn canonical(kmer: u64, k: usize) -> u64 {
    let rc = revcomp(kmer, k);
    if rc < kmer {
        rc
    } else {
        kmer
    }
}

/// 对序列枚举所有合法 k-mer（canonical 键）。含非 ACGT 的窗口被跳过（滑 1 碱基继续）。
pub fn for_each_kmer(seq: &[u8], k: usize, mut f: impl FnMut(u64)) {
    assert!((1..=MAX_K).contains(&k), "k must be in [1,{MAX_K}]");
    let mask = mask(k);
    let rev_shift = (2 * k - 2) as u32;
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid = 0usize;
    for &c in seq {
        match base_to_int(c) {
            Some(v) => {
                fwd = ((fwd << 2) | v as u64) & mask;
                rev = (rev >> 2) | ((v ^ 3) as u64) << rev_shift;
                if valid < k {
                    valid += 1;
                }
                if valid == k {
                    f(if rev < fwd { rev } else { fwd });
                }
            }
            None => {
                fwd = 0;
                rev = 0;
                valid = 0;
            }
        }
    }
}

/// 同 `for_each_kmer`，但额外给出窗口起点和"正向编码是否大于反向互补"
/// （即该窗口是否以反向形式落在 canonical 上）。
///
/// 索引构建/读段映射需要在每个窗口上同时拿到位置与朝向；用 `encode()` 逐窗口
/// 重算是 O(k) 每窗口（k=25 时浪费 25 倍），这里复用滚动编码，保持 O(1) 每窗口。
pub fn for_each_kmer_pos(seq: &[u8], k: usize, mut f: impl FnMut(usize, u64, bool)) {
    assert!((1..=MAX_K).contains(&k), "k must be in [1,{MAX_K}]");
    let mask = mask(k);
    let rev_shift = (2 * k - 2) as u32;
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid = 0usize;
    for (i, &c) in seq.iter().enumerate() {
        match base_to_int(c) {
            Some(v) => {
                fwd = ((fwd << 2) | v as u64) & mask;
                rev = (rev >> 2) | ((v ^ 3) as u64) << rev_shift;
                if valid < k {
                    valid += 1;
                }
                if valid == k {
                    let rev_is_canon = rev < fwd;
                    f(
                        i + 1 - k,
                        if rev_is_canon { rev } else { fwd },
                        rev_is_canon,
                    );
                }
            }
            None => {
                fwd = 0;
                rev = 0;
                valid = 0;
            }
        }
    }
}

/// 序列上 m-mer 的 minimizer（m ≤ k）。`rightmost=true` 时同值取最右（rmm），
/// 否则取最左（lmm）。序列含非 ACGT 时返回 None（调用方按整段有效序列处理）。
pub fn minimizer(seq: &[u8], m: usize, rightmost: bool) -> Option<u64> {
    if seq.len() < m || m == 0 || m > MAX_K {
        return None;
    }
    let mask = mask(m);
    let mut cur = 0u64;
    let mut valid = 0usize;
    let mut best: Option<u64> = None;
    for &c in seq {
        let v = base_to_int(c)?;
        cur = ((cur << 2) | v as u64) & mask;
        if valid < m {
            valid += 1;
        }
        if valid == m {
            match best {
                None => best = Some(cur),
                Some(b) => {
                    let take = if rightmost { cur <= b } else { cur < b };
                    if take {
                        best = Some(cur);
                    }
                }
            }
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn encoding_roundtrip() {
        for s in [&b"ACGT"[..], b"AAAA", b"TTTT", b"GATTACA"] {
            let v = encode(s).unwrap();
            assert_eq!(decode(v, s.len()), s);
        }
    }

    #[test]
    fn revcomp_hand_vectors() {
        assert_eq!(
            revcomp(encode(b"ACGT").unwrap(), 4),
            encode(b"ACGT").unwrap()
        );
        assert_eq!(
            revcomp(encode(b"AAAA").unwrap(), 4),
            encode(b"TTTT").unwrap()
        );
        assert_eq!(
            revcomp(encode(b"GATTACA").unwrap(), 7),
            encode(b"TGTAATC").unwrap()
        );
        // 双取复原
        let v = encode(b"ACGTTGCA").unwrap();
        assert_eq!(revcomp(revcomp(v, 8), 8), v);
    }

    #[test]
    fn canonical_is_min_and_idempotent() {
        let v = encode(b"AAAAAAAA").unwrap();
        let c = canonical(v, 8);
        assert_eq!(c, v.min(revcomp(v, 8)));
        assert_eq!(canonical(c, 8), c);
        assert_eq!(canonical(revcomp(c, 8), 8), c);
    }

    #[test]
    fn for_each_kmer_matches_naive() {
        let seq = b"ACGTTGCANACGTTAGCTAGCATCG";
        let k = 5;
        let mut got = Vec::new();
        for_each_kmer(seq, k, |x| got.push(x));
        let mut want = Vec::new();
        for w in seq.windows(k) {
            if let Some(v) = encode(w) {
                want.push(canonical(v, k));
            }
        }
        assert_eq!(got, want);
    }

    #[test]
    fn minimizer_tie_rules() {
        // "ACGT" 的 2-mer: AC(1), CG(6), GT(11) → 最小 AC=1（左右一致）
        assert_eq!(minimizer(b"ACGT", 2, false), Some(encode(b"AC").unwrap()));
        assert_eq!(minimizer(b"ACGT", 2, true), Some(encode(b"AC").unwrap()));
        // 重复窗口: "AAAA" 的 2-mer 全为 AA → 左右都取 AA（值相同）
        assert_eq!(minimizer(b"AAAA", 2, false), Some(encode(b"AA").unwrap()));
        // 含 N → None
        assert_eq!(minimizer(b"ACNGT", 2, false), None);
    }
}
