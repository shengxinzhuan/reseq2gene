//! 双 Bloom「seen-once → seen-twice」门控（BloomGate）。
//!
//! 用途：单遍计数时，错误单例（通常占 distinct 的 60–80%）根本不进精确表，
//! 表只收 ≥3 次确认的 k-mer（值=3 起步，后续命中 +1）。这使计数表从
//! 「全部 distinct」缩小到「solid 级别」，峰值内存随错误率下降而下降。
//!
//! 状态机（`gate`）：
//! - A 未命中 → 置 A 的 k 位，返回 `First`（第 1 次见到，不计数）
//! - A 命中、B 未命中 → 置 B 的 k 位，返回 `Second`（≥2 次，仍不计数）
//! - A、B 都命中 → 返回 `Promote`（≥3 次，进精确表，初值 3）
//!
//! 误判后果分析（两个独立过滤器，各自假阳率 q≈目标 fp）：
//! - 真单例：A 误判至多让它置 B 位，永不进表 → 无影响；
//! - 真 count=2：A@occ1 误判 × B 命中 → 假 Promote（初值 3）。概率 ≈ q²，
//!   是**唯一新增的 solid**；q=0.01 时 ≈1e-4 × #(c=2)。
//! - 真 c≥3：正常路径计数**精确**；仅当 occ1 双过滤器同时误判时提前进表
//!   （初值 3 而非真值+后续），最终计数可能 = 真值 +1（概率 ≈ q²）。
//!   计数只影响覆盖度报头与 λ 精修（峰由 3.7 亿精确键主导，不漂移）。
//!
//! 因此门控路径与全量精确表在 **solid 集合** 上至多相差 q² 比例的键，
//! 且这些键是随机错误 k-mer，绝大多数会被 tip 清理删除。该路径作为
//! 内存受限时的近似模式提供（`--count-backend sketch` / --max-mem 逼出），
//! 不是默认路径。

/// 门控返回的三态。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Gate {
    First,
    Second,
    Promote,
}

/// 标准 k 重哈希双 Bloom 过滤器（double hashing 模拟 k 个独立哈希）。
/// 位数组按 worker 私有（分片广播结构下每个 worker 只门控自己的键集），
/// 无需原子操作。
pub struct BloomGate {
    a: Vec<u64>,
    b: Vec<u64>,
    mask: usize,
    k: u32,
}

impl BloomGate {
    /// `keys_hint` 为要覆盖的期望 distinct 键数；`fp` 为**总**假阳率目标
    /// （真 count-2 键被误进表的概率 ≈ fp）。两个过滤器各按 q=√fp 配置，
    /// 容量取 m = n·(-1.44·log2 q)，k = round(m/n·ln2)（向上取 2 的幂位数组）。
    pub fn new(keys_hint: usize, fp: f64) -> Self {
        // 双过滤器串联：总 fp ≈ q² → q = √fp
        let fp = fp.clamp(1e-6, 0.1).sqrt();
        let fp = fp.max(1e-4);
        let bits_per_item = (core::f64::consts::LOG2_E * -fp.log2()).max(4.0);
        let bits = (keys_hint as f64 * bits_per_item) as usize;
        let bits = bits.next_power_of_two().max(1 << 16);
        let k = ((bits as f64 / keys_hint.max(1) as f64) * core::f64::consts::LN_2)
            .round() as u32;
        Self {
            a: vec![0; bits / 64],
            b: vec![0; bits / 64],
            mask: bits - 1,
            k: k.clamp(2, 12),
        }
    }

    /// 单遍门控状态机：对 key 的一次出现推进并给出是否进表。
    #[inline]
    pub fn gate(&mut self, key: u64) -> Gate {
        if !Self::probe(&self.a, self.mask, self.k, key) {
            Self::insert(&mut self.a, self.mask, self.k, key);
            Gate::First
        } else if !Self::probe(&self.b, self.mask, self.k, key) {
            Self::insert(&mut self.b, self.mask, self.k, key);
            Gate::Second
        } else {
            Gate::Promote
        }
    }

    #[inline]
    fn loc(mask: usize, h1: u64, h2: u64, j: u32) -> (usize, u64) {
        let bit = (h1.wrapping_add((j as u64).wrapping_mul(h2)) as usize) & mask;
        (bit >> 6, 1u64 << (bit & 63))
    }

    #[inline]
    fn probe(f: &[u64], mask: usize, k: u32, key: u64) -> bool {
        let h = mix64(key);
        let h1 = h;
        let h2 = (mix64(key ^ 0x9E37_79B9_7F4A_7C15) >> 1) | 1;
        for j in 0..k {
            let (w, m) = Self::loc(mask, h1, h2, j);
            if f[w] & m == 0 {
                return false;
            }
        }
        true
    }

    #[inline]
    fn insert(f: &mut [u64], mask: usize, k: u32, key: u64) {
        let h = mix64(key);
        let h1 = h;
        let h2 = (mix64(key ^ 0x9E37_79B9_7F4A_7C15) >> 1) | 1;
        for j in 0..k {
            let (w, m) = Self::loc(mask, h1, h2, j);
            f[w] |= m;
        }
    }
}

#[inline]
fn mix64(x: u64) -> u64 {
    // splitmix64 finalizer
    let mut z = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn singleton_never_promotes_at_low_fill() {
        let mut g = BloomGate::new(100_000, 0.01);
        for i in 0..20_000u64 {
            // 低填充下单例只允许 First（个别位被别的键置起→至多 Second）
            let r = g.gate(i.wrapping_mul(0x100000001B3));
            assert!(r == Gate::First || r == Gate::Second, "{r:?}");
        }
    }

    #[test]
    fn occurrence_track_is_exact() {
        let mut g = BloomGate::new(1 << 16, 0.01);
        assert_eq!(g.gate(42), Gate::First);
        assert_eq!(g.gate(42), Gate::Second);
        assert_eq!(g.gate(42), Gate::Promote);
        assert_eq!(g.gate(42), Gate::Promote);
    }

    #[test]
    fn promote_rate_matches_occurrence_ge3() {
        // 组 0 出现 1 次、组 1 出现 2 次、组 2 出现 4 次。
        // Promote 事件理论数：组 0/1 ≈ 0（双过滤器同时误判才有），
        // 组 2 = (4-2)×500 = 1000（首现双误判可少量扰动）。
        let mut g = BloomGate::new(60_000, 0.01);
        let mut promoted = [0u32; 3];
        let groups = [(0u64, 1500u64, 1u32), (100000, 1000u64, 2u32), (200000, 500u64, 4u32)];
        for (grp, (base, n, reps)) in groups.iter().enumerate() {
            for _rep in 0..*reps {
                for i in 0..*n {
                    if g.gate(base + i) == Gate::Promote {
                        promoted[grp] += 1;
                    }
                }
            }
        }
        assert!(promoted[0] <= 3, "真单例几乎不进表: {}", promoted[0]);
        assert!(promoted[1] <= 3, "真二次几乎不进表: {}", promoted[1]);
        assert!(promoted[2] >= 900, "真四次应进表 ≈1000: {}", promoted[2]);
    }

    #[test]
    fn measured_first_fp_near_target() {
        // 满负载（keys=hint）下首过滤器占用 ≈ q=√fp=0.1，误判率应 ≈ q
        let mut g = BloomGate::new(200_000, 0.01);
        let mut fp = 0usize;
        for i in 0..200_000u64 {
            if g.gate(i.wrapping_mul(0x100000001B3)) != Gate::First {
                fp += 1;
            }
        }
        eprintln!("first-pass fp rate = {}/200000", fp);
        assert!(fp < 200_000 * 30 / 100, "fp 过高: {fp}");
    }
}
