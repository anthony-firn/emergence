//! One seeded pseudo-random generator for every statistical-mechanics model.
//!
//! xoshiro256** (Blackman and Vigna, "Scrambled linear pseudorandom number
//! generators", ACM Trans. Math. Softw. 47, 36 (2021); public-domain
//! reference code at <https://prng.di.unimi.it/>), seeded through SplitMix64
//! as its authors recommend. It is not cryptographic. It exists so that every
//! run is reproducible from a seed without a dependency, and so that the
//! magnetism, granular and md crates can later share one generator instead
//! of three.

/// SplitMix64 step (Steele, Lea and Flood 2014), used for seeding.
#[inline]
fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    mix64(*state)
}

/// SplitMix64's output function: a bijection on 64-bit words.
#[inline]
fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Seedable xoshiro256** generator.
#[derive(Clone, Debug)]
pub struct Rng {
    s: [u64; 4],
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        let mut sm = seed;
        let s = [splitmix64(&mut sm), splitmix64(&mut sm), splitmix64(&mut sm), splitmix64(&mut sm)];
        Self { s }
    }

    /// Stream `k` of a run seeded with `seed`. Distinct `k` give distinct
    /// SplitMix64 seeds (the mixing function is a bijection), so the streams
    /// are as independent as separately seeded generators; their seeding
    /// sequences overlap only if two seeds differ by 1 to 3 SplitMix64
    /// increments, a chance of about 2^-61 per pair.
    pub fn stream(seed: u64, k: u64) -> Self {
        Self::new(seed ^ mix64(k.wrapping_add(0x632B_E59B_D9B4_E019)))
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        let s = &mut self.s;
        let result = s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        result
    }

    /// Uniform in `[0, 1)` with 53 random bits.
    #[inline]
    pub fn uniform(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    /// Uniform integer in `0..n` by Lemire's multiply-shift. Its bias is at
    /// most `n / 2^64` (below 1e-12 for every size used here).
    #[inline]
    pub fn below(&mut self, n: u64) -> u64 {
        ((self.next_u64() as u128 * n as u128) >> 64) as u64
    }

    /// `true` with probability `p`.
    #[inline]
    pub fn bernoulli(&mut self, p: f64) -> bool {
        self.uniform() < p
    }

    /// Fisher-Yates shuffle.
    pub fn shuffle<T>(&mut self, v: &mut [T]) {
        for i in (1..v.len()).rev() {
            let j = self.below(i as u64 + 1) as usize;
            v.swap(i, j);
        }
    }
}
