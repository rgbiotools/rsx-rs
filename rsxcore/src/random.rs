// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Random tags and reads for tests, the same on every machine.

use rgsafemath_core::ln_certified;

/// Generator with a fixed start (SplitMix64).
pub(crate) struct Random(u64);

impl Random {
    pub(crate) fn new(start: u64) -> Self {
        Random(start)
    }

    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Whole number below `n`.
    pub(crate) fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    /// Exponential variate with the mean 1.
    fn exponential(&mut self) -> f64 {
        // 53 random bits, never zero.
        let uniform = ((self.next() >> 11) as f64 + 0.5) / (1u64 << 53) as f64;
        -ln_certified(uniform)
    }

    /// Gamma variate with a whole number as its shape, and that number as mean.
    pub(crate) fn gamma(&mut self, shape: u32) -> f64 {
        (0..shape).map(|_| self.exponential()).sum()
    }

    /// Poisson variate: events at exponential distances before `mean`.
    pub(crate) fn poisson(&mut self, mean: f64) -> u32 {
        let mut events = 0;
        let mut at = self.exponential();
        while at < mean {
            events += 1;
            at += self.exponential();
        }
        events
    }

    /// Sequence of `length` letters.
    pub(crate) fn tag(&mut self, length: usize, letters: &[u8]) -> Vec<u8> {
        (0..length)
            .map(|_| letters[self.below(letters.len())])
            .collect()
    }

    /// Replace `n` different bases.
    pub(crate) fn substitute(&mut self, tag: &mut [u8], n: usize) {
        let mut places: Vec<usize> = (0..tag.len()).collect();
        for k in 0..n {
            let other = k + self.below(places.len() - k);
            places.swap(k, other);
            let at = places[k];
            let old = tag[at];
            while tag[at] == old {
                tag[at] = b"ACGT"[self.below(4)];
            }
        }
    }
}
