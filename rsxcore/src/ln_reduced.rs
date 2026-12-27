// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! The natural logarithm of the exact statistics, from [`rgsafemath_core`].
//!
//! The two constants belong to the C interface. The header generator reads this crate
//! only, so they are written out here, and the assertions tie them to the library.

pub(crate) use rgsafemath_core::ln_certified;
#[cfg(test)]
pub(crate) use rgsafemath_core::ln_reduced;

/// Upper bound on the absolute error of `ln(m)` for `m` in `[1, 2)`. The largest
/// error found is 0.501 units in the last place, and below `ln(2)` such a unit is at
/// most `2^-53`.
pub const LN_POLY_ABS_BOUND: f64 = 6.0e-17;
/// `ln(2)` as an IEEE-754 binary64 bit pattern. Matches `f64::consts::LN_2`.
pub const LN2_BITS: u64 = 0x3fe6_2e42_fefa_39ef;

const _: () = assert!(std::f64::consts::LN_2.to_bits() == LN2_BITS);
const _: () = assert!(rgsafemath_core::LN2_HI.to_bits() == LN2_BITS);
const _: () =
    assert!(LN_POLY_ABS_BOUND > 0.501 * f64::EPSILON / 2.0 && LN_POLY_ABS_BOUND < 1.0e-15);
