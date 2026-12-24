// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! Arithmetic modulo a small prime.

use crate::types::CoefficientT;

/// `a * b` modulo `p`, computed in 32 bits: from p = 191 on the product
/// overflows an i16.
#[inline(always)]
pub fn mul_mod(a: CoefficientT, b: CoefficientT, p: CoefficientT) -> CoefficientT {
    (a as u32 * b as u32 % p as u32) as CoefficientT
}

/// The largest prime whose residues fit the 8 bits of a packed entry.
const MAX_MODULUS: i32 = 251;

/// The coefficients must form a field.
pub fn checked_modulus(modulus: i32) -> Result<CoefficientT, String> {
    if modulus > MAX_MODULUS {
        Err(format!(
            "Modulus must be a prime between 2 and {MAX_MODULUS}, got {modulus}"
        ))
    } else if modulus < 2 {
        Err(format!("Modulus must be >= 2, got {modulus}"))
    } else if (2..modulus).any(|i| modulus % i == 0) {
        Err(format!(
            "Modulus must be prime for correct computation, got {modulus}"
        ))
    } else {
        Ok(modulus as CoefficientT)
    }
}

/// The inverse of every residue modulo the prime `m`; the entry of 0 means
/// nothing.
pub fn multiplicative_inverse_vector(m: CoefficientT) -> Vec<CoefficientT> {
    let mut inverse = vec![0; m as usize];
    inverse[1] = 1;
    for a in 2..m {
        // the product fits an i16: it is at most 250 * 125
        inverse[a as usize] = m - (inverse[(m % a) as usize] * (m / a)) % m;
    }
    inverse
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_residue_times_its_inverse_is_one() {
        let mut primes = 0;
        for m in -3..=260 {
            if let Ok(m) = checked_modulus(m) {
                let inverse = multiplicative_inverse_vector(m);
                for a in 1..m {
                    assert_eq!(mul_mod(a, inverse[a as usize], m), 1, "{a} mod {m}");
                }
                primes += 1;
            }
        }
        assert_eq!(primes, 54, "primes up to 251");
    }
}
