mod policy;

fn gcd(mut a: u32, mut b: u32) -> u32 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// Pascal's recurrence calculates the residues directly under the row's modulus.
/// Taking gcd with the modulus gives the same result as using the full C(n,j).
fn row_residues(n: u32, modulus: u32) -> Vec<u32> {
    let limit = (n / 2) as usize;
    let mut row = vec![0; limit + 1];
    row[0] = 1;
    for upper in 1..=n as usize {
        for j in (1..=limit.min(upper)).rev() {
            row[j] = (row[j] + row[j - 1]) % modulus;
        }
    }
    row
}

fn direct(limit: u32) -> u64 {
    let mut count = 0;
    for n in 8..=limit {
        let choose_three = n * (n - 1) * (n - 2) / 6;
        let row = row_residues(n, choose_three);
        for (j, &residue) in row.iter().enumerate().skip(4) {
            let common = gcd(choose_three, residue);
            assert!(common >> common.trailing_zeros() > 1, "n={n} j={j}");
            count += 1;
        }
    }
    count
}

fn smallest_prime_factors(limit: u32) -> Vec<u32> {
    let mut smallest: Vec<_> = (0..=limit).collect();
    for prime in 2..=limit.isqrt() {
        if smallest[prime as usize] == prime {
            for multiple in (prime * prime..=limit).step_by(prime as usize) {
                let entry = &mut smallest[multiple as usize];
                if *entry == multiple {
                    *entry = prime;
                }
            }
        }
    }
    smallest
}

/// Odd-prime support of n(n−1)(n−2)/6. Exactly one of the factors contains 3.
fn odd_factors_of_choose_three(n: u32, smallest: &[u32]) -> Vec<u32> {
    let mut factors = Vec::new();
    for value in [n, n - 1, n - 2] {
        let mut value = value >> value.trailing_zeros();
        if value.is_multiple_of(3) {
            value /= 3;
        }
        while value > 1 {
            let prime = smallest[value as usize];
            factors.push(prime);
            while value.is_multiple_of(prime) {
                value /= prime;
            }
        }
    }
    factors
}

fn canonical(n: u32) -> (u32, u32) {
    let mut m = 1 << n.trailing_zeros();
    if n.is_multiple_of(3) && !n.is_multiple_of(9) {
        m *= 3;
    }
    (m, n / m)
}

fn reduced(limit: u32) -> u64 {
    let smallest = smallest_prime_factors(limit);
    let mut count = 0;
    for n in 8..=limit {
        let (m, u) = canonical(n);
        if m == 1 {
            continue;
        }
        let primes = odd_factors_of_choose_three(n, &smallest);
        for t in 1..=m / 2 {
            let j = t * u;
            if j <= 3 {
                continue;
            }
            assert!(
                primes.iter().any(|&p| !policy::digit_fits(n, j, p)),
                "n={n} j={j} m={m} u={u} t={t}"
            );
            count += 1;
        }
    }
    count
}

fn main() {
    let direct_checked = direct(500);
    let reduced_candidates = reduced(2_000_000);
    assert_eq!(gcd(120, row_residues(10, 120)[5]), 12);
    println!("direct_checked={direct_checked} reduced_candidates={reduced_candidates}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lucas_matches_pascal_in_prime_bases() {
        for n in 2..=32 {
            for prime in [2, 3, 5, 7, 11] {
                let row = row_residues(n, prime);
                for (j, &residue) in row.iter().enumerate() {
                    assert_eq!(policy::digit_fits(n, j as u32, prime), residue != 0);
                }
            }
        }
    }

    #[test]
    fn factor_support_matches_exact_small_binomials() {
        let smallest = smallest_prime_factors(100);
        for n in 8..=100 {
            let primes = odd_factors_of_choose_three(n, &smallest);
            let mut product = n * (n - 1) * (n - 2) / 6;
            product >>= product.trailing_zeros();
            for prime in primes {
                assert!(prime > 2 && product.is_multiple_of(prime));
                while product.is_multiple_of(prime) {
                    product /= prime;
                }
            }
            assert_eq!(product, 1);
        }
    }
}
