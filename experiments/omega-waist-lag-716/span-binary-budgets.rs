use super::{binary_lower, binary_overlap, product, Span, WIDTH};

const RHS: u128 = 1 << 127;

struct Balance {
    terms: Vec<u128>,
    min: usize,
    max: usize,
}

fn possible_balances(balances: &[Balance], assigned: u128, ones: u128) -> bool {
    let mut choices = 0u128;
    let mut best = usize::MAX;
    for balance in balances {
        let mut minimum = 0usize;
        let mut unknown = 0usize;
        let mut support = 0u128;
        for &term in &balance.terms {
            let unassigned = term & !RHS & !assigned;
            if unassigned == 0 {
                minimum += ((term & (ones | RHS)).count_ones() % 2) as usize;
            } else {
                unknown += 1;
                support |= unassigned;
            }
        }
        if minimum > balance.max || minimum + unknown < balance.min {
            return false;
        }
        if (minimum < balance.min || minimum + unknown > balance.max) && unknown < best {
            best = unknown;
            choices = support;
        }
    }
    if choices == 0 {
        return true;
    }
    let next = choices & choices.wrapping_neg();
    possible_balances(balances, assigned | next, ones)
        || possible_balances(balances, assigned | next, ones | next)
}

pub(super) fn compatible_binary_spans(spans: &[Span]) -> bool {
    let mut offsets = [0; 4];
    let mut position = 0;
    for (i, span) in spans.iter().enumerate() {
        offsets[i] = position;
        position += span.length;
    }
    assert!(position < 127);
    let mut pivots = [0u128; 127];
    let mut equation = |coefficients: u128, rhs: bool| {
        let mut row = coefficients | if rhs { RHS } else { 0 };
        while row & !RHS != 0 {
            let pivot = row.trailing_zeros() as usize;
            if pivots[pivot] == 0 {
                pivots[pivot] = row;
                return true;
            }
            row ^= pivots[pivot];
        }
        row == 0
    };
    let singles = |word: Span| word.positive ^ word.doubled;
    // Swapping the two layers of one span leaves its internal counts and
    // every symmetric cross bound invariant.
    for (i, &span) in spans.iter().enumerate() {
        let bits = singles(span);
        if bits != 0 && !equation(1 << (offsets[i] + bits.trailing_zeros() as usize), false) {
            return false;
        }
    }
    // Each term is the exclusive-or of two single-site layer choices.
    // Doubled endpoints contribute fixed counts to both long-overlap totals.
    let mut balances = Vec::new();
    let pair_terms = |mut bits: u128, first: usize, second: usize| {
        let mut terms = Vec::new();
        while bits != 0 {
            let pos = bits.trailing_zeros() as usize;
            bits &= bits - 1;
            terms.push((1 << (first + pos)) ^ (1 << (second + pos)));
        }
        terms
    };
    for d in 1..WIDTH {
        let used: u32 = spans.iter().map(|&s| binary_lower(s, s, d)).sum();
        let cap = binary_overlap(d);
        if used > cap {
            return false;
        }
        let count = spans
            .iter()
            .map(|&s| (singles(s) & (singles(s) >> d)).count_ones())
            .sum::<u32>();
        if used + count <= cap {
            continue;
        }
        let mut terms = Vec::new();
        for (i, &s) in spans.iter().enumerate() {
            terms.extend(pair_terms(
                singles(s) & (singles(s) >> d),
                offsets[i],
                offsets[i] + d,
            ));
        }
        if used == cap {
            for term in terms {
                if !equation(term, true) {
                    return false;
                }
            }
        } else {
            balances.push(Balance {
                terms,
                min: (used + count - cap) as usize,
                max: count as usize,
            });
        }
    }
    let largest = spans.iter().map(|s| s.length).max().unwrap();
    for d in WIDTH..largest {
        let folded: u32 = spans.iter().map(|&s| product(s, s, d)).sum();
        if folded > 4 {
            return false;
        }
        if folded < 3 {
            continue;
        }
        let mut terms = Vec::new();
        for (i, &s) in spans.iter().enumerate() {
            if d >= s.length {
                continue;
            }
            terms.extend(pair_terms(
                singles(s) & (singles(s) >> d),
                offsets[i],
                offsets[i] + d,
            ));
        }
        let fixed = ((folded as usize) - terms.len()) / 2;
        let min = (folded as usize).saturating_sub(2 + fixed);
        let max = 2 - fixed;
        if min == max && !equation(terms.iter().fold(0, |xor, &term| xor ^ term), min % 2 == 1) {
            return false;
        }
        balances.push(Balance { terms, min, max });
    }
    for (i, &first) in spans.iter().enumerate() {
        for (j, &second) in spans.iter().enumerate() {
            if i == j {
                continue;
            }
            let start = usize::from(i > j);
            for d in start..second.length {
                let folded = product(first, second, d);
                if folded > 4 {
                    return false;
                }
                if folded < 3 {
                    continue;
                }
                let terms = pair_terms(
                    singles(first) & (singles(second) >> d),
                    offsets[i],
                    offsets[j] + d,
                );
                let fixed = ((folded as usize) - terms.len()) / 2;
                let min = (folded as usize).saturating_sub(2 + fixed);
                let max = 2 - fixed;
                if min == max
                    && !equation(terms.iter().fold(0, |xor, &term| xor ^ term), min % 2 == 1)
                {
                    return false;
                }
                balances.push(Balance { terms, min, max });
            }
        }
    }
    // Substitute the affine expression in the free signs for every sign.
    // The remaining inequalities are exact counts of parity terms.
    let mut expressions = [0u128; 127];
    for i in (0..position).rev() {
        let row = pivots[i];
        if row == 0 {
            expressions[i] = 1 << i;
        } else {
            let mut terms = (row & !RHS) ^ (1 << i);
            let mut expression = row & RHS;
            while terms != 0 {
                let index = terms.trailing_zeros() as usize;
                terms &= terms - 1;
                expression ^= expressions[index];
            }
            expressions[i] = expression;
        }
    }
    for balance in &mut balances {
        for pair in &mut balance.terms {
            *pair = expressions[pair.trailing_zeros() as usize]
                ^ expressions[(127 - pair.leading_zeros()) as usize];
        }
    }
    possible_balances(&balances, 0, 0)
}
