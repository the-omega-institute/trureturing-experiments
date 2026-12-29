use super::{MARGIN, WIDTH};

pub fn center_budget(
    far: i32,
    short_remaining: [i32; WIDTH],
    long_remaining: [i32; MARGIN],
) -> (i32, [i32; MARGIN]) {
    let mut capacity = std::array::from_fn(|index| (far - 1).min((2 * (MARGIN - index)) as i32));
    let mut total = 0;
    let mut separate_distances = [false; 2 * MARGIN + 1];
    for (index, weight) in capacity.iter_mut().enumerate() {
        let distance = WIDTH + index;
        let pairs = long_remaining[index];
        let ordinary = pairs * *weight;
        if distance >= MARGIN + 7 {
            let positions = (2 * MARGIN + 1 - distance) as i32;
            let extra = (distance - MARGIN..=distance / 2)
                .map(|p| {
                    let q = distance - p;
                    if p == q {
                        i32::from(short_remaining[p] == 2)
                    } else {
                        short_remaining[p] * short_remaining[q]
                    }
                })
                .sum::<i32>();
            let separate = pairs * positions + extra;
            if separate < ordinary {
                total += separate;
                separate_distances[distance] = true;
                // The separate bound already charges all exterior centers.
                *weight = 0;
                continue;
            }
        }
        total += ordinary;
    }

    for p in 10..=MARGIN {
        if short_remaining[p] == 2
            && separate_distances[2 * p]
            && (7..=MARGIN).any(|q| q != p && short_remaining[q] > 0 && separate_distances[p + q])
        {
            // With no doubled midpoint, its allowance of one is unused.
            // Otherwise its two p-edges use the entire p budget, and every
            // unequal type (p, q) can use only that center, with single
            // endpoints at distance p. It saves at least one unit there.
            // If both p and q claim this pair, both budgets are two and
            // its original allowance of four drops to at most two.
            total -= 1;
        }
    }
    (total, capacity)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn both_midpoint_types_can_charge_the_same_unequal_pair() {
        let mut short_remaining = [0; WIDTH];
        short_remaining[12] = 2;
        short_remaining[13] = 2;
        let (bound, capacity) = center_budget(7, short_remaining, [4; MARGIN]);
        assert_eq!(capacity[24 - WIDTH..], [0; 3]);
        // Distances 14–23 contribute 228. Distances 24–26 use 24 single
        // center copies and at most four extra copies.
        assert_eq!(bound, 256);
    }
}
