// rustc -O -C target-cpu=native verify-separated-window-caps.rs -o /tmp/verify-separated-window-caps
const WIDTH: usize = 13;

#[derive(Clone, Copy)]
struct Window {
    occupied: u32,
    doubled: u32,
    short_overlaps: u128,
}

fn window(mut code: u32) -> ([u32; WIDTH], Window) {
    let mut digits = [0; WIDTH];
    let mut occupied = 0;
    let mut doubled = 0;
    for (position, digit) in digits.iter_mut().enumerate() {
        *digit = code % 3;
        code /= 3;
        occupied |= u32::from(*digit >= 1) << position;
        doubled |= u32::from(*digit == 2) << position;
    }
    let mut short_overlaps = 0;
    for lag in 1..WIDTH {
        let forced: u32 = digits
            .iter()
            .zip(&digits[lag..])
            .map(|(&left, &right)| (left + right).saturating_sub(2))
            .sum();
        short_overlaps |= u128::from(forced) << (8 * (lag - 1));
    }
    (
        digits,
        Window {
            occupied,
            doubled,
            short_overlaps,
        },
    )
}

fn cross_exceeds_four(first: Window, second: Window, offset: usize) -> bool {
    let occupied = second.occupied >> offset;
    let doubled = second.doubled >> offset;
    (first.occupied & occupied).count_ones()
        + (first.doubled & occupied).count_ones()
        + (first.occupied & doubled).count_ones()
        + (first.doubled & doubled).count_ones()
        > 4
}

fn cross_compatible(first: Window, second: Window) -> bool {
    !cross_exceeds_four(first, second, 0)
        && (1..WIDTH).all(|offset| {
            !cross_exceeds_four(first, second, offset) && !cross_exceeds_four(second, first, offset)
        })
}

fn main() {
    let mut guard = 0;
    let mut guarded_limits = 0;
    for lag in 1..WIDTH {
        let limit = 30 - 4 * lag.min(7);
        guard |= 128_u128 << (8 * (lag - 1));
        guarded_limits |= ((128 + limit) as u128) << (8 * (lag - 1));
    }
    // There are at most 12 contributing position pairs per window and lag.
    // Each contributes at most two, so the sum of two windows fits in a
    // byte and cannot borrow from the next byte in this guarded subtraction.
    let within_budget = |overlaps| (guarded_limits - overlaps) & guard == guard;

    let mut eleven = Vec::new();
    let mut eight = Vec::new();
    let mut nine = Vec::new();
    let mut nine_representatives = Vec::new();
    for code in 0..3_u32.pow(WIDTH as u32) {
        let (digits, word) = window(code);
        let mass: u32 = digits.iter().sum();
        if !matches!(mass, 8 | 9 | 11) || !within_budget(word.short_overlaps) {
            continue;
        }
        // Reflecting both windows preserves every shared budget and
        // interchanges the signed offsets of the cross coefficients.
        let representative = digits.iter().cmp(digits.iter().rev()).is_le();
        if mass == 11 {
            eleven.push(word);
        } else if mass == 9 {
            nine.push(word);
            if representative {
                nine_representatives.push(word);
            }
        } else if representative {
            eight.push(word);
        }
    }

    assert_eq!((eleven.len(), eight.len()), (116_565, 25_743));
    let mut compatible = 0;
    for &first in &eight {
        for &second in &eleven {
            if !within_budget(first.short_overlaps + second.short_overlaps)
                || !cross_compatible(first, second)
            {
                continue;
            }
            compatible += 1;
            println!(
                "compatible masks: eight=({}, {}) eleven=({}, {})",
                first.occupied, first.doubled, second.occupied, second.doubled
            );
        }
    }
    println!(
        "mass_eleven_words={} mass_eight_representatives={} pairs={} compatible={compatible}",
        eleven.len(),
        eight.len(),
        eleven.len() * eight.len()
    );
    assert_eq!(compatible, 0);

    assert_eq!((nine.len(), nine_representatives.len()), (81_283, 40_682));
    let compatible: usize = nine_representatives
        .iter()
        .map(|&first| {
            nine.iter()
                .filter(|&&second| cross_compatible(first, second))
                .count()
        })
        .sum();
    println!(
        "mass_nine_words={} mass_nine_representatives={} pairs={} compatible={compatible}",
        nine.len(),
        nine_representatives.len(),
        nine.len() * nine_representatives.len()
    );
    assert_eq!(compatible, 0);
}
