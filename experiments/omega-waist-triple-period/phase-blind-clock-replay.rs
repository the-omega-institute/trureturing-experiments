// Append this driver to the pinned calibration-replay.rs after renaming its main.

fn event_counts(directions: &[[i32; 4]], a: usize, b: usize) -> (usize, usize) {
    let size = directions.len();
    let mut mixed = 0;
    let mut midpoints = 0;
    for (i, &start) in directions.iter().enumerate() {
        let mixed_second = directions[(i + 2 * a + size - 1) % size];
        let mixed_third = directions[(i + 2 * b + size - 1) % size];
        if chiral_deficit(start, mixed_second) == 7
            && chiral_deficit(start, mixed_third) == 7
            && chiral_deficit(mixed_second, mixed_third) == 13
        {
            mixed += 1;
        }
        let second = directions[(i + 2 * a) % size];
        let third = directions[(i + 2 * b) % size];
        if chiral_deficit(start, second) == 8 && matches!(chiral_deficit(start, third), 0 | 8) {
            midpoints += 1;
        }
    }
    (mixed, midpoints)
}

fn observation_slices(directions: &[[i32; 4]], roots: &[i64], width: usize) -> Vec<Vec<i64>> {
    let size = directions.len();
    let period = roots.len();
    // Identify contributing starts by the local triple, independent of the index parity.
    let starts: Vec<_> = (0..size)
        .filter(|&i| {
            let before = directions[(i + size - 1) % size];
            let here = directions[i];
            let after = directions[(i + 1) % size];
            chiral_deficit(here, before) == 7
                && chiral_deficit(here, after) == 7
                && chiral_deficit(before, after) == 13
        })
        .collect();
    assert_eq!(starts.len(), 10);
    let reference = directions[(starts[0] + size - 1) % size];
    let masks: Vec<_> = (0..period)
        .map(|lag| {
            starts.iter().enumerate().fold(0u16, |mask, (bit, i)| {
                let endpoint = directions[(i + 2 * lag + size - 1) % size];
                let deficit = chiral_deficit(endpoint, reference);
                assert!(matches!(deficit, 0 | 13));
                mask | (u16::from(deficit == 13) << bit)
            })
        })
        .collect();
    let mut projections = vec![Vec::with_capacity(period); width];
    let mut row = vec![0; width];
    for &first in &masks {
        row.fill(0);
        for (b, &second) in masks.iter().enumerate() {
            let count = starts.len() as i64 - 2 * i64::from((first ^ second).count_ones());
            for (column, value) in row.iter_mut().enumerate() {
                *value += count * roots[((column + 1) * b) % period];
            }
        }
        for (column, &value) in projections.iter_mut().zip(&row) {
            column.push(value.rem_euclid(CLOCK_FIELD));
        }
    }
    projections
        .iter()
        .map(|column| clock_transform(column, roots))
        .collect()
}

fn decode_midpoint_bits(
    signs: &[i64],
    mut count: impl FnMut(usize, usize) -> usize,
) -> (Vec<Option<bool>>, usize) {
    let period = signs.len();
    let half = period / 2;
    let support: Vec<_> = (0..period)
        .filter(|&i| signs[i] != signs[(i + 1) % period])
        .collect();
    let inside: BTreeSet<_> = support.iter().copied().collect();
    let mut coordinate = vec![None; period];
    let mut components = 0;
    for &i in &support {
        if coordinate[i].is_some() {
            continue;
        }
        let partner = (i + half) % period;
        // The first component fixes global label exchange.
        let variable = if components == 0 {
            0
        } else {
            1 << (components - 1)
        };
        coordinate[i] = Some((variable, false));
        if inside.contains(&partner) {
            coordinate[partner] = Some((variable, true));
        }
        components += 1;
    }
    assert_eq!(components, 7);
    let mut pivots = [0u16; 6];
    let mut selected = Vec::new();
    let differences: BTreeSet<_> = support
        .iter()
        .flat_map(|&i| support.iter().map(move |&j| (j + period - i) % period))
        .collect();
    'queries: for a in differences {
        for b in 0..period {
            let mut coefficients = 0u16;
            let mut constant = false;
            for &i in &support {
                let j = (i + a) % period;
                if let Some((right, right_sign)) = coordinate[j] {
                    if coordinate[(i + b) % period].is_some() {
                        let (left, left_sign) = coordinate[i].unwrap();
                        coefficients ^= left ^ right;
                        constant ^= left_sign ^ right_sign;
                    }
                }
            }
            let mut reduced = coefficients;
            while reduced != 0 {
                let pivot = reduced.trailing_zeros() as usize;
                if pivots[pivot] == 0 {
                    pivots[pivot] = reduced;
                    selected.push((a, b, coefficients, constant));
                    if selected.len() == 6 {
                        break 'queries;
                    }
                    break;
                }
                reduced ^= pivots[pivot];
            }
        }
    }
    assert_eq!(selected.len(), 6);
    let equations: Vec<_> = selected
        .iter()
        .map(|&(a, b, coefficients, constant)| (coefficients, (count(a, b) % 2 == 1) ^ constant))
        .collect();
    let answers: Vec<u16> = (0..64)
        .filter(|&values| {
            equations.iter().all(|&(coefficients, target)| {
                ((values & coefficients).count_ones() % 2 == 1) == target
            })
        })
        .collect();
    assert_eq!(answers.len(), 1);
    let bits = coordinate
        .into_iter()
        .map(|entry| entry.map(|(variable, constant)| (answers[0] & variable != 0) ^ constant))
        .collect();
    (bits, selected.len())
}

fn recover_spacing(lower: i128, scaled_mean: impl Fn(i128, i128) -> i128) -> (i128, i128) {
    // The observation supplies mean values scaled by a common factor and the lag denominator.
    let initial_mean = scaled_mean(lower, 1);
    assert!(initial_mean > 0);
    let mut time = 2 * lower;
    let defect = loop {
        let defect = initial_mean * time - lower * scaled_mean(time, 1);
        if defect > 0 {
            break defect;
        }
        time *= 2;
    };
    let denominator = 4 * initial_mean;
    let next = time * denominator - defect;
    let next_defect = initial_mean * next - lower * scaled_mean(next, denominator);
    // Recover the break from the line through the two scaled positive defects.
    let slope_numerator = defect * denominator - next_defect;
    (time * slope_numerator - defect * defect, slope_numerator)
}

fn validate_observation(
    directions: &[[i32; 4]],
    width: usize,
    tick: i128,
    expected_period_mean_excess: i64,
) {
    let size = directions.len();
    let period = (1..=size)
        .find(|&lag| {
            (0..size).all(|i| chiral_deficit(directions[i], directions[(i + lag) % size]) == 0)
        })
        .unwrap()
        / 2;
    assert_eq!(2 * period, size);
    let mean_numerator = |lag| {
        (0..size)
            .map(|i| chiral_deficit(directions[i], directions[(i + lag) % size]))
            .sum::<usize>()
    };
    assert_eq!(mean_numerator(1), 140);
    assert_eq!(2 * mean_numerator(1) - mean_numerator(2), 10);
    // A common least period would give a one-step invariant of 13*j/7.
    assert_ne!((mean_numerator(1) / 2) % 13, 0);
    assert_eq!(mean_numerator(1).abs_diff(2 * 13 * 5), 10);
    let mut occupancies = BTreeMap::new();
    for &direction in directions {
        *occupancies.entry(direction).or_insert(0i64) += 1;
    }
    let mut pair_numerator = 0;
    for (&first, &first_count) in &occupancies {
        for (&second, &second_count) in &occupancies {
            pair_numerator += first_count * second_count * chiral_deficit(first, second) as i64;
        }
    }
    // The common denominator for comparison with the one-step ceiling is 28*N*N.
    assert_eq!(
        2 * pair_numerator - 13 * (size as i64).pow(2),
        expected_period_mean_excess
    );
    let sample = |numerator, denominator| {
        let cell_width = tick * denominator;
        let lag = usize::try_from(numerator / cell_width).unwrap();
        let offset = numerator % cell_width;
        (cell_width - offset) * mean_numerator(lag) as i128
            + offset * mean_numerator(lag + 1) as i128
    };
    for lower in [1, 7, tick] {
        let (numerator, denominator) = recover_spacing(lower, sample);
        assert!(denominator > 0);
        assert_eq!(numerator, tick * denominator);
    }
    let roots: Vec<_> = (0..period).map(|k| clock_power(CLOCK_ROOT, k)).collect();
    let slices = observation_slices(directions, &roots, width);
    let signs = recover_clock_endpoints(&slices, &roots);
    let (bits, reads) = decode_midpoint_bits(&signs, |a, b| event_counts(directions, a, b).1);
    let shift = (0..size)
        .find(|&offset| {
            directions[offset][0] == 0
                && (0..period).all(|i| {
                    (signs[i] == signs[0])
                        == (directions[(2 * i + offset) % size] == directions[offset])
                        && directions[(2 * i + offset) % size][0] == 0
                })
        })
        .unwrap();
    let anchor = bits.iter().position(Option::is_some).unwrap();
    let reference = directions[(2 * anchor + shift + 1) % size];
    for (index, &resolved) in bits.iter().enumerate() {
        let state = directions[(2 * index + shift + 1) % size];
        assert_eq!(resolved, (state[0] != 0).then_some(state != reference));
    }
    assert_eq!(reads, 6);
    for a in [0, 1, 17, 335, 1458, 2915] {
        for b in [0, 1, 32, 351, 1458, 2915] {
            let crossings: Vec<_> = bits
                .iter()
                .enumerate()
                .filter_map(|(i, mark)| mark.map(|_| i))
                .collect();
            let mixed = crossings
                .iter()
                .filter(|&&i| signs[(i + a) % period] != signs[(i + b) % period])
                .count();
            let (read_mixed, read_midpoints) = event_counts(directions, a, b);
            assert_eq!(read_mixed, mixed);
            let midpoints = crossings
                .iter()
                .filter(|&&i| {
                    let y = bits[(i + a) % period];
                    y.is_some() && y != bits[i] && bits[(i + b) % period].is_some()
                })
                .count();
            assert_eq!(read_midpoints, midpoints);
        }
    }
}

fn main() {
    let half = 1458;
    let standard = [
        (false, false),
        (true, true),
        (true, false),
        (false, true),
        (false, false),
        (true, false),
        (false, true),
    ];
    let odd = [
        (false, false),
        (true, true),
        (false, false),
        (true, true),
        (true, false),
        (false, false),
        (true, false),
    ];
    let cases = [
        (
            standard,
            [32, 32, 335, 351, 22, 351, 335],
            &[half + 31][..],
            1372,
            true,
            3,
        ),
        (
            odd,
            [18, 18, 19, 18, 496, 14, 875],
            &[half + 17, half + 35, half + 54][..],
            1371,
            false,
            4,
        ),
        (
            standard,
            [17, 18, 497, 4, 51, 300, 571],
            &[half + 16][..],
            1372,
            true,
            5,
        ),
    ];
    for ((table, widths, orders, count, equal_phases, width), (tick, excess)) in cases
        .into_iter()
        .zip([(64, 15236), (90, 69108), (127, -404092)])
    {
        let mut bits = Vec::new();
        for side in 0..2 {
            for ((left, right), count) in table.into_iter().zip(widths) {
                bits.extend(std::iter::repeat_n(
                    if side == 0 { left } else { right },
                    count,
                ));
            }
        }
        let mut directions = verify_chiral_return_clock(&bits, orders, 5, count, equal_phases);
        validate_observation(&directions, width, tick, excess);
        directions.rotate_left(1);
        validate_observation(&directions, width, tick, excess);
        println!(
            "Recovered the clock at either starting phase using {width} endpoint slices and six midpoint parities"
        );
    }
}
