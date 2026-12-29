// Bound the lag-715 near total with one fixed fourteen-site maximum window.
const WIDTH: usize = 14;
const RADIUS: usize = WIDTH - 1;
const BLOCK_LENGTH: usize = WIDTH + 2 * RADIUS;
const TOTAL_MASS: u32 = 58;
const REQUIRED_NEAR: i32 = 556;

const MARGIN: usize = RADIUS;
mod joined_windows;
mod short_leg_budget {
    include!("short-leg-budget.rs");
}

#[derive(Clone, Copy, Default, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Word {
    occupied: u64,
    doubled: u64,
}

impl Word {
    fn mass(self) -> u32 {
        self.occupied.count_ones() + self.doubled.count_ones()
    }

    fn reverse(self, length: usize) -> Self {
        Self {
            occupied: self.occupied.reverse_bits() >> (64 - length),
            doubled: self.doubled.reverse_bits() >> (64 - length),
        }
    }

    fn digit(self, at: usize) -> i32 {
        ((self.occupied >> at) & 1) as i32 + ((self.doubled >> at) & 1) as i32
    }

    fn append(self, at: usize, digit: u64) -> Self {
        Self {
            occupied: self.occupied | (u64::from(digit != 0) << at),
            doubled: self.doubled | (u64::from(digit == 2) << at),
        }
    }

    fn forced(self, lag: usize) -> u32 {
        (self.occupied & (self.doubled >> lag)).count_ones()
            + (self.doubled & (self.occupied >> lag)).count_ones()
    }

    fn product(self, lag: usize) -> u32 {
        self.forced(lag)
            + (self.occupied & (self.occupied >> lag)).count_ones()
            + (self.doubled & (self.doubled >> lag)).count_ones()
    }

    fn cross(self, other: Self, shift: i32) -> u32 {
        let (left, right) = if shift >= 0 {
            (
                self,
                Self {
                    occupied: other.occupied << shift,
                    doubled: other.doubled << shift,
                },
            )
        } else {
            (
                Self {
                    occupied: self.occupied << -shift,
                    doubled: self.doubled << -shift,
                },
                other,
            )
        };
        (left.occupied & right.occupied).count_ones()
            + (left.occupied & right.doubled).count_ones()
            + (left.doubled & right.occupied).count_ones()
            + (left.doubled & right.doubled).count_ones()
    }

    fn valid(self, length: usize, maximum_mass: u32) -> bool {
        let mask = (1 << WIDTH) - 1;
        (1..WIDTH).all(|lag| self.forced(lag) <= binary_budget(lag))
            && (WIDTH..length).all(|lag| self.product(lag) <= 4)
            && (0..=length - WIDTH).all(|start| {
                ((self.occupied >> start) & mask).count_ones()
                    + ((self.doubled >> start) & mask).count_ones()
                    <= maximum_mass
            })
    }
}

fn binary_budget(lag: usize) -> u32 {
    30 - 4 * lag.min(7) as u32
}

fn find_binary_lift(word: Word, length: usize, mut accept: impl FnMut([u64; 2]) -> bool) -> bool {
    let singles = word.occupied ^ word.doubled;
    let sites: Vec<_> = (0..length).filter(|&i| (singles >> i) & 1 != 0).collect();
    let mut same: [u32; 64] = std::array::from_fn(|lag| word.forced(lag));
    let mut opposite = same;
    if (1..length).any(|lag| same[lag] > binary_budget(lag)) {
        return false;
    }
    let mut rows = [(0_u64, false); 64];
    for lag in WIDTH..length {
        if word.product(lag) != 4 {
            continue;
        }
        let pairs = singles & (singles >> lag);
        let mut row = pairs ^ (pairs << lag);
        let mut rhs = opposite[lag] % 2 != 0;
        while row != 0 {
            let pivot = (u64::BITS - 1 - row.leading_zeros()) as usize;
            let (earlier, value) = rows[pivot];
            if earlier == 0 {
                rows[pivot] = (row, rhs);
                break;
            }
            row ^= earlier;
            rhs ^= value;
        }
        if row == 0 && rhs {
            return false;
        }
    }

    fn visit(
        sites: &[usize],
        count: usize,
        assigned: u64,
        rows: &[(u64, bool); 64],
        same: &mut [u32; 64],
        opposite: &mut [u32; 64],
        accept: &mut impl FnMut(u64) -> bool,
    ) -> bool {
        if count == sites.len() {
            return accept(assigned);
        }
        let site = sites[count];
        let (row, rhs) = rows[site];
        let forced = rhs ^ ((row & assigned).count_ones() % 2 != 0);
        let values = if row != 0 {
            std::slice::from_ref(&forced)
        } else if count == 0 {
            &[false][..]
        } else {
            &[false, true][..]
        };
        for &bit in values {
            let mut valid = true;
            for &prior in &sites[..count] {
                let lag = site - prior;
                if bit == ((assigned >> prior) & 1 != 0) {
                    same[lag] += 1;
                    valid &= same[lag] <= binary_budget(lag);
                } else {
                    opposite[lag] += 1;
                    valid &= lag < WIDTH || opposite[lag] <= 2;
                }
            }
            if valid
                && visit(
                    sites,
                    count + 1,
                    assigned | (u64::from(bit) << site),
                    rows,
                    same,
                    opposite,
                    accept,
                )
            {
                return true;
            }
            for &prior in &sites[..count] {
                let lag = site - prior;
                if bit == ((assigned >> prior) & 1 != 0) {
                    same[lag] -= 1;
                } else {
                    opposite[lag] -= 1;
                }
            }
        }
        false
    }
    visit(
        &sites,
        0,
        0,
        &rows,
        &mut same,
        &mut opposite,
        &mut |assigned| accept([word.doubled | assigned, word.doubled | (singles ^ assigned)]),
    )
}

fn has_binary_lift(word: Word, length: usize) -> bool {
    find_binary_lift(word, length, |_| true)
}

fn extensions(
    word: Word,
    length: usize,
    end: usize,
    maximum_mass: u32,
    remaining: u32,
    emit: &mut impl FnMut(Word),
) {
    if length == end {
        emit(word);
        return;
    }
    for digit in 0..=remaining.min(2) {
        let extended = word.append(length, u64::from(digit));
        if digit == 0 || extended.valid(length + 1, maximum_mass) {
            extensions(
                extended,
                length + 1,
                end,
                maximum_mass,
                remaining - digit,
                emit,
            );
        }
    }
}

fn far_words(mass: u32) -> Vec<Word> {
    fn visit(word: Word, length: usize, remaining: u32, words: &mut Vec<Word>) {
        if remaining > 2 * (WIDTH - length) as u32 {
            return;
        }
        if remaining == 0 {
            words.push(word);
            return;
        }
        for digit in 0..=remaining.min(2) {
            visit(
                word.append(length, digit as u64),
                length + 1,
                remaining - digit,
                words,
            );
        }
    }
    let mut words = Vec::new();
    visit(Word::default(), 0, mass, &mut words);
    words
}

fn separated_from_block(block: Word, word: Word) -> bool {
    (1..WIDTH).all(|lag| block.forced(lag) + word.forced(lag) <= binary_budget(lag))
        && (-(RADIUS as i32)..BLOCK_LENGTH as i32).all(|shift| block.cross(word, shift) <= 4)
}

fn separated_cross(inside: [u64; 2], outside: [u64; 2], inside_length: usize) -> bool {
    (-(RADIUS as i32)..inside_length as i32).all(|shift| {
        let [a, b] = inside.map(|layer| if shift < 0 { layer << -shift } else { layer });
        let [c, d] = outside.map(|layer| if shift >= 0 { layer << shift } else { layer });
        (a & c).count_ones() + (b & d).count_ones() <= 2
            && (a & d).count_ones() + (b & c).count_ones() <= 2
    })
}

fn same_layer(layers: [u64; 2], lag: usize) -> u32 {
    (layers[0] & (layers[0] >> lag)).count_ones() + (layers[1] & (layers[1] >> lag)).count_ones()
}

fn can_place_near(inside: [u64; 2], outside: [u64; 2]) -> bool {
    let span = (u64::BITS - (outside[0] | outside[1]).leading_zeros()) as usize;
    let fits = |left: [u64; 2], right: [u64; 2], shift: usize, length: usize| {
        let [a, b] = std::array::from_fn(|i| u128::from(left[i]) | (u128::from(right[i]) << shift));
        (1..length).all(|lag| {
            (a & (a >> lag)).count_ones() + (b & (b >> lag)).count_ones() <= binary_budget(lag)
                && (lag < WIDTH
                    || (a & (b >> lag)).count_ones() + (b & (a >> lag)).count_ones() <= 2)
        })
    };
    (0..RADIUS).any(|gap| {
        let length = BLOCK_LENGTH + gap + span;
        [outside, [outside[1], outside[0]]].into_iter().any(|lift| {
            fits(inside, lift, BLOCK_LENGTH + gap, length) || fits(lift, inside, span + gap, length)
        })
    })
}

fn actual_exterior_shapes(block_lifts: &[[u64; 2]], words: &[Word]) -> Vec<Word> {
    let anchor_mask = (1 << WIDTH) - 1;
    words
        .iter()
        .copied()
        .filter(|&word| {
            find_binary_lift(word, WIDTH, |outside| {
                block_lifts.iter().copied().any(|inside| {
                    let anchor_layers = inside.map(|layer| (layer >> RADIUS) & anchor_mask);
                    (1..WIDTH).all(|lag| {
                        same_layer(inside, lag) + same_layer(outside, lag) <= binary_budget(lag)
                    }) && separated_cross(anchor_layers, outside, WIDTH)
                        && (separated_cross(inside, outside, BLOCK_LENGTH)
                            || can_place_near(inside, outside))
                })
            })
        })
        .collect()
}

// A long pair with five common centers would fill both endpoint
// windows to mass six. Align the left shape at its first occupied
// site and the right shape at its last occupied site.
fn can_have_centers(shapes: &[Word], required: i32) -> bool {
    (1..=RADIUS).any(|shift| {
        let shared = (1 << (WIDTH - shift)) - 1;
        shapes.iter().any(|&left| {
            let mass: i32 = (shift..WIDTH).map(|j| left.digit(j)).sum();
            mass >= required
                && shapes.iter().any(|&right| {
                    let padding = right.occupied.leading_zeros() as usize - (64 - WIDTH);
                    (left.occupied >> shift) == ((right.occupied << padding) & shared)
                        && (left.doubled >> shift) == ((right.doubled << padding) & shared)
                })
        })
    })
}

// Every signed alignment is at a long lag if the compact starts
// differ by at least 27 along the exterior line.
fn all_pairs_localized(shapes: &[Word]) -> bool {
    shapes.iter().all(|&x| {
        shapes
            .iter()
            .all(|&y| (-(RADIUS as i32)..=RADIUS as i32).any(|shift| x.cross(y, shift) > 4))
    })
}

fn mass_six_bound(block: Word, mass: u32, shapes: &[Word], localized: bool) -> i32 {
    let center_limit = if can_have_centers(shapes, 5) { 5 } else { 4 };
    let mut bound = near_bound_with_center_limit(block, mass, 6, false, false, center_limit);
    let n = TOTAL_MASS - block.mass();
    // If a single shape exhausts a short budget by forced matches, a
    // distinct translate would add at least one more forced match.
    let unique_start =
        shapes.len() == 1 && (7..WIDTH).any(|d| shapes[0].forced(d) == binary_budget(d));
    if unique_start {
        bound -= n.saturating_sub(6) as i32;
    } else if localized {
        bound -= n.saturating_sub(18) as i32;
    }
    bound
}

fn can_lift_separated_pair(block_lifts: &[[u64; 2]], word: Word) -> bool {
    find_binary_lift(word, WIDTH, |outside| {
        block_lifts.iter().copied().any(|inside| {
            (1..WIDTH)
                .all(|lag| same_layer(inside, lag) + same_layer(outside, lag) <= binary_budget(lag))
                && separated_cross(inside, outside, BLOCK_LENGTH)
        })
    })
}

fn can_repeat_separated_word(block_lifts: &[[u64; 2]], word: Word) -> bool {
    let mut word_lifts = Vec::new();
    find_binary_lift(word, WIDTH, |outside| {
        word_lifts.push(outside);
        false
    });
    block_lifts.iter().copied().any(|inside| {
        word_lifts.iter().enumerate().any(|(i, &first)| {
            separated_cross(inside, first, BLOCK_LENGTH)
                // The same lift in both windows fails at zero alignment
                // because the occupied mass is at least four.
                && word_lifts[..i].iter().copied().any(|second| {
                    (1..WIDTH).all(|d| {
                        same_layer(inside, d) + same_layer(first, d) + same_layer(second, d)
                            <= binary_budget(d)
                    }) && separated_cross(inside, second, BLOCK_LENGTH)
                        && separated_cross(first, second, WIDTH)
                })
        })
    })
}

fn near_bound(
    block: Word,
    maximum_mass: u32,
    far_cap: u32,
    exact: bool,
    use_short_legs: bool,
) -> i32 {
    near_bound_with_center_limit(
        block,
        maximum_mass,
        far_cap,
        exact,
        use_short_legs,
        far_cap as i32 - 1,
    )
}

fn near_bound_with_center_limit(
    block: Word,
    maximum_mass: u32,
    far_cap: u32,
    exact: bool,
    use_short_legs: bool,
    center_limit: i32,
) -> i32 {
    let exterior_mass = (TOTAL_MASS - block.mass()) as i32;
    let near_fixed =
        block.product(0) as i32 + 2 * (1..WIDTH).map(|lag| block.product(lag) as i32).sum::<i32>();
    let short: [i32; WIDTH] =
        std::array::from_fn(|lag| binary_budget(lag) as i32 - block.forced(lag) as i32);
    let long: [i32; BLOCK_LENGTH + RADIUS] =
        std::array::from_fn(|lag| 4 - block.product(lag) as i32);
    let long_near: [i32; RADIUS] = std::array::from_fn(|i| long[WIDTH + i]);
    let (mut pair_allowance, mut center_cap) = if use_short_legs {
        short_leg_budget::center_budget(far_cap as i32, short, long_near)
    } else {
        let caps = std::array::from_fn(|i| center_limit.min(2 * (RADIUS - i) as i32));
        (
            long_near
                .iter()
                .zip(caps)
                .map(|(pairs, cap)| pairs * cap)
                .sum(),
            caps,
        )
    };
    if exact && use_short_legs && maximum_mass == 9 {
        let mask = (1 << WIDTH) - 1;
        let core = Word {
            occupied: (block.occupied >> RADIUS) & mask,
            doubled: (block.doubled >> RADIUS) & mask,
        };
        // A positive price multiplies the number of remaining long pairs.
        // The centers lie in at most 27-d sites, clear of the core. A zero
        // price already has a separate short-leg charge.
        for (index, price) in center_cap.iter_mut().enumerate() {
            if *price <= 4 {
                continue;
            }
            let width = RADIUS - index;
            let mut bound = *price;
            while bound > 4
                && !far_words(bound as u32).into_iter().any(|w| {
                    w.occupied & 1 != 0 && w.occupied >> width == 0 && separated_from_block(core, w)
                })
            {
                bound -= 1;
            }
            pair_allowance -= long_near[index] * (*price - bound);
            *price = bound;
        }
    }
    let boundary_sites = |word: Word| -> [(usize, i32, i32); RADIUS] {
        std::array::from_fn(|offset| {
            let mut capacity = 2;
            let mut near = 0;
            let mut penalty = 0;
            for position in 0..BLOCK_LENGTH {
                let copies = word.digit(position);
                if copies == 0 {
                    continue;
                }
                let lag = BLOCK_LENGTH + offset - position;
                if lag < WIDTH {
                    near += copies;
                    capacity = capacity.min(short[lag] + 2 - copies);
                } else {
                    capacity = capacity.min(long[lag] / copies);
                    if lag <= 2 * RADIUS {
                        penalty += center_cap[lag - WIDTH] * copies;
                    }
                }
            }
            (capacity as usize, near, penalty)
        })
    };
    let left = boundary_sites(block.reverse(BLOCK_LENGTH));
    let right = boundary_sites(block);
    let exact_scores = exact.then(|| {
        (
            exact_end(block.reverse(BLOCK_LENGTH), &left, maximum_mass, far_cap),
            exact_end(block, &right, maximum_mass, far_cap),
        )
    });
    // Every exterior center is charged by rank. Each end of the line
    // contributes three distinct centers with at most 0, 1, 2 predecessors
    // in the direction out of the line.
    assert!(exterior_mass >= 6);
    (1..=4)
        .map(|slope| {
            let boundary_score = |sites: &[(usize, i32, i32)]| {
                let mut scores = Vec::with_capacity(2 * RADIUS);
                for &(capacity, near, penalty) in sites {
                    let score = 2 * slope * near - penalty;
                    if score > 0 {
                        scores.extend(std::iter::repeat_n(score, capacity));
                    }
                }
                scores.sort_unstable_by(|a, b| b.cmp(a));
                scores.into_iter().take(far_cap as usize).sum::<i32>()
            };
            let i = slope as usize - 1;
            let slack = [0, 2, 8, 20][i];
            let mixed = exact_scores.map_or_else(
                || boundary_score(&left) + boundary_score(&right),
                |(l, r)| l[i] + r[i],
            );
            let numerator = slope * (near_fixed + far_cap as i32 * exterior_mass)
                + slope * (slope - 1) / 2 * exterior_mass
                + pair_allowance
                + mixed
                - slack;
            numerator.div_euclid(slope)
        })
        .min()
        .unwrap()
}

fn exact_end(
    block: Word,
    sites: &[(usize, i32, i32); RADIUS],
    maximum_mass: u32,
    far_cap: u32,
) -> [i32; 4] {
    // Deleting a nonpositive site preserves the budgets, the window
    // caps and the lift. It can only increase the corresponding score.
    let mut best = [0; 4];
    let costs = sites.map(|(capacity, near, penalty)| {
        let scores = std::array::from_fn(|i| 2 * (i as i32 + 1) * near - penalty);
        let capacity = if scores[3] > 0 { capacity.min(2) } else { 0 };
        (capacity as u32, scores)
    });
    visit_end(block, 0, far_cap, [0; 4], &costs, maximum_mass, &mut best);
    best
}

fn visit_end(
    word: Word,
    start: usize,
    remaining: u32,
    scores: [i32; 4],
    costs: &[(u32, [i32; 4]); RADIUS],
    maximum_mass: u32,
    best: &mut [i32; 4],
) {
    if (0..4).any(|i| scores[i] > best[i]) && has_binary_lift(word, BLOCK_LENGTH + start) {
        for i in 0..4 {
            best[i] = best[i].max(scores[i]);
        }
    }
    if remaining == 0 {
        return;
    }
    // Enumerate just the occupied sites in increasing order. Zeros in a
    // skipped gap are already encoded in the word.
    for (offset, &(capacity, delta)) in costs.iter().enumerate().skip(start) {
        let position = BLOCK_LENGTH + offset;
        for digit in 1..=remaining.min(capacity) {
            let extended = word.append(position, u64::from(digit));
            if extended.valid(position + 1, maximum_mass) {
                visit_end(
                    extended,
                    offset + 1,
                    remaining - digit,
                    std::array::from_fn(|i| scores[i] + digit as i32 * delta[i]),
                    costs,
                    maximum_mass,
                    best,
                );
            }
        }
    }
}

// For an attained exterior eight, the remaining line has cap five
// after removing the two padded blocks. A block contributes this
// amount to the slope-three numerator above the uniform baseline.
fn score_block(block: Word, strip_cap: usize, baseline: i32, centers: i32) -> i32 {
    spine_score(block, baseline, centers)
        + end_score(block, BLOCK_LENGTH, strip_cap, centers)
        + end_score(
            block.reverse(BLOCK_LENGTH),
            BLOCK_LENGTH,
            strip_cap,
            centers,
        )
}

fn padded_blocks(anchor: Word, maximum: u32, mut accept: impl FnMut(Word)) {
    let mut right = Vec::new();
    extensions(
        anchor,
        WIDTH,
        WIDTH + RADIUS,
        maximum,
        2 * RADIUS as u32,
        &mut |w| right.push(w),
    );
    extensions(
        anchor.reverse(WIDTH),
        WIDTH,
        WIDTH + RADIUS,
        maximum,
        2 * RADIUS as u32,
        &mut |w| {
            let left = w.reverse(WIDTH + RADIUS);
            for r in &right {
                let block = Word {
                    occupied: left.occupied | (r.occupied << RADIUS),
                    doubled: left.doubled | (r.doubled << RADIUS),
                };
                if block.valid(BLOCK_LENGTH, maximum) {
                    accept(block);
                }
            }
        },
    );
}

fn verify_mass_eleven_triples() {
    let pairs = [
        (2047, 10243, 10243, 304, 208),
        (2047, 12293, 12293, 304, 208),
        (3071, 12293, 12293, 160, 94),
        (3071, 12297, 12297, 76, 79),
        (3071, 12301, 12289, 1, 22),
        (6139, 12293, 12293, 80, 34),
    ];
    let candidates = [far_words(6), far_words(5)];
    let mut second_max = 0;
    let mut first_max = 0;
    let mut first_count = 0;
    for (first, second, doubled, lift_count, five_count) in pairs {
        let a = Word {
            occupied: first,
            doubled: 0,
        };
        let b = Word {
            occupied: second,
            doubled,
        };
        let mut joint = Vec::new();
        find_binary_lift(a, WIDTH, |x| {
            find_binary_lift(b, WIDTH, |y| {
                if (1..WIDTH).all(|d| same_layer(x, d) + same_layer(y, d) <= binary_budget(d))
                    && separated_cross(x, y, WIDTH)
                {
                    joint.push((x, y));
                }
                false
            });
            false
        });
        let counts = candidates.each_ref().map(|words| {
            words
                .iter()
                .copied()
                .filter(|&w| {
                    w.occupied & 1 != 0
                        && separated_from_block(a, w)
                        && separated_from_block(b, w)
                        && find_binary_lift(w, WIDTH, |z| {
                            joint.iter().any(|&(x, y)| {
                                (1..WIDTH).all(|d| {
                                    same_layer(x, d) + same_layer(y, d) + same_layer(z, d)
                                        <= binary_budget(d)
                                }) && separated_cross(x, z, WIDTH)
                                    && separated_cross(y, z, WIDTH)
                            })
                        })
                })
                .count()
        });
        let mut second_count = 0;
        let mut score = i32::MIN;
        padded_blocks(b, 8, |g| {
            if (1..WIDTH).any(|d| g.forced(d) + a.forced(d) > binary_budget(d)) {
                return;
            }
            if !find_binary_lift(g, BLOCK_LENGTH, |full| {
                let small = full.map(|l| (l >> RADIUS) & ((1 << WIDTH) - 1));
                joint.iter().any(|&(x, y)| {
                    (small == y || small == [y[1], y[0]])
                        && (1..WIDTH)
                            .all(|d| same_layer(full, d) + same_layer(x, d) <= binary_budget(d))
                })
            }) {
                return;
            }
            second_count += 1;
            score = score.max(score_block(g, 5, 6, 4));
        });
        second_max = second_max.max(score);
        println!("secondary_blocks={second_count} maximum_score={score}");
        assert_eq!(joint.len(), lift_count);
        assert_eq!(counts, [0, five_count]);
        println!(
            "a={a:?} b={b:?} lifts={} distant_six_and_five={counts:?}",
            joint.len()
        );
    }
    for first in [2047, 3071, 4093, 6139, 7165] {
        let a = Word {
            occupied: first,
            doubled: 0,
        };
        let compact_reflection = |w: Word| {
            let span = (u64::BITS - w.occupied.leading_zeros()) as usize;
            w.reverse(span)
        };
        let reflected = compact_reflection(a);
        let eights: Vec<_> = pairs
            .iter()
            .filter_map(|p| {
                let w = Word {
                    occupied: p.1,
                    doubled: p.2,
                };
                if p.0 == first {
                    Some(w)
                } else if p.0 == reflected.occupied {
                    Some(compact_reflection(w))
                } else {
                    None
                }
            })
            .collect();
        padded_blocks(a, 11, |b| {
            let mut lifts = Vec::new();
            find_binary_lift(b, BLOCK_LENGTH, |x| {
                lifts.push(x);
                false
            });
            if lifts.is_empty() || actual_exterior_shapes(&lifts, &eights).is_empty() {
                return;
            }
            first_count += 1;
            first_max = first_max.max(score_block(b, 8, 6, 4));
        });
    }
    let bound = (18 * TOTAL_MASS as i32 + 200 - 8 + first_max + second_max) / 3;
    println!(
        "primary_blocks={first_count} first_max={first_max} second_max={second_max} K<={bound}"
    );
    assert_eq!(
        (first_count, first_max, second_max, bound),
        (201, 165, 106, 502)
    );
}

fn extreme_cover(b: Word, p: &[Word], h: u32) -> u32 {
    let mut cover = h;
    for &x in p {
        for &y in p {
            for shift in 1..=26 {
                if shift < 14 {
                    let mask = (1 << (14 - shift)) - 1;
                    if x.occupied >> shift != y.occupied & mask
                        || x.doubled >> shift != y.doubled & mask
                    {
                        continue;
                    }
                }
                let joint = Word {
                    occupied: x.occupied | (y.occupied << shift),
                    doubled: x.doubled | (y.doubled << shift),
                };
                let length = 14 + shift;
                if !joint.valid(length, h)
                    || (1..14).any(|d| joint.forced(d) + b.forced(d) > binary_budget(d))
                    || (14..length).any(|d| joint.product(d) + b.product(d) > 4)
                {
                    continue;
                }
                if !has_binary_lift(joint, length) {
                    continue;
                }
                let extra = if shift > 14 { h } else { 0 };
                cover = cover.max(joint.mass() + extra);
            }
        }
    }
    cover
}

fn two_span_bound(b: Word, p: &[Word], h: u32, bound: i32, groups: usize) -> i32 {
    let n = TOTAL_MASS - b.mass();
    let needed = n.saturating_sub((bound - REQUIRED_NEAR) as u32);
    let min = if groups == 1 {
        needed
    } else {
        needed.saturating_sub(3 * h)
    };
    if needed == 0 {
        return bound;
    }
    let mut words = spans(b, p, h, min);
    words.sort_unstable_by_key(|w| std::cmp::Reverse(w.mass()));
    let cover = words.first().map_or(0, |w| w.mass());
    if cover * (groups as u32) < needed {
        return REQUIRED_NEAR - 1;
    }
    if groups == 1 || cover >= needed {
        return bound - n.saturating_sub(cover * groups as u32) as i32;
    }
    for x in &words {
        if x.mass() + cover < needed {
            break;
        }
        for y in &words {
            if x.mass() + y.mass() < needed {
                break;
            }
            if (WIDTH..BLOCK_LENGTH).all(|d| x.product(d) + y.product(d) + b.product(d) <= 4) {
                return bound - n.saturating_sub(cover * 2) as i32;
            }
        }
    }
    REQUIRED_NEAR - 1
}
fn clusters(lifts: &[[u64; 2]], words: &[Word]) -> usize {
    let mut size = 1;
    for &inside in lifts {
        let core = inside.map(|layer| (layer >> RADIUS) & ((1 << WIDTH) - 1));
        let mut nodes: Vec<([u64; 2], [u32; WIDTH], Vec<usize>)> = Vec::new();
        for &word in words {
            if find_binary_lift(word, WIDTH, |window| {
                let cost = std::array::from_fn(|d| same_layer(window, d));
                if !separated_cross(core, window, WIDTH)
                    || (1..WIDTH).any(|d| cost[d] + same_layer(inside, d) > binary_budget(d))
                {
                    return false;
                }
                let mut adj = Vec::new();
                for (i, &(other, extra, ref earlier)) in nodes.iter().enumerate() {
                    if (1..WIDTH)
                        .any(|d| cost[d] + extra[d] + same_layer(inside, d) > binary_budget(d))
                        || !separated_cross(other, window, WIDTH)
                    {
                        continue;
                    }
                    size = size.max(2);
                    for &j in earlier {
                        if adj.binary_search(&j).is_ok()
                            && (1..WIDTH).all(|d| {
                                cost[d] + extra[d] + nodes[j].1[d] + same_layer(inside, d)
                                    <= binary_budget(d)
                            })
                        {
                            return true;
                        }
                    }
                    adj.push(i);
                }
                nodes.push((window, cost, adj));
                false
            }) {
                return 3;
            }
        }
    }
    size
}

// Discarding the opposite margin removes only nonpositive long-pair
// charges and relaxes the capacity at each site of this end strip.
fn screened_blocks(anchor: Word, cap: u32, mut accept: impl FnMut(Word)) -> (usize, i32) {
    let length = WIDTH + RADIUS;
    let h = cap as i32;
    let score =
        |side: Word| spine_score(side, h + 1, h - 1) + end_score(side, length, cap as usize, h - 1);
    let fixed = 3 * (h + 1) * TOTAL_MASS as i32 - 8
        + 4 * (WIDTH..=2 * RADIUS)
            .map(|d| (h - 1).min(2 * (27 - d) as i32))
            .sum::<i32>()
        - spine_score(anchor, h + 1, h - 1);
    let mut right = Vec::new();
    extensions(
        anchor,
        WIDTH,
        length,
        anchor.mass(),
        2 * RADIUS as u32,
        &mut |w| {
            right.push((w, score(w)));
        },
    );
    right.sort_unstable_by_key(|&(_, value)| std::cmp::Reverse(value));
    let mut skipped = 0;
    let mut maximum = 0;
    extensions(
        anchor.reverse(WIDTH),
        WIDTH,
        length,
        anchor.mass(),
        2 * RADIUS as u32,
        &mut |w| {
            let left = w.reverse(length);
            let total = fixed + score(w);
            let count = right.partition_point(|&(_, value)| total + value >= 3 * REQUIRED_NEAR);
            skipped += right.len() - count;
            if let Some(&(_, value)) = right.get(count) {
                maximum = maximum.max((total + value).div_euclid(3));
            }
            for &(other, _) in &right[..count] {
                let block = Word {
                    occupied: left.occupied | (other.occupied << RADIUS),
                    doubled: left.doubled | (other.doubled << RADIUS),
                };
                if block.valid(BLOCK_LENGTH, anchor.mass()) {
                    accept(block);
                }
            }
        },
    );
    (skipped, maximum)
}

fn verify_cap_seven(mass: u32, limit: usize, start: usize) {
    let mut skipped = 0;
    let families = (5..=7).rev().map(|h| (h, far_words(h))).collect::<Vec<_>>();
    let mut anchors = 0;
    let mut blocks = 0;
    let mut admitted = 0;
    let mut residual = 0;
    let mut maximum = 0;
    let mut counts = [0; 8];
    let mut refined = 0;
    let mut refined_max = 0;
    for occupied in (1..1 << WIDTH).step_by(2) {
        let span = (u64::BITS - (occupied as u64).leading_zeros()) as usize;
        let mut doubled = occupied;
        loop {
            let a = Word { occupied, doubled };
            if a.mass() == mass && a <= a.reverse(span) && a.valid(WIDTH, mass) && anchors < limit {
                anchors += 1;
                if anchors < start {
                    if doubled == 0 {
                        break;
                    }
                    doubled = (doubled - 1) & occupied;
                    continue;
                }
                if mass <= 10 && anchors % 1000 == 0 {
                    eprintln!(
                        "through={} blocks={blocks} remaining={residual} max={maximum}",
                        anchors - 1
                    );
                }
                let mut candidates: [Option<Vec<Word>>; 3] = std::array::from_fn(|_| None);
                let mut anchor_lifts = Vec::new();
                find_binary_lift(a, WIDTH, |lift| {
                    anchor_lifts.push(lift);
                    false
                });
                let mut cap = 7;
                for (i, (h, words)) in families.iter().enumerate() {
                    let accepted = words
                        .iter()
                        .copied()
                        .filter(|&x| {
                            x.occupied & 1 != 0
                                && separated_from_block(a, x)
                                && find_binary_lift(x, WIDTH, |y| {
                                    anchor_lifts.iter().copied().any(|z| {
                                        (1..WIDTH).all(|d| {
                                            same_layer(y, d) + same_layer(z, d) <= binary_budget(d)
                                        }) && separated_cross(z, y, WIDTH)
                                    })
                                })
                        })
                        .collect::<Vec<_>>();
                    let empty = accepted.is_empty();
                    candidates[i] = Some(accepted);
                    if !empty {
                        break;
                    }
                    cap = *h - 1;
                }

                let mut check = |b: Word| {
                    blocks += 1;
                    let mut bound = near_bound(b, mass, cap, false, false);
                    if mass <= 10 && bound >= REQUIRED_NEAR {
                        bound = bound.min(near_bound(b, mass, cap, false, true));
                    }
                    if bound < REQUIRED_NEAR {
                        maximum = maximum.max(bound);
                        return;
                    }
                    // This inequality uses a different rank sum. Only use
                    // it for rejection, before subtracting any cover saving.
                    if mass <= 10 && cap == 7 {
                        let weighted = rank_seven_bound(b);
                        if weighted < REQUIRED_NEAR {
                            maximum = maximum.max(weighted);
                            return;
                        }
                    }
                    let mut lifts = Vec::new();
                    find_binary_lift(b, BLOCK_LENGTH, |x| {
                        lifts.push(x);
                        false
                    });
                    if lifts.is_empty() {
                        return;
                    }
                    admitted += 1;
                    for (i, (h, words)) in families.iter().enumerate() {
                        if *h > cap {
                            continue;
                        }
                        let shapes = candidates[i].get_or_insert_with(|| {
                            words
                                .iter()
                                .copied()
                                .filter(|&x| x.occupied & 1 != 0 && separated_from_block(a, x))
                                .collect()
                        });
                        let palette = actual_exterior_shapes(&lifts, shapes);
                        if palette.is_empty() {
                            bound = bound.min(near_bound(b, mass, h - 1, false, false));
                            if bound < REQUIRED_NEAR {
                                break;
                            }
                            continue;
                        }
                        counts[*h as usize] += 1;
                        let localized = palette
                            .iter()
                            .all(|&x| palette.iter().all(|&y| x.cross(y, 0) > 4));
                        if localized {
                            bound -= (TOTAL_MASS - b.mass()).saturating_sub(3 * h) as i32;
                        }
                        if *h == 6 && bound >= REQUIRED_NEAR {
                            bound = bound.min(mass_six_bound(b, mass, &palette, localized));
                            if bound >= REQUIRED_NEAR && all_pairs_localized(&palette) {
                                bound = bound.min(
                                    near_bound(b, mass, 6, false, false)
                                        - (TOTAL_MASS - b.mass()).saturating_sub(18) as i32,
                                );
                            }
                        }
                        if *h == 7 && bound >= REQUIRED_NEAR {
                            let center_limit = if can_have_centers(&palette, 6) { 6 } else { 5 };
                            let base = near_bound_with_center_limit(
                                b,
                                mass,
                                7,
                                false,
                                false,
                                center_limit,
                            );
                            if all_pairs_localized(&palette) {
                                let saving = (TOTAL_MASS - b.mass()).saturating_sub(21);
                                bound = bound.min(base - saving as i32);
                                if bound >= REQUIRED_NEAR {
                                    let cover = extreme_cover(b, &palette, 7);
                                    let saving = (TOTAL_MASS - b.mass()).saturating_sub(cover);
                                    bound = bound.min(base - saving as i32);
                                    refined += 1;
                                    refined_max = refined_max.max(bound);
                                }
                            } else {
                                bound = bound.min(base);
                            }
                        }
                        if mass <= 10 && *h < cap && bound >= REQUIRED_NEAR {
                            bound = bound.min(near_bound(b, mass, *h, false, true));
                        }
                        if mass <= 10 && bound >= REQUIRED_NEAR {
                            let raw = near_bound(b, mass, *h, true, true);
                            bound = bound.min(raw);
                            if *h >= 6 && bound >= REQUIRED_NEAR {
                                let groups = if all_pairs_localized(&palette) {
                                    1
                                } else {
                                    clusters(&lifts, &palette)
                                };
                                if groups <= 2 {
                                    bound = bound.min(two_span_bound(b, &palette, *h, raw, groups));
                                }
                            }
                        }
                        break;
                    }
                    maximum = maximum.max(bound);
                    if bound >= REQUIRED_NEAR {
                        residual += 1;
                        println!("remaining {a:?} {b:?} bound={bound}");
                    }
                };
                if mass <= 10 {
                    let (omitted, upper) = screened_blocks(a, cap, check);
                    maximum = maximum.max(upper);
                    skipped += omitted;
                } else {
                    padded_blocks(a, mass, &mut check);
                }
            }
            if doubled == 0 {
                break;
            }
            doubled = (doubled - 1) & occupied;
        }
        if anchors == limit {
            break;
        }
    }
    if mass <= 10 {
        assert_eq!(anchors, limit);
    }
    println!(
        "mass={mass} cap=7 from={start} through={anchors} skipped_joins={skipped} blocks={blocks} lifts={admitted} remaining={residual} max={maximum} categories={counts:?} extreme_cover={refined} extreme_max={refined_max}"
    );
    if mass <= 10 {
        assert_eq!(residual, 0);
    }
}

fn gap_mass(
    b: Word,
    joint: Word,
    length: usize,
    position: usize,
    end: usize,
    h: u32,
    minimum: u32,
    words: &mut Vec<Word>,
) {
    if joint.mass() + (2 * (end - position) as u32).min(3 * h - joint.mass()) < minimum {
        return;
    }
    if position == end {
        if has_binary_lift(joint, length) {
            words.push(joint);
        }
        return;
    }
    for digit in (0..=2).rev() {
        let candidate = joint.append(position, digit);
        if digit == 0
            || (candidate.valid(length, h)
                && (1..WIDTH).all(|d| candidate.forced(d) + b.forced(d) <= binary_budget(d))
                && (WIDTH..length).all(|d| candidate.product(d) + b.product(d) <= 4))
        {
            gap_mass(b, candidate, length, position + 1, end, h, minimum, words);
        }
    }
}
fn spans(b: Word, p: &[Word], h: u32, minimum: u32) -> Vec<Word> {
    let mut words = Vec::new();
    if h >= minimum {
        words.extend_from_slice(p);
    }
    for &x in p {
        for &y in p {
            for shift in 1..=26 {
                if shift < 14 {
                    let mask = (1 << (14 - shift)) - 1;
                    if x.occupied >> shift != y.occupied & mask
                        || x.doubled >> shift != y.doubled & mask
                    {
                        continue;
                    }
                }
                let joint = Word {
                    occupied: x.occupied | (y.occupied << shift),
                    doubled: x.doubled | (y.doubled << shift),
                };
                let length = 14 + shift;
                if !joint.valid(length, h)
                    || (1..14).any(|d| joint.forced(d) + b.forced(d) > binary_budget(d))
                    || (14..length).any(|d| joint.product(d) + b.product(d) > 4)
                {
                    continue;
                }
                if !has_binary_lift(joint, length) {
                    continue;
                }
                if shift > 14 {
                    gap_mass(b, joint, length, WIDTH, shift, h, minimum, &mut words);
                } else if joint.mass() >= minimum {
                    words.push(joint);
                }
            }
        }
    }
    words.sort_unstable();
    words.dedup();
    words
}
fn spine_score(block: Word, base: i32, centers: i32) -> i32 {
    let fixed =
        block.product(0) as i32 + 2 * (1..WIDTH).map(|d| block.product(d) as i32).sum::<i32>();
    let price = |d: usize| centers.min(2 * (27 - d) as i32);
    3 * (fixed - base * block.mass() as i32)
        - (WIDTH..=2 * RADIUS)
            .map(|d| price(d) * block.product(d) as i32)
            .sum::<i32>()
}
fn end_score(block: Word, length: usize, strip_cap: usize, centers: i32) -> i32 {
    strip_score(block, length, strip_cap, 6, |d| {
        centers.min(2 * (27 - d) as i32)
    })
}

// Each copy in the end strip contributes its near reward minus the
// charges at distances 14 through 26. Relax all but its own capacity.
fn strip_score(
    block: Word,
    length: usize,
    strip_cap: usize,
    near_reward: i32,
    price: impl Fn(usize) -> i32,
) -> i32 {
    let mut scores = [0; 2 * RADIUS];
    let mut n = 0;
    for offset in 0..RADIUS {
        let mut capacity = 2;
        let mut value = 0;
        let mut sites = block.occupied;
        while sites != 0 {
            let pos = sites.trailing_zeros() as usize;
            sites &= sites - 1;
            let copies = block.digit(pos);
            let d = length + offset - pos;
            if d < WIDTH {
                value += near_reward * copies;
                capacity =
                    capacity.min(binary_budget(d) as i32 - block.forced(d) as i32 + 2 - copies);
            } else {
                if d <= 2 * RADIUS {
                    value -= copies * price(d);
                }
                capacity = capacity.min((4 - block.product(d) as i32) / copies);
            }
        }
        for _ in 0..capacity {
            scores[n] = value.max(0);
            n += 1;
        }
    }
    scores.sort_unstable_by(|x, y| y.cmp(x));
    scores[..strip_cap].iter().sum()
}

// For exterior cap seven, the weighted rank splits give
// 68 E_ext <= 240 N + 42 L_ext, with at most 14 per common center.
// At distance 25, three center copies require an occupied four-site
// configuration x, x+12, x+13, x+25 with a doubled middle site.
// At most two pairs need the extra 14, by the shared lag-12 and lag-13
// budgets. At 26 a doubled midpoint uses both lag-13 units, allowing
// just one extra 14. E counts unordered pairs of distinct copies.
fn rank_seven_bound(block: Word) -> i32 {
    let price = |d| match d {
        25 => 28,
        26 => 14,
        _ => 42,
    };
    let k = block.product(0) + 2 * (1..WIDTH).map(|d| block.product(d)).sum::<u32>();
    let pairs = (k - block.mass()) / 2;
    let mut numerator = 68 * pairs as i32 + 240 * (TOTAL_MASS - block.mass()) as i32;
    for d in WIDTH..=2 * RADIUS {
        numerator += price(d) * (4 - block.product(d) as i32);
    }
    numerator += 14 * (4 - block.product(25) as i32).min(2);
    if block.product(26) < 4 && block.forced(13) == 0 {
        numerator += 14;
    }
    for side in [block, block.reverse(BLOCK_LENGTH)] {
        numerator += strip_score(side, BLOCK_LENGTH, 7, 68, price);
    }
    TOTAL_MASS as i32 + 2 * numerator.div_euclid(68)
}

fn possible_near(w: Word, other: Word) -> bool {
    let span = (u64::BITS - other.occupied.leading_zeros()) as usize;
    let length = WIDTH + RADIUS;
    (0..RADIUS).any(|gap| {
        let start = length + gap;
        let x = Word {
            occupied: w.occupied | (other.occupied << start),
            doubled: w.doubled | (other.doubled << start),
        };
        (1..WIDTH).all(|d| x.forced(d) <= binary_budget(d))
            && (WIDTH..start + span).all(|d| x.product(d) <= 4)
    })
}
fn side_bounds(
    a: Word,
    other: Word,
    strip: usize,
    h: i32,
    base: i32,
    allow_near: bool,
) -> [i32; 2] {
    let mut scores = [i32::MIN / 4; 2];
    extensions(
        a,
        WIDTH,
        WIDTH + RADIUS,
        a.mass(),
        2 * RADIUS as u32,
        &mut |w| {
            if (1..WIDTH).any(|d| w.forced(d) + other.forced(d) > binary_budget(d)) {
                return;
            }
            let far = (-(RADIUS as i32)..(WIDTH + RADIUS) as i32).all(|k| w.cross(other, k) <= 4);
            let score = spine_score(w, base, h - 1) + end_score(w, WIDTH + RADIUS, strip, h - 1);
            if far {
                scores[0] = scores[0].max(score);
            }
            if allow_near && score > scores[1] && possible_near(w, other) {
                scores[1] = score;
            }
        },
    );
    scores
}
fn cap_bound(a: Word, b: Word, h: i32, strip: usize, allow_near: bool) -> i32 {
    let baseline = if h == 7 { 7 } else { h + 1 };
    let l = side_bounds(a, b, strip, h, baseline, allow_near);
    let span = (u64::BITS - b.occupied.leading_zeros()) as usize;
    let r = side_bounds(
        a.reverse(WIDTH),
        b.reverse(span),
        strip,
        h,
        baseline,
        allow_near,
    );
    (l[0] + r[0]).max(l[0] + r[1]).max(l[1] + r[0]) - spine_score(a, baseline, h - 1)
}
// The two end scores can be bounded separately. Pairs between the
// margins contribute only nonpositive charges, and the other margin
// is too far from the exterior strip to contribute to its score.
fn two_block_bound(a: Word, w: Word, cap: usize, cover: u32) -> i32 {
    let h = cap as i32;
    let baseline = if cap == 7 { 7 } else { h + 1 };
    let first = cap_bound(a, w, h, 8, true);
    let second = cap_bound(w, a, h, cap, false);
    let allowance = 4
        * (WIDTH..=2 * RADIUS)
            .map(|d| (h - 1).min(2 * (2 * RADIUS + 1 - d) as i32))
            .sum::<i32>();
    (3 * baseline * TOTAL_MASS as i32 + allowance - 8 + first + second + 3 * cover as i32)
        .div_euclid(3)
}

fn seven_pair_count(
    a: Word,
    b: Word,
    joint: &[([u64; 2], [u64; 2])],
    sevens: &[Word],
) -> (usize, bool, u32) {
    let mut candidates = Vec::new();
    for &w in sevens {
        if !separated_from_block(a, w) || !separated_from_block(b, w) {
            continue;
        }
        let mut lifts = Vec::new();
        find_binary_lift(w, WIDTH, |z| {
            if joint.iter().any(|&(x, y)| {
                (1..WIDTH).all(|d| {
                    same_layer(x, d) + same_layer(y, d) + same_layer(z, d) <= binary_budget(d)
                }) && separated_cross(x, z, WIDTH)
                    && separated_cross(y, z, WIDTH)
            }) {
                lifts.push(z);
            }
            false
        });
        if !lifts.is_empty() {
            candidates.push((w, lifts));
        }
    }
    for (i, (left, first)) in candidates.iter().enumerate() {
        for (right, second) in &candidates[..i] {
            if (-(RADIUS as i32)..=RADIUS as i32).any(|s| left.cross(*right, s) > 4) {
                continue;
            }
            for &z in first {
                for &t in second {
                    if separated_cross(z, t, WIDTH)
                        && joint.iter().any(|&(x, y)| {
                            (1..WIDTH).all(|d| {
                                same_layer(x, d)
                                    + same_layer(y, d)
                                    + same_layer(z, d)
                                    + same_layer(t, d)
                                    <= binary_budget(d)
                            }) && separated_cross(x, z, WIDTH)
                                && separated_cross(x, t, WIDTH)
                                && separated_cross(y, z, WIDTH)
                                && separated_cross(y, t, WIDTH)
                        })
                    {
                        return (candidates.len(), true, 0);
                    }
                }
            }
        }
    }
    // All mass-seven starts lie in a single interval of length 27.
    // Test the entire span against both anchors with one joint lift.
    let shapes: Vec<_> = candidates.iter().map(|(w, _)| *w).collect();
    let mut cover = 7;
    for span in spans(a, &shapes, 7, 8) {
        if span.mass() <= cover {
            continue;
        }
        let length = (u64::BITS - span.occupied.leading_zeros()) as usize;
        if (-(length as i32 - 1)..WIDTH as i32)
            .any(|k| a.cross(span, k) > 4 || b.cross(span, k) > 4)
        {
            continue;
        }
        if find_binary_lift(span, length, |t| {
            joint.iter().any(|&(x, y)| {
                (1..WIDTH).all(|d| {
                    same_layer(x, d) + same_layer(y, d) + same_layer(t, d) <= binary_budget(d)
                }) && separated_cross(t, x, length)
                    && separated_cross(t, y, length)
            })
        }) {
            cover = span.mass();
        }
    }
    (candidates.len(), false, cover)
}
fn attained_eight(mass: u32) {
    let mut score_maxima = [0; 9];
    let mut score_survivors = 0;
    let words: Vec<_> = far_words(8)
        .into_iter()
        .filter(|&w| w.occupied & 1 != 0 && w.valid(WIDTH, 8))
        .collect();
    let highest = if mass == 9 { 8 } else { 7 };
    let test_words: Vec<_> = (5..=highest)
        .rev()
        .map(|h| {
            let words: Vec<_> = far_words(h)
                .into_iter()
                .filter(|&w| w.occupied & 1 != 0 && w.valid(WIDTH, h))
                .collect();
            (h, words)
        })
        .collect();
    let mut caps = [0; 9];
    let mut sevens = 0;
    let mut large = 0;
    let mut two = 0;
    let mut cover_counts = [0; 22];
    let mut anchors = 0;
    let mut folded = 0;
    let mut lifted = 0;
    let mut eligible = 0;
    for occupied in (1..1 << WIDTH).step_by(2) {
        let span = (u64::BITS - (occupied as u64).leading_zeros()) as usize;
        let mut doubled = occupied;
        loop {
            let a = Word { occupied, doubled };
            if a.mass() == mass && a <= a.reverse(span) && a.valid(WIDTH, mass) {
                anchors += 1;
                let mut lifts = Vec::new();
                find_binary_lift(a, WIDTH, |x| {
                    lifts.push(x);
                    false
                });
                let mut pair_count = 0;
                for &w in &words {
                    if !separated_from_block(a, w) {
                        continue;
                    }
                    folded += 1;
                    let mut joint = Vec::new();
                    find_binary_lift(w, WIDTH, |y| {
                        for &x in &lifts {
                            if (1..WIDTH)
                                .all(|d| same_layer(x, d) + same_layer(y, d) <= binary_budget(d))
                                && separated_cross(x, y, WIDTH)
                            {
                                joint.push((x, y));
                            }
                        }
                        false
                    });
                    if joint.is_empty() {
                        continue;
                    }
                    let cap = test_words
                        .iter()
                        .find(|(_, words)| {
                            words.iter().copied().any(|z| {
                                separated_from_block(a, z)
                                    && separated_from_block(w, z)
                                    && find_binary_lift(z, WIDTH, |t| {
                                        joint.iter().any(|&(x, y)| {
                                            (1..WIDTH).all(|d| {
                                                same_layer(x, d)
                                                    + same_layer(y, d)
                                                    + same_layer(t, d)
                                                    <= binary_budget(d)
                                            }) && separated_cross(x, t, WIDTH)
                                                && separated_cross(y, t, WIDTH)
                                        })
                                    })
                            })
                        })
                        .map_or(4, |(h, _)| *h as usize);
                    caps[cap] += 1;
                    let mut rank_cover = 0;
                    if mass == 9 && cap == 7 {
                        let (count, pair, cover) = seven_pair_count(a, w, &joint, &test_words[1].1);
                        cover_counts[cover as usize] += 1;
                        assert!(count > 0);
                        assert!(!pair);
                        rank_cover = cover;
                        sevens += count;
                        large = large.max(count);
                        two += usize::from(pair);
                    }
                    pair_count += 1;
                    let bound = two_block_bound(a, w, cap, rank_cover);
                    score_maxima[cap] = score_maxima[cap].max(bound);
                    score_survivors += usize::from(bound >= REQUIRED_NEAR);
                    if bound >= REQUIRED_NEAR {
                        println!("{a:?} {w:?} h={cap} K<={bound}");
                    }
                }
                if pair_count != 0 {
                    eligible += 1;
                    lifted += pair_count;
                }
            }
            if doubled == 0 {
                break;
            }
            doubled = (doubled - 1) & occupied;
        }
    }
    println!("anchors={anchors} folded={folded} lifted={lifted} eligible={eligible}");
    if mass == 9 {
        assert_eq!(
            (anchors, folded, lifted, eligible),
            (37104, 15336, 7441, 1712)
        );
        assert_eq!(caps, [0, 0, 0, 0, 5, 2023, 5213, 200, 0]);
        println!("sevens={sevens} largest={large} separated_pairs={two}");
        assert_eq!((sevens, large, two), (579, 17, 0));
        println!("covers={cover_counts:?}");
        assert_eq!(cover_counts[7..=11], [185, 10, 0, 3, 2]);
    } else {
        assert_eq!((anchors, folded, lifted, eligible), (57516, 640, 379, 105));
        assert_eq!(caps, [0, 0, 0, 0, 15, 231, 133, 0, 0]);
    }
    println!("third_caps={caps:?} score_maxima={score_maxima:?} survivors={score_survivors}");
    assert_eq!(score_survivors, 0);
}

// An omitted range means the whole census. Both indices are inclusive.
fn anchor_range(total: usize) -> (usize, usize) {
    let mut args = std::env::args().skip(2);
    let end = args.next().map_or(total, |s| s.parse().unwrap());
    let start = args.next().map_or(1, |s| s.parse().unwrap());
    assert!(args.next().is_none() && 1 <= start && start <= end && end <= total);
    (start, end)
}

fn main() {
    if let Some(mode) = std::env::args().nth(1) {
        match mode.as_str() {
            "--mass-eight-triples" => return joined_windows::verify_triples(),
            "--mass-eight-pairs" => {
                let (start, end) = anchor_range(19883);
                return joined_windows::verify_pairs(start, end);
            }
            "--mass-nine-cap-seven" | "--mass-ten-cap-seven" => {
                let (mass, total) = if mode == "--mass-nine-cap-seven" {
                    (9, 37104)
                } else {
                    (10, 57516)
                };
                let (start, end) = anchor_range(total);
                return verify_cap_seven(mass, end, start);
            }
            "--mass-nine-eight-scores" => return attained_eight(9),
            "--mass-ten-eight-scores" => return attained_eight(10),
            _ => {}
        }
    }
    if std::env::args().nth(1).as_deref() == Some("--mass-eleven-cap-seven") {
        let limit = std::env::args()
            .nth(2)
            .map(|arg| arg.parse::<usize>().unwrap())
            .unwrap_or(usize::MAX);
        verify_cap_seven(11, limit, 1);
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("--mass-eleven-triples") {
        verify_mass_eleven_triples();
        return;
    }

    let mut args = std::env::args().skip(1);
    let mass: u32 = args.next().expect("anchor mass").parse().unwrap();
    assert!((8..=16).contains(&mass));
    let far_cap = [8, 8, 8, 8, 6, 6, 6, 5, 4][(mass - 8) as usize];
    let limit = args
        .next()
        .map(|value| value.parse().unwrap())
        .unwrap_or(usize::MAX);
    assert!(args.next().is_none());
    let mut anchors = 0;
    let mut blocks = 0;
    let mut survivors = 0;
    let mut refined = 0;
    let mut unliftable = 0;
    let far_shape_words = if mass >= 12 {
        (4..=far_cap)
            .rev()
            .map(|cap| (cap, far_words(cap)))
            .collect::<Vec<_>>()
    } else {
        Vec::new()
    };
    let mut distant_cap_saves = 0;
    let mut localized_saves = 0;
    let mut final_survivors = 0;
    let mut shape_bounds = [0; 3];
    let mut shape_counts = [0; 3];
    let mut refinement_counts = [0; 3];
    let mut refinement_bounds = [0; 3];
    let mut max_bound = 0;
    let mut example = None;
    for occupied in (1..1 << WIDTH).step_by(2) {
        let span = (u64::BITS - (occupied as u64).leading_zeros()) as usize;
        let mut doubled = occupied;
        loop {
            let anchor = Word { occupied, doubled };
            if anchor.mass() == mass && anchor <= anchor.reverse(span) && anchor.valid(WIDTH, mass)
            {
                if anchors == limit {
                    break;
                }
                anchors += 1;
                let mut exterior_shapes = None;
                let mut mass_five_shapes = None;
                let mut right = Vec::new();
                extensions(
                    anchor,
                    WIDTH,
                    WIDTH + RADIUS,
                    mass,
                    2 * RADIUS as u32,
                    &mut |word| right.push(word),
                );
                extensions(
                    anchor.reverse(WIDTH),
                    WIDTH,
                    WIDTH + RADIUS,
                    mass,
                    2 * RADIUS as u32,
                    &mut |word| {
                        let left = word.reverse(WIDTH + RADIUS);
                        for right in &right {
                            let block = Word {
                                occupied: left.occupied | (right.occupied << RADIUS),
                                doubled: left.doubled | (right.doubled << RADIUS),
                            };
                            if block.valid(BLOCK_LENGTH, mass) {
                                blocks += 1;
                                let mut bound = near_bound(block, mass, far_cap, false, false);
                                if (12..=15).contains(&mass) {
                                    let category = if bound < REQUIRED_NEAR {
                                        0
                                    } else {
                                        refined += 1;
                                        let mut lifts = Vec::new();
                                        find_binary_lift(block, BLOCK_LENGTH, |lift| {
                                            lifts.push(lift);
                                            false
                                        });
                                        if lifts.is_empty() {
                                            unliftable += 1;
                                            continue;
                                        }
                                        let shapes = exterior_shapes.get_or_insert_with(|| {
                                            far_shape_words[0]
                                                .1
                                                .iter()
                                                .copied()
                                                .filter(|&word| {
                                                    word.occupied & 1 != 0
                                                        && separated_from_block(anchor, word)
                                                })
                                                .collect::<Vec<_>>()
                                        });
                                        let compatible = actual_exterior_shapes(&lifts, shapes);
                                        shape_counts[compatible.len().min(2)] += 1;
                                        if compatible.is_empty() {
                                            bound = bound.min(near_bound(
                                                block,
                                                mass,
                                                far_cap - 1,
                                                false,
                                                false,
                                            ));
                                            if far_cap == 6 && bound >= REQUIRED_NEAR {
                                                let shapes =
                                                    mass_five_shapes.get_or_insert_with(|| {
                                                        far_shape_words[1]
                                                            .1
                                                            .iter()
                                                            .copied()
                                                            .filter(|&word| {
                                                                word.occupied & 1 != 0
                                                                    && separated_from_block(
                                                                        anchor, word,
                                                                    )
                                                            })
                                                            .collect::<Vec<_>>()
                                                    });
                                                let fives = actual_exterior_shapes(&lifts, shapes);
                                                let case = if fives.is_empty() {
                                                    bound = bound.min(near_bound(
                                                        block, mass, 4, false, false,
                                                    ));
                                                    0
                                                } else {
                                                    if fives.iter().all(|&x| {
                                                        fives.iter().all(|&y| x.cross(y, 0) > 4)
                                                    }) {
                                                        bound -= (TOTAL_MASS - block.mass())
                                                            .saturating_sub(15)
                                                            as i32;
                                                    }
                                                    1
                                                };
                                                refinement_counts[case] += 1;
                                                refinement_bounds[case] =
                                                    refinement_bounds[case].max(bound);
                                            }
                                            1
                                        } else {
                                            let localized = compatible.iter().all(|&x| {
                                                compatible.iter().all(|&y| x.cross(y, 0) > 4)
                                            });
                                            if localized {
                                                bound -= (TOTAL_MASS - block.mass())
                                                    .saturating_sub(3 * far_cap)
                                                    as i32;
                                            }
                                            if far_cap == 6 && bound >= REQUIRED_NEAR {
                                                bound = bound.min(mass_six_bound(
                                                    block,
                                                    mass,
                                                    &compatible,
                                                    localized,
                                                ));
                                                if bound >= REQUIRED_NEAR
                                                    && all_pairs_localized(&compatible)
                                                {
                                                    let saving = (TOTAL_MASS - block.mass())
                                                        .saturating_sub(18);
                                                    let localized_bound =
                                                        near_bound(block, mass, 6, false, false)
                                                            - saving as i32;
                                                    bound = bound.min(localized_bound);
                                                    localized_saves +=
                                                        usize::from(bound < REQUIRED_NEAR);
                                                }
                                                refinement_counts[2] += 1;
                                                refinement_bounds[2] =
                                                    refinement_bounds[2].max(bound);
                                            }
                                            2
                                        }
                                    };
                                    shape_bounds[category] = shape_bounds[category].max(bound);
                                } else if bound >= REQUIRED_NEAR && mass == 16 {
                                    refined += 1;
                                    if !has_binary_lift(block, BLOCK_LENGTH) {
                                        unliftable += 1;
                                        continue;
                                    }
                                    bound =
                                        bound.min(near_bound(block, mass, far_cap, true, false));
                                    if bound >= REQUIRED_NEAR {
                                        bound =
                                            bound.min(near_bound(block, mass, far_cap, true, true));
                                    }
                                }
                                survivors += usize::from(bound >= REQUIRED_NEAR);
                                if bound >= REQUIRED_NEAR && mass == 16 {
                                    let mut lifts = Vec::new();
                                    find_binary_lift(block, BLOCK_LENGTH, |lift| {
                                        lifts.push(lift);
                                        false
                                    });
                                    let exterior_mass = TOTAL_MASS - block.mass();
                                    let uniform = bound;
                                    for (cap, words) in &far_shape_words {
                                        let mut compatible =
                                            words.iter().copied().filter(|&word| {
                                                separated_from_block(block, word)
                                                    && can_lift_separated_pair(&lifts, word)
                                            });
                                        let Some(first) = compatible.next() else {
                                            distant_cap_saves += usize::from(*cap == far_cap);
                                            // Only centers in four end windows can see rank above cap - 1.
                                            let saving = (far_cap + 1 - cap)
                                                * exterior_mass.saturating_sub(4 * far_cap);
                                            bound = bound.min(uniform - saving as i32);
                                            if bound < REQUIRED_NEAR {
                                                break;
                                            }
                                            continue;
                                        };
                                        if compatible.next().is_none()
                                            && !can_repeat_separated_word(&lifts, first)
                                        {
                                            localized_saves += 1;
                                            // Exceptional far windows add at most three more exterior windows.
                                            let end_excess = (far_cap + 1 - cap) * (4 * far_cap);
                                            let cover_excess = 3 * far_cap;
                                            let saving = ((far_cap + 1 - cap) * exterior_mass)
                                                .saturating_sub(end_excess + cover_excess);
                                            bound = bound.min(uniform - saving as i32);
                                        }
                                        break;
                                    }
                                }
                                if bound > max_bound {
                                    max_bound = bound;
                                    example = Some((anchor, block));
                                }
                                final_survivors += usize::from(bound >= REQUIRED_NEAR);
                                if mass == 16 && bound >= REQUIRED_NEAR {
                                    println!(
                                        "residual anchor={anchor:?} block={block:?} bound={bound}"
                                    );
                                }
                            }
                        }
                    },
                );
            }
            if doubled == 0 {
                break;
            }
            doubled = (doubled - 1) & occupied;
        }
        if anchors == limit {
            break;
        }
    }
    if (12..=15).contains(&mass) {
        println!("shape_counts={shape_counts:?} shape_bounds={shape_bounds:?}");
    }
    if far_cap == 6 {
        println!(
            "mass{mass}_refinement_counts={refinement_counts:?} mass{mass}_refinement_bounds={refinement_bounds:?}"
        );
    }
    println!(
        "mass={mass} far={far_cap} anchors={anchors} blocks={blocks} refined={refined} unliftable={unliftable} survivors={survivors} distant_cap_saves={distant_cap_saves} localized_saves={localized_saves} final_survivors={final_survivors} max={max_bound} example={example:?}"
    );
}
