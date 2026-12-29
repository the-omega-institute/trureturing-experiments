use super::*;

type Layers = [u64; 2];

fn fold([a, b]: Layers) -> Word {
    Word {
        occupied: a | b,
        doubled: a & b,
    }
}

fn span(layers: Layers) -> usize {
    (u64::BITS - fold(layers).occupied.leading_zeros()) as usize
}

fn lifts(word: Word) -> Vec<Layers> {
    let mut result = Vec::new();
    find_binary_lift(word, WIDTH, |layers| {
        result.push(layers);
        false
    });
    result
}

fn family(mass: u32) -> Vec<(Word, Vec<Layers>)> {
    far_words(mass)
        .into_iter()
        .filter(|word| word.occupied & 1 != 0 && word.valid(WIDTH, mass))
        .filter_map(|word| {
            let layers = lifts(word);
            (!layers.is_empty()).then_some((word, layers))
        })
        .collect()
}

fn compatible(fixed: &[Layers], word: Layers, length: usize) -> bool {
    (1..WIDTH).all(|d| {
        fixed.iter().map(|&layer| same_layer(layer, d)).sum::<u32>() + same_layer(word, d)
            <= binary_budget(d)
    }) && fixed
        .iter()
        .all(|&layer| separated_cross(word, layer, length))
}

fn fits(word: Layers, length: usize, short: &[u32; WIDTH]) -> bool {
    (1..WIDTH).all(|d| same_layer(word, d) <= short[d])
        && (WIDTH..length).all(|d| {
            same_layer(word, d) <= 2
                && (word[0] & (word[1] >> d)).count_ones() + (word[1] & (word[0] >> d)).count_ones()
                    <= 2
        })
}

fn near_place(side: Layers, other: Layers, short: &[u32; WIDTH]) -> bool {
    let length = WIDTH + RADIUS;
    let other_span = span(other);
    (0..RADIUS).any(|gap| {
        let offset = length + gap;
        [other, [other[1], other[0]]].into_iter().any(|word| {
            fits(
                std::array::from_fn(|i| side[i] | (word[i] << offset)),
                offset + other_span,
                short,
            )
        })
    })
}

fn side_scores(
    core: Layers,
    others: &[Layers],
    near: usize,
    strip: usize,
    cap: i32,
    base: i32,
    extra: &[u32; WIDTH],
) -> [i32; 3] {
    let length = WIDTH + RADIUS;
    let mut inside_short = *extra;
    for (d, budget) in inside_short.iter_mut().enumerate().skip(1) {
        *budget += others.iter().map(|&v| same_layer(v, d)).sum::<u32>();
    }
    let short = std::array::from_fn(|d| binary_budget(d) - inside_short[d]);
    let near_short: [[u32; WIDTH]; 2] = std::array::from_fn(|i| {
        std::array::from_fn(|d| short[d] + others.get(i).map_or(0, |&v| same_layer(v, d)))
    });
    let possible = |word: Layers, mask: u8| {
        let far: [bool; 2] = std::array::from_fn(|i| {
            others
                .get(i)
                .is_none_or(|&v| separated_cross(word, v, length))
        });
        let mut result = 0;
        if mask & 1 != 0 && far[0] && far[1] {
            result |= 1;
        }
        for i in 0..near {
            if mask & (2 << i) != 0 && far[1 - i] && near_place(word, others[i], &near_short[i]) {
                result |= 2 << i;
            }
        }
        result
    };
    let all = (1 << (near + 1)) - 1;
    let mut best = [i32::MIN / 4; 3];
    let mut stack = vec![(core, WIDTH, possible(core, all))];
    while let Some((word, start, mask)) = stack.pop() {
        if mask == 0 {
            continue;
        }
        let folded = fold(word);
        let score = spine_score(folded, base, cap - 1) + end_score(folded, length, strip, cap - 1);
        for (i, value) in best.iter_mut().enumerate().take(near + 1) {
            if mask & (1 << i) != 0 {
                *value = (*value).max(score);
            }
        }
        for position in start..length {
            let limit = 8
                - (word[0] >> (position - RADIUS)).count_ones()
                - (word[1] >> (position - RADIUS)).count_ones();
            if limit == 0 {
                continue;
            }
            let bit = 1 << position;
            for extension in [[bit, 0], [0, bit], [bit, bit]] {
                if limit == 1 && extension[0] == extension[1] {
                    continue;
                }
                let candidate = [word[0] | extension[0], word[1] | extension[1]];
                if fits(candidate, position + 1, &short) {
                    stack.push((candidate, position + 1, possible(candidate, mask)));
                }
            }
        }
    }
    best
}

fn block_bound(
    core: Layers,
    others: &[Layers],
    near: usize,
    strip: usize,
    cap: i32,
    base: i32,
    extra: &[u32; WIDTH],
) -> i32 {
    let right = side_scores(core, others, near, strip, cap, base, extra);
    let other_left: Vec<_> = others
        .iter()
        .map(|&v| v.map(|u| u.reverse_bits() >> (64 - span(v))))
        .collect();
    let left = side_scores(
        core.map(|u| u.reverse_bits() >> (64 - WIDTH)),
        &other_left,
        near,
        strip,
        cap,
        base,
        extra,
    );
    let mut best = i32::MIN;
    for (i, &x) in left.iter().enumerate().take(near + 1) {
        for (j, &y) in right.iter().enumerate().take(near + 1) {
            if i == 0 || i != j {
                best = best.max(x + y);
            }
        }
    }
    best - spine_score(fold(core), base, cap - 1)
}

fn base_numerator(cap: i32, base: i32, cover: i32) -> i32 {
    let centers = (WIDTH..=2 * RADIUS)
        .map(|d| (cap - 1).min(2 * (2 * RADIUS + 1 - d) as i32))
        .sum::<i32>();
    3 * base * TOTAL_MASS as i32 + 4 * centers - 8 + 3 * cover
}

fn triple_score(layers: [Layers; 3], cap: usize, seven: &[Layers]) -> i32 {
    let [x, y, z] = layers;
    let cap = cap as i32;
    let base = if cap == 7 { 7 } else { cap + 1 };
    let extra = seven
        .first()
        .map_or([0; WIDTH], |&v| std::array::from_fn(|d| same_layer(v, d)));
    let cover = if cap == 7 { 7 } else { 0 };
    let first = block_bound(x, &[y, z], 2, 8, cap, base, &extra);
    let last = |middle, last| {
        block_bound(middle, &[last, x], 1, 8, cap, base, &extra)
            + block_bound(last, &[x, middle], 0, cap as usize, cap, base, &extra)
    };
    (base_numerator(cap, base, cover) + first + last(y, z).max(last(z, y))).div_euclid(3)
}

fn certify_seven(fixed: [Layers; 3], seven: &[Layers]) {
    assert_eq!(seven.len(), 2);
    // Both possible windows spend the same short-lag vector. The first
    // retained lift may therefore supply that vector to each block bound.
    assert!((1..WIDTH).all(|d| same_layer(seven[0], d) == same_layer(seven[1], d)));
    let remainder: [u32; WIDTH] = std::array::from_fn(|d| {
        binary_budget(d) - fixed.iter().map(|&v| same_layer(v, d)).sum::<u32>()
    });
    for &left in seven {
        for &right in seven {
            assert!(!separated_cross(left, right, WIDTH));
            for shift in 1..=2 * RADIUS {
                for b in [right, [right[1], right[0]]] {
                    if shift < WIDTH {
                        let mask = (1 << (WIDTH - shift)) - 1;
                        if (0..2).any(|i| left[i] >> shift != b[i] & mask) {
                            continue;
                        }
                    }
                    let merged = std::array::from_fn(|i| left[i] | (b[i] << shift));
                    assert!(!fits(merged, WIDTH + shift, &remainder));
                }
            }
        }
    }
}

pub(super) fn verify_triples() {
    let eight = family(8);
    let other: Vec<_> = (5..=7).rev().map(|h| (h, family(h))).collect();
    let mut anchors = 0;
    let mut pairs = 0;
    let mut total = 0;
    let mut caps = [0; 9];
    let mut worst = [0; 9];
    let mut joint_lifts = 0;
    for (a, xs) in &eight {
        if *a > a.reverse(span(xs[0])) {
            continue;
        }
        anchors += 1;
        let admissible: Vec<_> = eight
            .iter()
            .filter(|(b, ys)| {
                separated_from_block(*a, *b)
                    && xs
                        .iter()
                        .any(|&x| ys.iter().any(|&y| compatible(&[x], y, WIDTH)))
            })
            .collect();
        pairs += admissible.len();
        for (i, (b, ys)) in admissible.iter().copied().enumerate() {
            for &(c, zs) in &admissible[..i] {
                if !separated_from_block(*b, *c) {
                    continue;
                }
                let mut cap = 0;
                for &x in xs {
                    for &y in ys {
                        if !compatible(&[x], y, WIDTH) {
                            continue;
                        }
                        for &z in zs {
                            if !compatible(&[x, y], z, WIDTH) {
                                continue;
                            }
                            let fixed = [x, y, z];
                            joint_lifts += 1;
                            let accepts = |w: &Word| {
                                [*a, *b, *c]
                                    .into_iter()
                                    .all(|f| separated_from_block(f, *w))
                            };
                            // A repeated compact shape would violate the cross
                            // budget at zero alignment, including after a layer swap.
                            assert!(!admissible.iter().any(|(w, ws)| {
                                accepts(w) && ws.iter().any(|&v| compatible(&fixed, v, WIDTH))
                            }));
                            let mut h = 4;
                            let mut sevens = Vec::new();
                            for &(test, ref words) in &other {
                                if test == 7 {
                                    for (w, ws) in words {
                                        if accepts(w) {
                                            sevens.extend(
                                                ws.iter()
                                                    .copied()
                                                    .filter(|&v| compatible(&fixed, v, WIDTH)),
                                            );
                                        }
                                    }
                                    if !sevens.is_empty() {
                                        certify_seven(fixed, &sevens);
                                        h = 7;
                                        break;
                                    }
                                } else if words.iter().any(|(w, ws)| {
                                    accepts(w) && ws.iter().any(|&v| compatible(&fixed, v, WIDTH))
                                }) {
                                    h = test as usize;
                                    break;
                                }
                            }
                            cap = cap.max(h);
                            let mut k = triple_score(fixed, h, &sevens);
                            if h == 7 {
                                k = k.max(triple_score(fixed, 6, &[]));
                            }
                            assert!(
                                k < REQUIRED_NEAR,
                                "{a:?} {b:?} {c:?} {fixed:?} cap={h} K={k}"
                            );
                            worst[h] = worst[h].max(k);
                        }
                    }
                }
                if cap > 0 {
                    total += 1;
                    caps[cap] += 1;
                }
            }
        }
        if anchors % 1000 == 0 {
            eprintln!("anchors={anchors} pairs={pairs} triples={total}");
        }
    }
    println!(
        "anchors={anchors} pairs={pairs} triples={total} lifts={joint_lifts} caps={caps:?} largest_bounds_by_lift_cap={worst:?}"
    );
    assert_eq!((anchors, pairs, total), (19883, 348933, 798));
    assert_eq!(&caps[4..], &[16, 371, 408, 3, 0]);
}
