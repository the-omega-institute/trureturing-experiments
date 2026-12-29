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

fn group_limit(fixed: [Layers; 2], candidates: &[Layers]) -> u32 {
    let mut groups = 0;
    let mut earlier: Vec<Vec<usize>> = Vec::new();
    for (i, &layer) in candidates.iter().enumerate() {
        groups = groups.max(1);
        let mut adjacent = Vec::new();
        for (j, &other) in candidates[..i].iter().enumerate() {
            if !compatible(&[fixed[0], fixed[1], layer], other, WIDTH) {
                continue;
            }
            groups = groups.max(2);
            if earlier[j].iter().copied().any(|k| {
                adjacent.binary_search(&k).is_ok()
                    && (1..WIDTH).all(|d| {
                        [fixed[0], fixed[1], layer, other, candidates[k]]
                            .into_iter()
                            .map(|v| same_layer(v, d))
                            .sum::<u32>()
                            <= binary_budget(d)
                    })
            }) {
                return 3;
            }
            adjacent.push(j);
        }
        earlier.push(adjacent);
    }
    groups
}

fn pair_score(fixed: [Layers; 2], cap: i32, base: i32) -> i32 {
    let [x, y] = fixed;
    let extra = [0; WIDTH];
    let first = block_bound(x, &[y], 1, 8, cap, base, &extra);
    let second = block_bound(y, &[x], 0, cap as usize, cap, base, &extra);
    (base_numerator(cap, base, 0) + first + second).div_euclid(3)
}

// The extreme windows of each group lie in the same remaining arc.
// Fill the possible gap and use their entire span to bound its mass.
fn reserved_pair_score(fixed: [Layers; 2], costs: &[u32; WIDTH]) -> i32 {
    let [x, y] = fixed;
    let first = block_bound(x, &[y], 1, 8, 7, 7, costs);
    let second = block_bound(y, &[x], 0, 7, 7, 7, costs);
    (base_numerator(7, 7, 0) + first + second).div_euclid(3)
}

// The first sevens of two greedy groups have disjoint occupied spans
// and all their cross distances are long. Reserve their internal short
// costs in both cuts before asking how much mass the two groups need.
fn two_group_score(fixed: [Layers; 2], sevens: &[Layers], raw: i32) -> i32 {
    let mut seen = std::collections::BTreeSet::new();
    let mut best = 0;
    for (i, &x) in sevens.iter().enumerate() {
        for &y in &sevens[..i] {
            if !compatible(&[fixed[0], fixed[1], x], y, WIDTH) {
                continue;
            }
            let costs = std::array::from_fn(|d| same_layer(x, d) + same_layer(y, d));
            if seen.insert(costs) {
                best = best.max(reserved_pair_score(fixed, &costs));
                if best >= raw {
                    return raw;
                }
            }
        }
    }
    best
}

fn cover_from_spans(fixed: [Layers; 2], sevens: &[Layers], groups: u32, need: u32) -> u32 {
    let mut shapes: Vec<_> = sevens.iter().copied().map(fold).collect();
    shapes.sort_unstable();
    shapes.dedup();
    let minimum = need.div_ceil(groups);
    let spans = spans(fold(fixed[0]), &shapes, 7, minimum);
    // If a group is lighter than the threshold, its mass is at most
    // minimum - 1 even though it was not enumerated.
    let mut best = minimum - 1;
    for w in spans {
        if w.mass() <= best {
            continue;
        }
        let length = (u64::BITS - w.occupied.leading_zeros()) as usize;
        if find_binary_lift(w, length, |layers| compatible(&fixed, layers, length)) {
            best = w.mass();
        }
    }
    groups * best
}

pub(super) fn verify_pairs(start: usize, limit: usize) {
    // The three-window exclusion applies first, even to pairs whose
    // lift test alone admits a third eight. Thus the remaining arcs
    // have cap at most seven for every first-second pair.
    let eight = family(8);
    let others: Vec<_> = (5..=7).rev().map(|h| (h, family(h))).collect();
    let mut anchors = 0;
    let mut pairs = 0;
    let mut cap_counts = [0; 9];
    let mut worst = [0; 9];
    let mut remain = [0; 9];
    let mut lifted = 0;
    let mut third_eight = 0;
    let mut refined = 0;
    let mut group_counts = [0; 4];
    let mut cheap = 0;
    let mut paired_spans = 0;
    for (a, xs) in &eight {
        if *a > a.reverse(span(xs[0])) {
            continue;
        }
        anchors += 1;
        if anchors < start {
            continue;
        }
        for (b, ys) in &eight {
            if !separated_from_block(*a, *b) {
                continue;
            }
            let mut joint = Vec::new();
            for &x in xs {
                for &y in ys {
                    if compatible(&[x], y, WIDTH) {
                        joint.push([x, y]);
                    }
                }
            }
            if joint.is_empty() {
                continue;
            }
            pairs += 1;
            let accepts = |w: &Word| separated_from_block(*a, *w) && separated_from_block(*b, *w);
            if eight.iter().any(|(w, ls)| {
                accepts(w)
                    && ls
                        .iter()
                        .any(|&v| joint.iter().any(|fixed| compatible(fixed, v, WIDTH)))
            }) {
                third_eight += 1;
            }
            let cap = others
                .iter()
                .find(|(_, words)| {
                    words.iter().any(|(w, ls)| {
                        accepts(w)
                            && ls
                                .iter()
                                .any(|&v| joint.iter().any(|fixed| compatible(fixed, v, WIDTH)))
                    })
                })
                .map_or(4, |(h, _)| *h as i32);
            cap_counts[cap as usize] += 1;
            for fixed in joint {
                lifted += 1;
                let base = if cap == 7 { 7 } else { cap + 1 };
                let mut k = pair_score(fixed, cap, base);
                if cap == 7 && k >= 514 {
                    let raw = k;
                    let mut sevens = Vec::new();
                    for (w, ls) in &others[0].1 {
                        if accepts(w) {
                            sevens.extend(
                                ls.iter().copied().filter(|&v| compatible(&fixed, v, WIDTH)),
                            );
                        }
                    }
                    let groups = group_limit(fixed, &sevens);
                    group_counts[groups as usize] += 1;
                    let initial_cover = 42.min(21 * groups as i32);
                    if raw + initial_cover < REQUIRED_NEAR {
                        k = raw + initial_cover;
                        cheap += 1;
                    } else if groups <= 2 && raw < 556 {
                        let needed = (556 - raw) as u32;
                        let cover = cover_from_spans(fixed, &sevens, groups, needed);
                        k = raw + cover as i32;
                        if k >= REQUIRED_NEAR {
                            let minimum = needed.saturating_sub(21 * (groups - 1));
                            let candidates = sub_span_candidates(fixed, &sevens, minimum);
                            let single = candidates.iter().any(|span| {
                                span.mass >= needed
                                    && reserved_pair_score(fixed, &span.cost) + span.mass as i32
                                        >= REQUIRED_NEAR
                            });
                            let pair = if !single && groups == 2 {
                                paired_spans += 1;
                                let score = two_group_score(fixed, &sevens, raw);
                                let target = (REQUIRED_NEAR - score) as u32;
                                can_reach_cover(fixed, &candidates, target)
                            } else {
                                false
                            };
                            if !single && !pair {
                                k = REQUIRED_NEAR - 1;
                            }
                        }
                        refined += 1;
                    } else {
                        k = raw + initial_cover;
                    }

                    // If seven does not actually occur, the cap-six case
                    // has the same rank baseline and weaker center charges.
                } else if cap == 7 {
                    k += 42;
                }
                worst[cap as usize] = worst[cap as usize].max(k);
                if k >= 556 {
                    remain[cap as usize] += 1;
                    println!("open {a:?} {b:?} {fixed:?} cap={cap} K={k}");
                }
            }
        }
        if anchors % 100 == 0 {
            eprintln!(
                "anchors={anchors} pairs={pairs} lifts={lifted} groups={group_counts:?} third_eight={third_eight} cheap={cheap} refined={refined} paired_spans={paired_spans} open={remain:?} worst={worst:?}"
            );
        }
        if anchors >= limit {
            break;
        }
    }
    assert_eq!(anchors, limit);
    println!(
        "from={start} through={anchors} pairs={pairs} third_eight={third_eight} caps={cap_counts:?} lifts={lifted} groups={group_counts:?} cheap={cheap} refined={refined} paired_spans={paired_spans} open={remain:?} worst={worst:?}"
    );
    if start == 1 && limit == 19883 {
        assert_eq!((pairs, third_eight), (348933, 1041));
    }
    assert_eq!(remain, [0; 9]);
}

#[derive(Clone)]
struct Span {
    bits: Layers,
    length: usize,
    mass: u32,
    cost: [u32; WIDTH],
}

fn sub_span_candidates(fixed: [Layers; 2], sevens: &[Layers], minimum: u32) -> Vec<Span> {
    let mut shapes: Vec<_> = sevens.iter().copied().map(fold).collect();
    shapes.sort_unstable();
    shapes.dedup();
    let mut result = Vec::new();
    for w in spans(fold(fixed[0]), &shapes, 7, minimum) {
        let length = (u64::BITS - w.occupied.leading_zeros()) as usize;
        find_binary_lift(w, length, |layers| {
            if compatible(&fixed, layers, length) {
                result.push(Span {
                    bits: layers,
                    length,
                    mass: w.mass(),
                    cost: std::array::from_fn(|d| same_layer(layers, d)),
                });
            }
            false
        });
    }
    result.sort_unstable_by_key(|s| std::cmp::Reverse(s.mass));
    result
}

fn can_reach_cover(fixed: [Layers; 2], candidates: &[Span], needed: u32) -> bool {
    let remainder: [u32; WIDTH] = std::array::from_fn(|d| {
        binary_budget(d) - same_layer(fixed[0], d) - same_layer(fixed[1], d)
    });
    let long_remainder: [u32; BLOCK_LENGTH] = std::array::from_fn(|d| {
        if d < WIDTH {
            return 4;
        }
        4 - fold(fixed[0]).product(d) - fold(fixed[1]).product(d)
    });
    // For distinct arcs, or at least thirteen empty sites between
    // occupied spans, every alignment uses a long lag. Otherwise
    // test the actual union, with any shared sites counted once.
    let far = |l: &Span, r: &Span| {
        // Use u128 so every alignment of two forty-site spans fits.
        (-(r.length as i32 - 1)..l.length as i32).all(|offset| {
            let [a, b] = l.bits.map(|u| u128::from(u) << (-offset).max(0));
            let [c, d] = r.bits.map(|u| u128::from(u) << offset.max(0));
            (a & c).count_ones() + (b & d).count_ones() <= 2
                && (a & d).count_ones() + (b & c).count_ones() <= 2
        })
    };
    let joint = |l: &Span, r: &Span| {
        for offset in (2 * RADIUS + 1)..l.length + RADIUS {
            let overlap = l.length.saturating_sub(offset).min(r.length);
            let mask = (1 << overlap) - 1;
            for bits in [r.bits, [r.bits[1], r.bits[0]]] {
                if (0..2).any(|i| (l.bits[i] >> offset) & mask != bits[i] & mask) {
                    continue;
                }
                let duplicate = (0..2).map(|i| (bits[i] & mask).count_ones()).sum::<u32>();
                if l.mass + r.mass - duplicate < needed {
                    continue;
                }
                let [a, b] =
                    std::array::from_fn(|i| u128::from(l.bits[i]) | u128::from(bits[i]) << offset);
                let mut ok = true;
                for d in 1..l.length.max(offset + r.length) {
                    let same = (a & (a >> d)).count_ones() + (b & (b >> d)).count_ones();
                    if d < WIDTH {
                        ok &= same <= remainder[d];
                    } else {
                        let cross = (a & (b >> d)).count_ones() + (b & (a >> d)).count_ones();
                        ok &= same <= 2 && cross <= 2;
                        if let Some(&cap) = long_remainder.get(d) {
                            ok &= same + cross <= cap;
                        }
                    }
                    if !ok {
                        break;
                    }
                }
                if ok {
                    return true;
                }
            }
        }
        false
    };
    // When two groups can be present, the chosen first starts differ
    // by at least 27. Each span weighs at most 21. Every span in a
    // pair reaching the threshold thus has mass at least needed - 21.
    for l in candidates {
        if l.mass + candidates.first().map_or(0, |r| r.mass) < needed {
            break;
        }
        for r in candidates {
            if l.mass + r.mass < needed {
                break;
            }
            let separated_ok = (1..WIDTH).all(|d| l.cost[d] + r.cost[d] <= remainder[d])
                && (WIDTH..BLOCK_LENGTH).all(|d| {
                    fold(l.bits).product(d) + fold(r.bits).product(d) <= long_remainder[d]
                })
                && far(l, r);
            if separated_ok || joint(l, r) {
                return true;
            }
        }
    }
    false
}
