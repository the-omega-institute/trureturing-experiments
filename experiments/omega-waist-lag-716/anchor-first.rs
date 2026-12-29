const WIDTH: usize = 13;
const MARGIN: usize = WIDTH - 1;
const WEIGHT: u32 = 58;
const REQUIRED: u32 = 548;

mod short_leg_budget {
    include!("short-leg-budget.rs");
}

#[derive(Clone, Copy, Debug, Default)]
struct Word {
    positive: u64,
    double: u64,
}

impl Word {
    fn from_ternary(mut value: u32, width: usize) -> Self {
        let mut word = Self {
            positive: 0,
            double: 0,
        };
        for position in 0..width {
            let digit = value % 3;
            if digit > 0 {
                word.positive |= 1 << position;
            }
            if digit == 2 {
                word.double |= 1 << position;
            }
            value /= 3;
        }
        word
    }

    fn mass(self) -> u32 {
        self.positive.count_ones() + self.double.count_ones()
    }

    fn shifted(self, offset: usize) -> Self {
        Self {
            positive: self.positive << offset,
            double: self.double << offset,
        }
    }

    fn shr(self, offset: usize) -> Self {
        Self {
            positive: self.positive >> offset,
            double: self.double >> offset,
        }
    }

    fn prefix(self, width: usize) -> Self {
        let mask = (1 << width) - 1;
        Self {
            positive: self.positive & mask,
            double: self.double & mask,
        }
    }

    fn reverse(self, width: usize) -> Self {
        Self {
            positive: self.positive.reverse_bits() >> (64 - width),
            double: self.double.reverse_bits() >> (64 - width),
        }
    }

    fn join(self, other: Self) -> Self {
        debug_assert_eq!(self.positive & other.positive, 0);
        Self {
            positive: self.positive | other.positive,
            double: self.double | other.double,
        }
    }

    fn product(self, other: Self) -> u32 {
        (self.positive & other.positive).count_ones()
            + (self.double & other.positive).count_ones()
            + (self.positive & other.double).count_ones()
            + (self.double & other.double).count_ones()
    }

    fn overlap_lower(self, other: Self) -> u32 {
        (self.double & other.positive).count_ones() + (self.positive & other.double).count_ones()
    }
}

const fn binary_overlap(lag: usize) -> u32 {
    30 - 4 * (if lag < 7 { lag } else { 7 }) as u32
}

fn has_earlier_support_representative(anchor: Word) -> bool {
    // Advance past empty leading sites. This retains all copies and a
    // maximal window cannot gain any additional copies at its other end.
    if anchor.positive & 1 == 0 {
        return true;
    }
    let span = (u64::BITS - anchor.positive.leading_zeros()) as usize;
    if span == WIDTH {
        return false;
    }
    // Reflect the occupied span, then put it at the start of a window.
    // The padded words are both canonical under full-width reflection
    // because their highest occupied site precedes the last site.
    let reflected = anchor.reverse(span);
    ternary_before(reflected, anchor)
}

fn ternary_before(first: Word, second: Word) -> bool {
    let different = (first.positive ^ second.positive) | (first.double ^ second.double);
    if different == 0 {
        return false;
    }
    let bit = (u64::BITS - 1 - different.leading_zeros()) as usize;
    digit(first, bit) < digit(second, bit)
}

fn has_earlier_maximum_mass_window(block: Word, length: usize, anchor: Word, mass: u32) -> bool {
    (0..=length - WIDTH).any(|start| {
        let word = block.shr(start).prefix(WIDTH);
        if word.mass() != mass {
            return false;
        }
        let reverse = word.reverse(WIDTH);
        let representative = if (word.positive, word.double) < (reverse.positive, reverse.double) {
            word
        } else {
            reverse
        };
        ternary_before(representative, anchor)
    })
}

fn valid(word: Word, length: usize, cap: u32) -> bool {
    for lag in WIDTH..length {
        if word.product(word.shr(lag)) > 4 {
            return false;
        }
    }
    for lag in 1..WIDTH {
        if word.overlap_lower(word.shr(lag)) > binary_overlap(lag) {
            return false;
        }
    }
    (0..=length - WIDTH).all(|start| word.shr(start).prefix(WIDTH).mass() <= cap)
}

fn caps(anchor: Word, words: &[(Word, u32)], bound: u32) -> [u32; WIDTH] {
    let mut caps = [0; WIDTH];
    for &(word, mass) in words {
        if mass > bound {
            continue;
        }
        let mut latest = 2 * WIDTH - 1;
        for offset in -(MARGIN as isize)..=MARGIN as isize {
            let (a, b) = if offset < 0 {
                (anchor, word.shifted((-offset) as usize))
            } else {
                (anchor.shifted(offset as usize), word)
            };
            if a.product(b) > 4 {
                latest = latest.min((MARGIN as isize - offset) as usize);
            }
            let lower = a.overlap_lower(b);
            if lower > 2 {
                latest = latest.min((((30 - lower) / 4) as isize - offset).max(0) as usize);
            }
            if latest < WIDTH {
                break;
            }
        }
        for start in WIDTH..=latest {
            caps[start - WIDTH] = caps[start - WIDTH].max(mass);
        }
    }
    caps
}

fn caps_descending(anchor: Word, words: &[(Word, u32)], bound: u32) -> [u32; WIDTH] {
    let mut caps = [0; WIDTH];
    let mut assigned = 0;
    for &(word, mass) in words {
        if mass > bound {
            continue;
        }
        let required = WIDTH + assigned;
        let mut latest = 2 * WIDTH - 1;
        for step in 0..2 * WIDTH - 1 {
            let distance = (step.div_ceil(2)) as isize;
            let offset = if step % 2 == 0 { -distance } else { distance };
            let (a, b) = if offset < 0 {
                (anchor, word.shifted((-offset) as usize))
            } else {
                (anchor.shifted(offset as usize), word)
            };
            if a.product(b) > 4 {
                latest = latest.min((MARGIN as isize - offset) as usize);
            }
            let lower = a.overlap_lower(b);
            if lower > 2 {
                latest = latest.min((((30 - lower) / 4) as isize - offset).max(0) as usize);
            }
            if latest < required {
                break;
            }
        }
        if latest >= required {
            let through = latest - WIDTH + 1;
            caps[assigned..through].fill(mass);
            assigned = through;
            if assigned == WIDTH {
                break;
            }
        }
    }
    caps
}

fn excess(caps: &[u32; WIDTH]) -> u32 {
    let global = caps[WIDTH - 1];
    let mut mass_left = caps[WIDTH - 2];
    let mut total = 0;
    for &cap in &caps[..MARGIN] {
        let assigned = mass_left.min(2);
        total += (cap - global) * assigned;
        mass_left -= assigned;
    }
    total
}

#[derive(Clone, Copy)]
struct Margin {
    word: Word,
    mixed: u32,
    excess: u32,
}

fn margins(anchor: Word, strips: &[Word], caps: &[u32; WIDTH], bound: u32) -> Vec<Margin> {
    let far = excess(caps);
    let joined_anchor = anchor.shifted(MARGIN);
    let mut result = Vec::new();
    for &word in strips {
        let mass = word.mass();
        if mass > caps[0] || !valid(joined_anchor.join(word), WIDTH + MARGIN, bound) {
            continue;
        }
        let mixed = (1..WIDTH)
            .map(|lag| word.product(joined_anchor.shr(lag)))
            .sum();
        let excess = (caps[0] - caps[WIDTH - 1]) * mass + far;
        result.push(Margin {
            word,
            mixed,
            excess,
        });
    }
    result
}

// The possible centers of a distant exterior pair lie in a ten-site
// window with each of its endpoints. An improvement over the far cap
// can only arise when both endpoint windows begin near the same margin.
fn far_compatible(first: Word, second: Word) -> bool {
    (0..WIDTH)
        .all(|d| first.product(second.shifted(d)) <= 4 && second.product(first.shifted(d)) <= 4)
}

fn far_window_mass(
    anchor: Word,
    words: &[(Word, u32)],
    global: u32,
    exterior_cap: u32,
) -> Option<u32> {
    if global < 5 {
        return None;
    }
    let compatible: Vec<_> = words
        .iter()
        .filter_map(|&(word, mass)| {
            (mass == global && far_compatible(anchor, word)).then_some(word)
        })
        .collect();
    assert!(!compatible.is_empty());
    if compatible.iter().enumerate().any(|(i, &word)| {
        compatible[i + 1..]
            .iter()
            .any(|&other| far_compatible(word, other))
    }) {
        return None;
    }
    // The starts of distant maximum-mass windows differ by at most 24.
    // Their union lies in 37 sites and has at most 4(37-13) distant
    // pairs of copies, so the rank-separation bound gives cap + 13.
    Some(exterior_cap + 13)
}

fn digit(word: Word, index: usize) -> i32 {
    word.shr(index).prefix(1).mass() as i32
}

fn can_append(prefix: Word, position: usize, value: u32, bound: u32) -> bool {
    if prefix.shr(position + 1 - WIDTH).mass() + value > bound {
        return false;
    }
    let mut occupied = prefix.positive;
    while occupied != 0 {
        let previous = occupied.trailing_zeros() as usize;
        occupied &= occupied - 1;
        let lag = position - previous;
        let previous_mass = digit(prefix, previous) as u32;
        let shifted = prefix.shr(lag);
        if lag >= WIDTH {
            if prefix.product(shifted) + value * previous_mass > 4 {
                return false;
            }
        } else if prefix.overlap_lower(shifted) + (value + previous_mass).saturating_sub(2)
            > binary_overlap(lag)
        {
            return false;
        }
    }
    true
}

fn exact_side_options(
    anchor: Word,
    margin: &Margin,
    caps: &[u32; WIDTH],
    rank_baseline: u32,
    center_caps: &[u32; MARGIN],
    bound: u32,
) -> Vec<(i32, Word)> {
    let start = anchor.join(margin.word.reverse(MARGIN).shifted(WIDTH));
    debug_assert!(valid(start, 2 * WIDTH - 1, bound));
    let mut candidates = vec![start];
    for i in 0..MARGIN {
        let position = 2 * WIDTH - 1 + i;
        let mut next = Vec::new();
        for prefix in candidates {
            let suffix_mass = prefix.shr(position - MARGIN).prefix(MARGIN).mass();
            if suffix_mass > caps[i] {
                continue;
            }
            // Appending zero retains every pair count and any new window
            // has at most the mass of the previous last window.
            next.push(prefix);
            for value in 1..=2.min(caps[i] - suffix_mass) {
                if !can_append(prefix, position, value, bound) {
                    break;
                }
                next.push(prefix.join(Word::from_ternary(value, 1).shifted(position)));
            }
        }
        candidates = next;
    }

    let mut possibilities = Vec::new();
    for extended in candidates {
        let mut prefix = [0; 3 * WIDTH - 1];
        for i in 0..3 * WIDTH - 2 {
            prefix[i + 1] = prefix[i] + digit(extended, i);
        }
        let window_masses: [i32; MARGIN] =
            std::array::from_fn(|i| prefix[2 * WIDTH + i] - prefix[WIDTH + i]);
        debug_assert!(window_masses.iter().zip(caps).all(|(&mass, &cap)| mass <= cap as i32));
        let mut excess = 0;
        for x in WIDTH..3 * WIDTH - 2 {
            let first_start = (x + 1).saturating_sub(WIDTH).max(WIDTH);
            let last_start = x.min(2 * WIDTH - 2);
            let mut cap = rank_baseline as i32;
            for s in first_start..=last_start {
                cap = cap.max(window_masses[s - WIDTH]);
            }
            excess += 2 * digit(extended, x) * (cap - rank_baseline as i32);
        }
        for y in 2 * WIDTH - 1..3 * WIDTH - 2 {
            let value = digit(extended, y);
            if value == 0 {
                continue;
            }
            for (i, &baseline) in center_caps.iter().enumerate() {
                let distance = WIDTH + i;
                let x = y - distance;
                let product = value * digit(extended, x);
                let center_delta = if x < WIDTH {
                    -(baseline as i32)
                } else {
                    prefix[x + WIDTH] - prefix[y + 1 - WIDTH] - baseline as i32
                };
                excess += product * center_delta;
            }
        }
        possibilities.push((excess, extended));
    }
    possibilities
}

fn compatible_cluster(anchor: Word, cluster: Word, length: usize) -> bool {
    (0..length).all(|i| anchor.shifted(i).product(cluster) <= 4)
        && (1..WIDTH).all(|i| anchor.product(cluster.shifted(i)) <= 4)
}

fn exact_far_mass(anchor: Word, words: &[(Word, u32)], global: u32) -> u32 {
    let far_words: Vec<_> = words
        .iter()
        .filter_map(|&(word, mass)| {
            (mass == global && far_compatible(anchor, word)).then_some(word)
        })
        .collect();
    let mut best = 2 * global;
    for distance in WIDTH..2 * WIDTH - 1 {
        let gap_len = distance - WIDTH;
        if 2 * global + 2 * gap_len as u32 <= best {
            continue;
        }
        for &first in &far_words {
            'pair: for &last in &far_words {
                let endpoints = first.join(last.shifted(distance));
                if !valid(endpoints, distance + WIDTH, global)
                    || !compatible_cluster(anchor, endpoints, distance + WIDTH)
                {
                    continue 'pair;
                }
                for value in 1..3_u32.pow(gap_len as u32) {
                    let gap = Word::from_ternary(value, gap_len);
                    let mass = 2 * global + gap.mass();
                    if mass <= best {
                        continue;
                    }
                    let block = endpoints.join(gap.shifted(WIDTH));
                    if valid(block, distance + WIDTH, global)
                        && compatible_cluster(anchor, block, distance + WIDTH)
                    {
                        best = mass;
                    }
                }
            }
        }
    }
    best
}

fn local_lift_exists(word: Word, length: usize) -> bool {
    let singletons = word.positive ^ word.double;
    let sites: Vec<_> = (0..length).filter(|&i| singletons & (1_u64 << i) != 0).collect();
    let mut same = vec![0; length];
    let mut different = vec![0; length];
    let mut parity_rows = [(0_u64, false); u64::BITS as usize];
    for d in 1..length {
        let shifted = word.shr(d);
        let lower = word.overlap_lower(shifted);
        same[d] = lower;
        different[d] = lower;
        if d < WIDTH || word.product(shifted) != 4 {
            continue;
        }
        // Folded overlap four forces exactly two opposite-layer pairs.
        // Each aligned singleton pair contributes the XOR of its two bits.
        let pairs = singletons & (singletons >> d);
        let mut row = pairs ^ (pairs << d);
        let mut rhs = lower % 2 != 0;
        while row != 0 {
            let pivot = (u64::BITS - 1 - row.leading_zeros()) as usize;
            let (existing, value) = parity_rows[pivot];
            if existing == 0 {
                parity_rows[pivot] = (row, rhs);
                break;
            }
            row ^= existing;
            rhs ^= value;
        }
        if row == 0 && rhs {
            return false;
        }
    }

    fn choose(
        sites: &[usize],
        assignment: u64,
        parity_rows: &[(u64, bool); u64::BITS as usize],
        position: usize,
        same: &mut [u32],
        different: &mut [u32],
    ) -> bool {
        if position == sites.len() {
            return true;
        }
        let x = sites[position];
        let (row, rhs) = parity_rows[x];
        let forced = rhs ^ ((assignment & row).count_ones() % 2 != 0);
        let values = if row != 0 {
            std::slice::from_ref(&forced)
        } else if position == 0 {
            &[false][..]
        } else {
            &[false, true][..]
        };
        for &value in values {
            let mut valid = true;
            for &prior in &sites[..position] {
                let d = x - prior;
                if value == (assignment & (1_u64 << prior) != 0) {
                    same[d] += 1;
                    valid &= same[d] <= binary_overlap(d);
                } else {
                    different[d] += 1;
                    valid &= d < WIDTH || different[d] <= 2;
                }
            }
            let next = assignment | (u64::from(value) << x);
            if valid && choose(sites, next, parity_rows, position + 1, same, different) {
                return true;
            }
            for &prior in &sites[..position] {
                let d = x - prior;
                if value == (assignment & (1_u64 << prior) != 0) {
                    same[d] -= 1;
                } else {
                    different[d] -= 1;
                }
            }
        }
        false
    }
    choose(
        &sites,
        0,
        &parity_rows,
        0,
        &mut same,
        &mut different,
    )
}

fn full_far_cap(joined: Word, length: usize, words_by_mass: &[Vec<(Word, &[Lift])>], anchor_cap: u32) -> u32 {
    (1..=anchor_cap)
        .rev()
        .find(|&mass| {
            words_by_mass[mass as usize]
                .iter()
                .any(|&(word, _)| compatible_cluster(word, joined, length))
        })
        .unwrap_or(0)
}

const FULL_LENGTH: usize = WIDTH + 4 * MARGIN;
const END_LENGTH: usize = 2 * MARGIN;
const JOIN_LENGTH: usize = FULL_LENGTH + END_LENGTH;

fn full_near_total(word: Word, length: usize) -> i32 {
    word.product(word.prefix(length)) as i32
        + 2 * (1..WIDTH)
            .map(|d| word.product(word.shr(d)) as i32)
            .sum::<i32>()
}

struct EndSearch {
    site: [i32; JOIN_LENGTH],
    long: [i32; JOIN_LENGTH],
    short: [i32; WIDTH],
    singleton_caps: [i32; END_LENGTH],
    full_width_cap: i32,
    external_cap: i32,
    far_cap: i32,
    base: i32,
    center: [i32; MARGIN],
    budget: i32,
    occupied: Vec<usize>,
    mixed_coefficient: [i32; END_LENGTH],
    cross_penalty: [i32; END_LENGTH],
    best: [i32; 4],
    count: usize,
}

#[derive(Clone, Copy, Default)]
struct EndScore {
    word: Word,
    linear: i32,
    correction: i32,
}

struct EndScoreCeilings {
    site: [[i32; 4]; END_LENGTH],
    suffix: [[[i32; 4]; 2 * MARGIN + 1]; END_LENGTH + 1],
}

impl EndScoreCeilings {
    fn new(end: &EndSearch) -> Self {
        let by_slope: [[i32; END_LENGTH]; 4] = std::array::from_fn(|index| {
            let slope = index as i32 + 1;
            let static_scores = end.relaxed_site_scores(slope, &end.cross_penalty);
            if end.external_cap != end.far_cap {
                return static_scores;
            }
            // The rank inequality for exact centers can be paid for by
            // the exterior long-pair correction, when all end windows
            // have the same cap. This is a second bound on the whole score.
            let rank_scores = std::array::from_fn(|position| {
                slope * (end.far_cap - end.base + 2 * end.mixed_coefficient[position])
                    - end.cross_penalty[position]
            });
            let ceiling = |scores: &[i32; END_LENGTH]| -> i32 {
                [(0..MARGIN, end.external_cap), (MARGIN..END_LENGTH, end.far_cap)]
                    .into_iter().map(|(range, cap)| {
                        let mut copies = Vec::new();
                        for position in range {
                            if scores[position] > 0 {
                                copies.extend(std::iter::repeat_n(scores[position], end.singleton_caps[position] as usize));
                            }
                        }
                        copies.sort_unstable_by(|a, b| b.cmp(a));
                        copies.into_iter().take(cap as usize).sum::<i32>()
                    }).sum()
            };
            if ceiling(&rank_scores) < ceiling(&static_scores) {
                rank_scores
            } else {
                static_scores
            }
        });
        let site: [[i32; 4]; END_LENGTH] = std::array::from_fn(|position| {
            std::array::from_fn(|index| by_slope[index][position])
        });
        let mut suffix = [[[0; 4]; 2 * MARGIN + 1]; END_LENGTH + 1];
        for position in (0..END_LENGTH).rev() {
            // Stop each table at the end of its own twelve-site half.
            let following = if position + 1 == MARGIN { END_LENGTH } else { position + 1 };
            let slots = end.singleton_caps[position] as usize;
            for capacity in 1..=2 * MARGIN {
                let mut best = suffix[following][capacity];
                for added in 1..=slots.min(capacity) {
                    for (index, bound) in best.iter_mut().enumerate() {
                        *bound = (*bound).max(
                            added as i32 * site[position][index]
                                + suffix[following][capacity - added][index],
                        );
                    }
                }
                suffix[position][capacity] = best;
            }
        }
        Self { site, suffix }
    }

    fn can_improve(
        &self,
        position: usize,
        early_capacity: usize,
        late_capacity: usize,
        assigned: [i32; 4],
        best: [i32; 4],
    ) -> bool {
        let early = if position < MARGIN { self.suffix[position][early_capacity] } else { [0; 4] };
        let late = self.suffix[position.max(MARGIN)][late_capacity];
        (0..4).any(|index| assigned[index] + early[index] + late[index] > best[index])
    }
}

impl EndSearch {
    fn new(
        word: Word,
        full_width_cap: i32,
        external_cap: i32,
        base: i32,
        far: i32,
        budget: i32,
    ) -> Self {
        let mut side = Self {
            site: [0; JOIN_LENGTH],
            long: [0; JOIN_LENGTH],
            short: [0; WIDTH],
            singleton_caps: [2; END_LENGTH],
            full_width_cap,
            external_cap,
            far_cap: far,
            base,
            center: std::array::from_fn(|i| (far - 1).min((2 * (MARGIN - i)) as i32)),
            budget,
            occupied: Vec::with_capacity(JOIN_LENGTH),
            mixed_coefficient: [0; END_LENGTH],
            cross_penalty: [0; END_LENGTH],
            best: [i32::MIN / 4; 4],
            count: 0,
        };
        for i in 0..FULL_LENGTH {
            side.site[i] = digit(word, i);
            if side.site[i] > 0 {
                side.occupied.push(i);
            }
        }
        for d in 1..WIDTH {
            side.short[d] = word.overlap_lower(word.shr(d)) as i32;
        }
        for d in WIDTH..FULL_LENGTH {
            side.long[d] = word.product(word.shr(d)) as i32;
        }
        for i in FULL_LENGTH..JOIN_LENGTH {
            side.mixed_coefficient[i - FULL_LENGTH] = (1..WIDTH)
                .filter_map(|d| (i - d < FULL_LENGTH).then_some(side.site[i - d]))
                .sum();
            side.cross_penalty[i - FULL_LENGTH] = (WIDTH..=2 * MARGIN)
                .filter_map(|d| {
                    (i - d < FULL_LENGTH).then_some(side.site[i - d] * side.center[d - WIDTH])
                })
                .sum();
            for v in (1..=2).rev() {
                if (0..FULL_LENGTH).all(|j| {
                    let lag = i - j;
                    if lag < WIDTH {
                        side.short[lag] + (v + side.site[j] - 2).max(0)
                            <= binary_overlap(lag) as i32
                    } else {
                        side.long[lag] + v * side.site[j] <= 4
                    }
                }) {
                    side.singleton_caps[i - FULL_LENGTH] = v;
                    break;
                }
                side.singleton_caps[i - FULL_LENGTH] = 0;
            }
        }
        side
    }

    fn visit(&mut self) {
        // With a uniform exterior cap, each long pair's correction pays for
        // every exact center it can serve. Without mixed near pairs there is
        // then no positive score, and the empty end attains zero.
        let uniform_cap_without_mixed_pairs = self.base == self.external_cap
            && self.base == self.far_cap
            && self.mixed_coefficient.iter().all(|&overlap| overlap == 0);
        if uniform_cap_without_mixed_pairs
            || (1..=4).all(|slope| self.relaxed_copy_scores(slope, &self.cross_penalty).is_empty()) {
            // The empty end attains all four zero ceilings.
            self.best = [0; 4];
            self.count += 1;
            return;
        }
        let ceilings = EndScoreCeilings::new(self);
        self.visit_occupied(FULL_LENGTH, 0, 0, EndScore::default(), Some(&ceilings), [0; 4]);
    }

    fn relaxed_site_scores(&self, slope: i32, cross_penalties: &[i32; END_LENGTH]) -> [i32; END_LENGTH] {
        let mut prefix = [0; END_LENGTH + 1];
        for (index, cap) in self.singleton_caps.iter().enumerate() {
            prefix[index + 1] = prefix[index] + cap;
        }
        let windows: [i32; MARGIN] = std::array::from_fn(|start| {
            (prefix[start + WIDTH] - prefix[start]).min(self.external_cap)
        });
        let mut largest_saving = 0;
        let mut long_pair_budget = 0;
        let mut excess = 0;
        let prefix_caps: [i32; MARGIN] = std::array::from_fn(|start| {
            let end = start + WIDTH;
            largest_saving = largest_saving.max(prefix[end] - prefix[start] - windows[start]);
            if start > 0 {
                long_pair_budget += 4 - self.long[WIDTH + start - 1];
                while (excess + 1) * (excess + 2) / 2 <= long_pair_budget {
                    excess += 1;
                }
            }
            // Copies separated by at least the window cap in rank must
            // contribute a long pair inside this prefix.
            (prefix[end] - largest_saving).min(self.external_cap + excess)
        });
        let intercept = slope * (slope - 1) / 2;
        std::array::from_fn(|y| {
            let (width_cap, rank_offset) = if y < MARGIN {
                // The exact radius-twelve neighborhood starts at the end's
                // origin. It includes occupied sites strictly before y.
                (prefix_caps[y], intercept)
            } else {
                let suffix_cap = windows[y - MARGIN..]
                    .iter()
                    .copied()
                    .fold(self.base, i32::max);
                (suffix_cap, 0)
            };
            // A distant pair within the exterior has at most the baseline
            // center mass: its possible centers fit in the exterior window
            // ending at its right endpoint, with that endpoint removed.
            slope * (width_cap - self.base + 2 * self.mixed_coefficient[y])
                - cross_penalties[y] - rank_offset
        })
    }

    fn relaxed_copy_scores(&self, slope: i32, cross_penalties: &[i32; END_LENGTH]) -> Vec<i32> {
        let site_scores = self.relaxed_site_scores(slope, cross_penalties);
        let mut scores = Vec::new();
        // Each half fits in a thirteen-site window. The second half lies
        // in the far window starting at MARGIN, which can have a lower cap.
        for (range, cap) in [(0..MARGIN, self.external_cap), (MARGIN..END_LENGTH, self.far_cap)] {
            let mut half = Vec::new();
            for y in range {
                if site_scores[y] > 0 {
                    half.extend(std::iter::repeat_n(site_scores[y], self.singleton_caps[y] as usize));
                }
            }
            half.sort_unstable_by(|a, b| b.cmp(a));
            scores.extend(half.into_iter().take(cap as usize));
        }
        scores.sort_unstable_by(|a, b| b.cmp(a));
        scores
    }

    fn conditioned_ceiling(&self, slope: i32) -> i32 {
        let static_scores = self.relaxed_site_scores(slope, &self.cross_penalty);
        let mut slots = [0; END_LENGTH + 1];
        for (index, &cap) in self.singleton_caps.iter().enumerate() {
            slots[index + 1] = slots[index] + cap;
        }
        let intercept = slope * (slope - 1) / 2;
        let early_cap = self.external_cap.min(self.budget).min(slots[MARGIN]);
        let mut best = 0;
        for early_mass in 0..=early_cap {
            let late_cap = self.far_cap.min(self.budget - early_mass);
            let mut early = Vec::new();
            let mut late = Vec::new();
            // A crossing window can use only the available slots in each
            // half, subject to that half's mass bound.
            let mut windows = [self.base; MARGIN + 1];
            for start in (0..MARGIN).rev() {
                let early_slots = slots[MARGIN] - slots[start];
                let late_slots = slots[WIDTH + start] - slots[MARGIN];
                let cap = (early_mass.min(early_slots) + late_cap.min(late_slots))
                    .min(self.external_cap);
                windows[start] = windows[start + 1].max(cap);
            }
            for position in 0..END_LENGTH {
                let (rank_cap, offset) = if position < MARGIN {
                    let nearby_late_slots = slots[WIDTH + position] - slots[MARGIN];
                    (early_mass + late_cap.min(nearby_late_slots), intercept)
                } else {
                    (windows[position - MARGIN], 0)
                };
                let score = (slope * (rank_cap - self.base + 2 * self.mixed_coefficient[position])
                    - self.cross_penalty[position]
                    - offset)
                    .min(static_scores[position]);
                let count = self.singleton_caps[position] as usize;
                // The first half must supply exactly early_mass copies.
                if position < MARGIN {
                    early.extend(std::iter::repeat_n(score, count));
                } else if score > 0 {
                    late.extend(std::iter::repeat_n(score, count));
                }
            }
            early.sort_unstable_by(|a, b| b.cmp(a));
            late.sort_unstable_by(|a, b| b.cmp(a));
            let score = early.into_iter().take(early_mass as usize).sum::<i32>()
                + late.into_iter().take(late_cap as usize).sum::<i32>();
            best = best.max(score);
        }
        best
    }

    fn visit_occupied(
        &mut self,
        start: usize,
        mass: i32,
        early_mass: i32,
        score: EndScore,
        ceilings: Option<&EndScoreCeilings>,
        assigned: [i32; 4],
    ) {
        if ceilings.is_some_and(|ceilings| {
            let early_capacity = self.external_cap - early_mass;
            let late_capacity = self.far_cap - (mass - early_mass);
            !ceilings.can_improve(
                start - FULL_LENGTH, early_capacity as usize, late_capacity as usize, assigned, self.best,
            )
        }) {
            return;
        }
        self.count += 1;
        let scores = self.end_scores(score, early_mass);
        for (best, score) in self.best.iter_mut().zip(scores) {
            *best = (*best).max(score);
        }
        if start == JOIN_LENGTH || mass == self.budget {
            return;
        }
        let mut running: i32 = self.site[start + 1 - WIDTH..start].iter().sum();
        for i in start..JOIN_LENGTH {
            let first = i + 1 - WIDTH;
            let window_cap = if first >= FULL_LENGTH {
                self.external_cap
            } else {
                self.full_width_cap
            };
            let mut cap = self.singleton_caps[i - FULL_LENGTH]
                .min(window_cap - running)
                .min(self.budget - mass);
            if i < FULL_LENGTH + WIDTH {
                cap = cap.min(self.external_cap - mass);
            }
            if i >= FULL_LENGTH + MARGIN {
                cap = cap.min(self.far_cap - (mass - early_mass));
            }
            for digit in 1..=cap {
                let allowed = self.occupied.iter().all(|&j| {
                    let lag = i - j;
                    let previous = self.site[j];
                    if lag < WIDTH {
                        self.short[lag] + (digit + previous - 2).max(0)
                            <= binary_overlap(lag) as i32
                    } else {
                        self.long[lag] + digit * previous <= 4
                    }
                });
                if !allowed {
                    // Each pair contribution is nondecreasing in digit.
                    break;
                }
                self.change_pairs(i, digit, 1);
                let next_score = self.extend_score(score, i - FULL_LENGTH, digit, early_mass);
                self.site[i] = digit;
                self.occupied.push(i);
                let next_early_mass = early_mass
                    + if i < FULL_LENGTH + MARGIN { digit } else { 0 };
                let next_assigned = ceilings.map_or(assigned, |ceilings| {
                    std::array::from_fn(|index| assigned[index] + digit * ceilings.site[i - FULL_LENGTH][index])
                });
                self.visit_occupied(i + 1, mass + digit, next_early_mass, next_score, ceilings, next_assigned);
                assert_eq!(self.occupied.pop(), Some(i));
                self.site[i] = 0;
                self.change_pairs(i, digit, -1);
            }
            // The current site is empty again before trying the next site.
            running -= self.site[first];
        }
    }

    fn change_pairs(&mut self, site: usize, digit: i32, sign: i32) {
        for &j in &self.occupied {
            let lag = site - j;
            let previous = self.site[j];
            if lag < WIDTH {
                self.short[lag] += sign * (digit + previous - 2).max(0);
            } else {
                self.long[lag] += sign * digit * previous;
            }
        }
    }

    fn extend_score(&self, mut score: EndScore, y: usize, value: i32, early_mass: i32) -> EndScore {
        let early_rank_change = if y < MARGIN {
            value * (2 * early_mass + value - self.base)
        } else {
            let near_early = score.word.prefix(MARGIN).shr(y - MARGIN).mass() as i32;
            value * near_early
        };
        score.linear += early_rank_change + 2 * value * self.mixed_coefficient[y];
        score.correction -= value * self.cross_penalty[y];
        if y >= WIDTH {
            let late_centers = score.word.shr(MARGIN);
            let mut left = score.word.prefix(y - WIDTH + 1).positive;
            while left != 0 {
                let x = left.trailing_zeros() as usize;
                left &= left - 1;
                // The late common centers are at offsets 12 through x+12.
                // All of them precede y, so later visits leave this term fixed.
                let actual = late_centers.prefix(x + 1).mass() as i32;
                score.correction += value * digit(score.word, x) * (actual - self.center[y - x - WIDTH]);
            }
        }
        score.word.positive |= 1 << y;
        if value == 2 {
            score.word.double |= 1 << y;
        }
        score
    }

    fn end_scores(&self, score: EndScore, early_mass: i32) -> [i32; 4] {
        let mut linear = score.linear;
        let late = score.word.shr(MARGIN);
        if late.positive != 0 {
            let first = late.positive.trailing_zeros() as usize;
            let mut suffix_cap = self.base;
            for start in (first..MARGIN).rev() {
                suffix_cap = suffix_cap.max(score.word.shr(start).prefix(WIDTH).mass() as i32);
                linear += digit(late, start) * (suffix_cap - self.base);
            }
        }
        std::array::from_fn(|index| {
            let slope = index as i32 + 1;
            slope * linear + score.correction - slope * (slope - 1) / 2 * early_mass
        })
    }

    #[cfg(test)]
    fn score_occupied(&self, end: &[usize]) -> [i32; 4] {
        let site = &self.site[FULL_LENGTH..];
        let mut prefix = [0; END_LENGTH + 1];
        for (i, &digit) in site.iter().enumerate() {
            prefix[i + 1] = prefix[i] + digit;
        }
        let mut suffix_cap = [self.base; MARGIN + 1];
        for i in (0..MARGIN).rev() {
            suffix_cap[i] = suffix_cap[i + 1].max(prefix[i + WIDTH] - prefix[i]);
        }
        let mut rank = 0;
        let mut exact_mass = 0;
        let mut mixed = 0;
        let mut correction = 0;
        for (index, &position) in end.iter().enumerate() {
            let y = position - FULL_LENGTH;
            let v = site[y];
            if y < MARGIN {
                rank += v * (prefix[y + WIDTH] - self.base);
                exact_mass += v;
            } else {
                rank += v * (suffix_cap[y - MARGIN] - self.base);
            }
            mixed += v * self.mixed_coefficient[y];
            correction -= v * self.cross_penalty[y];
            for &earlier in &end[..index] {
                let x = earlier - FULL_LENGTH;
                let lag = y - x;
                if lag < WIDTH {
                    break;
                }
                let first = (y - MARGIN).max(MARGIN);
                let actual = if x + WIDTH > first {
                    prefix[x + WIDTH] - prefix[first]
                } else {
                    0
                };
                correction += v * site[x] * (actual - self.center[lag - WIDTH]);
            }
        }
        std::array::from_fn(|i| {
            let slope = (i + 1) as i32;
            slope * (rank + 2 * mixed) + correction - slope * (slope - 1) / 2 * exact_mass
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parallel_cross_counts_match_each_signed_displacement() {
        let reference = |block: Word, word: Word, negative: bool| {
            let mut checked = 0;
            let mut saturated = 0;
            for displacement in usize::from(negative)..64 {
                let count = if negative {
                    block.product(word.shr(displacement))
                } else {
                    word.product(block.shr(displacement))
                };
                if count > 4 {
                    return None;
                }
                checked |= u64::from(count >= 3) << displacement;
                saturated |= u64::from(count == 4) << displacement;
            }
            Some((checked, saturated))
        };
        for code in 0..3_u32.pow(5) {
            let local = Word::from_ternary(code, 5);
            for other in 0..3_u32.pow(4) {
                let word = Word::from_ternary(other, 4);
                for block in [local, local.shifted(59), local.join(local.shifted(37))] {
                    for negative in [false, true] {
                        let actual = CrossOffsets::new(block, word, negative)
                            .map(|cross| (cross.checked, cross.saturated));
                        assert_eq!(actual, reference(block, word, negative));
                    }
                }
            }
        }
    }

    #[test]
    fn early_end_center_counts_occupied_sites_before_it() {
        let block = Word { positive: 34_342_961_152, double: 0 };
        let mut end = EndSearch::new(block, 11, 7, 6, 7, 47);
        let sites = [(0, 1), (1, 1), (2, 2), (11, 1), (12, 1), (13, 2)];
        let occupied: Vec<_> = sites.iter().map(|&(position, _)| FULL_LENGTH + position).collect();
        for (position, digit) in sites {
            end.site[FULL_LENGTH + position] = digit;
        }
        let scores = end.score_occupied(&occupied);
        assert_eq!(scores, [1, 7, 8, 4]);
        for slope in 1..=4 {
            let weights = end.relaxed_site_scores(slope, &end.cross_penalty);
            let ceiling: i32 = sites.iter().map(|&(position, digit)| digit * weights[position]).sum();
            assert!(scores[slope as usize - 1] <= ceiling);
            assert!(scores[slope as usize - 1] <= end.conditioned_ceiling(slope));
        }
    }

    #[test]
    fn incremental_end_scores_match_direct_sums() {
        let block = Word { positive: 61_186_506_752, double: 0 };
        let end = EndSearch::new(block, 9, 8, 7, 8, 49);
        let offsets = [0, 1, 4, 8, 10, 11, 12, 14, 16, 19, 22, 23];
        for mut code in 0..3_u32.pow(8) {
            let mut score = EndScore::default();
            let mut direct = EndSearch::new(block, 9, 8, 7, 8, 49);
            let mut occupied = Vec::new();
            let mut early_mass = 0;
            for (index, offset) in offsets.into_iter().enumerate() {
                let value = if index < 8 { (code % 3) as i32 } else { 1 };
                code /= 3;
                if value == 0 {
                    continue;
                }
                score = end.extend_score(score, offset, value, early_mass);
                if offset < MARGIN {
                    early_mass += value;
                }
                direct.site[FULL_LENGTH + offset] = value;
                occupied.push(FULL_LENGTH + offset);
                assert_eq!(end.end_scores(score, early_mass), direct.score_occupied(&occupied));
            }
        }
    }

    #[test]
    fn uniform_cap_pays_for_exact_centers_when_the_block_is_distant() {
        let block = Word { positive: 20_753_416_192, double: 83_886_080 };
        let mut end = EndSearch::new(block, 8, 7, 7, 7, 50);
        assert!(!end.relaxed_copy_scores(3, &end.cross_penalty).is_empty());
        end.visit();
        assert_eq!(end.best, [0; 4]);
        assert_eq!(end.count, 1);

        end.best = [i32::MIN / 4; 4];
        end.count = 0;
        end.visit_occupied(FULL_LENGTH, 0, 0, EndScore::default(), None, [0; 4]);
        assert_eq!(end.best, [0; 4]);
        assert_eq!(end.count, 596_561);
    }

    #[test]
    fn pruned_end_search_preserves_all_four_maxima() {
        for (positive, double, far, base) in [
            (29_980_884_992, 0, 8, 8),
            (61_186_506_752, 0, 8, 7),
            ((255 << 24) | (1 << 60), 0, 7, 6),
        ] {
            let block = Word { positive, double };
            let budget = (WEIGHT - block.mass()) as i32;
            for word in [block, block.reverse(FULL_LENGTH)] {
                let mut exhaustive = EndSearch::new(word, 9, far, base, far, budget);
                exhaustive.visit_occupied(FULL_LENGTH, 0, 0, EndScore::default(), None, [0; 4]);
                let mut pruned = EndSearch::new(word, 9, far, base, far, budget);
                pruned.visit();
                assert_eq!(pruned.best, exhaustive.best);
                assert!(pruned.count <= exhaustive.count);
                println!("block {word:?}: {:?}, visits {} of {}", pruned.best, pruned.count, exhaustive.count);
            }
        }
    }

    #[test]
    fn uniform_exterior_uses_the_full_short_leg_budget() {
        for (positive, double, expected) in [
            (20_753_416_192, 83_886_080, 542),
            (20_887_633_920, 16_777_216, 543),
            (20_921_188_352, 0, 544),
            (21_424_504_832, 0, 544),
        ] {
            let block = Word { positive, double };
            let (bound, left_cases, right_cases) = split_rank_bound(block, 8, 7, 7, None, false);
            assert!(bound <= expected, "block {positive},{double}: bound {bound}");
            assert_eq!((left_cases, right_cases), (0, 0));
        }
        let mixed = Word { positive: (255 << 24) | (1 << 3), double: 0 };
        assert!(valid(mixed, FULL_LENGTH, 8));
        let (bound, left_cases, right_cases) = split_rank_bound(mixed, 8, 7, 7, None, false);
        assert!(bound < REQUIRED as i32);
        assert_eq!((left_cases, right_cases), (0, 0));
    }

    #[test]
    fn distant_crossing_windows_cap_the_external_prefixes() {
        let block = Word {
            positive: 2_089_670_238_861_131_908,
            double: 0,
        };
        assert!(valid(block, FULL_LENGTH, 8));
        assert_eq!(
            uniform_exterior_bound(block, FULL_LENGTH, 8, 7, None, [&[7; WIDTH]; 2]),
            525
        );
    }

    #[test]
    fn fixed_block_reduces_the_two_span_mass_cap() {
        let empty = Word { positive: 0, double: 0 };
        let block = Word {
            positive: (0..5).map(|i| 1_u64 << (13 * i)).sum(),
            double: 0,
        };
        assert!(valid(block, FULL_LENGTH, 7));
        assert_eq!(two_span_mass_cap(empty, 7, 21), 32);
        assert_eq!(two_span_mass_cap(block, 7, 21), 31);
    }

    #[test]
    fn saturated_endpoint_lags_restrict_gap_mass() {
        let block = Word { positive: 611, double: 98 };
        let first = Word { positive: 7197, double: 0 };
        let last = Word { positive: 5771, double: 0 };
        let distance = 24;
        let endpoints = first.join(last.shifted(distance));
        let available_long = std::array::from_fn(|lag| {
            if lag < WIDTH { 0 } else { 4 - block.product(block.shr(lag)) }
        });
        assert_eq!(endpoint_gap_mass_cap(endpoints, distance, &available_long), 2);
    }
}

fn exterior_rank_slack(mass: u32, slope: i32) -> i32 {
    if (8..=10).contains(&mass) { [0, 1, 8, 18][slope as usize - 1] } else { 0 }
}

fn exterior_center_budget(block: Word, far: u32) -> (i32, [i32; MARGIN]) {
    let short_remaining = std::array::from_fn(|lag| {
        if lag < 7 { 0 } else { 2 - block.overlap_lower(block.shr(lag)) as i32 }
    });
    let long_remaining = std::array::from_fn(|index| {
        4 - block.product(block.shr(WIDTH + index)) as i32
    });
    short_leg_budget::center_budget(far as i32, short_remaining, long_remaining)
}

fn uniform_exterior_bound(
    block: Word,
    length: usize,
    maximum_mass: u32,
    far: u32,
    covered: Option<u32>,
    crossing_caps: [&[u32; WIDTH]; 2],
) -> i32 {
    let budget = (WEIGHT - block.mass()) as i32;
    let baseline = far as i32 * budget;
    let rank = covered.map_or(baseline, |mass| baseline.min((far as i32 - 1) * budget + mass as i32));
    let fixed = full_near_total(block, length) + rank;
    let (error, capacities) = exterior_center_budget(block, far);
    let short_remaining: [i32; WIDTH] = std::array::from_fn(|lag| {
        if lag == 0 { 0 } else {
            binary_overlap(lag) as i32 - block.overlap_lower(block.shr(lag)) as i32
        }
    });
    let long_remaining: [i32; JOIN_LENGTH] = std::array::from_fn(|lag| {
        if lag >= WIDTH && lag < length {
            4 - block.product(block.shr(lag)) as i32
        } else {
            4
        }
    });
    let site_budget = |word: Word| -> [(i32, i32, i32); MARGIN] {
        std::array::from_fn(|offset| {
            let site = length + offset;
            let mut mixed_near = 0;
            let mut penalty = 0;
            let mut slots = 2;
            let mut occupied = word.positive;
            while occupied != 0 {
                let position = occupied.trailing_zeros() as usize;
                occupied &= occupied - 1;
                let lag = site - position;
                let occupancy = digit(word, position);
                if lag < WIDTH {
                    mixed_near += occupancy;
                    slots = slots.min(short_remaining[lag] + 2 - occupancy);
                } else {
                    slots = slots.min(long_remaining[lag] / occupancy);
                    if lag <= 2 * MARGIN {
                        penalty += capacities[lag - WIDTH] * occupancy;
                    }
                }
            }
            (slots, mixed_near, penalty)
        })
    };
    let reversed = block.reverse(length);
    let left = site_budget(reversed);
    let right = site_budget(block);
    let scores_at_end = |sites: &[(i32, i32, i32); MARGIN], slope: i32| {
        let mut scores = Vec::new();
        for &(slots, mixed_near, penalty) in sites {
            let score = 2 * slope * mixed_near - penalty;
            if score > 0 {
                scores.extend(std::iter::repeat_n(score, slots as usize));
            }
        }
        scores.sort_unstable_by(|a, b| b.cmp(a));
        scores.truncate(far as usize);
        scores
    };
    let numerator_before_mixed = |slope: i32| {
        slope * fixed + slope * (slope - 1) / 2 * budget
            + error - exterior_rank_slack(maximum_mass, slope)
    };
    let bounds: [i32; 4] = std::array::from_fn(|index| {
        let slope = index as i32 + 1;
        let mut scores = scores_at_end(&right, slope);
        scores.extend(scores_at_end(&left, slope));
        scores.sort_unstable_by(|a, b| b.cmp(a));
        let mixed: i32 = scores.into_iter().take(budget as usize).sum();
        (numerator_before_mixed(slope) + mixed).div_euclid(slope)
    });
    let (index, &upper) = bounds.iter().enumerate().min_by_key(|&(_, bound)| bound).unwrap();
    if upper < REQUIRED as i32 {
        return upper;
    }

    // Refine the best slope if both strips together could overspend a
    // lag budget. Charge that lag to the copies in both strips, then use
    // one allowance for the whole block when adding back the charges.
    let slope = index as i32 + 1;
    let mut upper = upper;
    let prefix_caps = |word: Word, crossing: &[u32; WIDTH]| -> [usize; MARGIN] {
        std::array::from_fn(|offset| {
            let width = MARGIN - offset;
            let fixed_end = word.shr(length - width).prefix(width).mass();
            crossing[offset].saturating_sub(fixed_end).min(far) as usize
        })
    };
    let left_prefix = prefix_caps(reversed, crossing_caps[0]);
    let right_prefix = prefix_caps(block, crossing_caps[1]);
    let max_score = |copies: &[(i32, i32); 2 * MARGIN], caps: &[usize; MARGIN], price: i32| {
        let mut best = std::collections::BinaryHeap::new();
        for (offset, &cap) in caps.iter().enumerate() {
            for &(score, cost) in &copies[2 * offset..2 * offset + 2] {
                let adjusted = score - price * cost;
                if adjusted > 0 {
                    best.push(std::cmp::Reverse(adjusted));
                }
            }
            while best.len() > cap {
                best.pop();
            }
        }
        best.into_iter().map(|std::cmp::Reverse(score)| score).sum::<i32>()
    };
    let endpoint_weights = |sites: &[(i32, i32, i32); MARGIN]| {
        std::array::from_fn(|index| {
            let (slots, near, penalty) = sites[index / 2];
            let score = if (index % 2) < slots as usize { 2 * slope * near - penalty } else { 0 };
            (score, 0)
        })
    };
    let left_scores = endpoint_weights(&left);
    let right_scores = endpoint_weights(&right);
    let maximum = max_score(&left_scores, &left_prefix, 0) + max_score(&right_scores, &right_prefix, 0);
    upper = upper.min((numerator_before_mixed(slope) + maximum).div_euclid(slope));
    if upper < REQUIRED as i32 {
        return upper;
    }
    for lag in 7..=2 * MARGIN {
        let allowance = if lag < WIDTH { short_remaining[lag] } else { long_remaining[lag] };
        let end_weights = |word: Word, sites: &[(i32, i32, i32); MARGIN]| {
            let mut copies = [(0, 0); 2 * MARGIN];
            for (offset, &(slots, near, penalty)) in sites.iter().enumerate() {
                let score = 2 * slope * near - penalty;
                if score <= 0 {
                    continue;
                }
                let occupancy = (length + offset).checked_sub(lag)
                    .filter(|&position| position < length)
                    .map_or(0, |position| digit(word, position));
                for copy in 0..slots {
                    let cost = if lag < WIDTH {
                        // The forced overlap is (new occupancy + old occupancy - 2)_+.
                        i32::from(copy + occupancy >= 2)
                    } else {
                        occupancy
                    };
                    copies[2 * offset + copy as usize] = (score, cost);
                }
            }
            copies
        };
        let left_weights = end_weights(reversed, &left);
        let right_weights = end_weights(block, &right);
        let cost: i32 = [&left_weights, &right_weights].into_iter()
            .flat_map(|weights| weights.iter())
            .map(|&(_, cost)| cost).sum();
        if cost <= allowance {
            continue;
        }
        for price in [1, 2, 4, 8, 16] {
            let mixed = max_score(&left_weights, &left_prefix, price)
                + max_score(&right_weights, &right_prefix, price);
            let bound = (numerator_before_mixed(slope) + mixed + price * allowance).div_euclid(slope);
            upper = upper.min(bound);
            if upper < REQUIRED as i32 {
                return upper;
            }
        }
    }
    upper
}

fn split_rank_bound(
    block: Word,
    m: u32,
    global: u32,
    far: u32,
    covered: Option<u32>,
    relaxed_only: bool,
) -> (i32, usize, usize) {
    assert!(far >= 1);
    // The original anchor bounds every thirteen-site window in the
    // exterior, even if the more distant windows admit a lower cap.
    let uniform = uniform_exterior_bound(block, FULL_LENGTH, m, global, None, [&[global; WIDTH]; 2]);
    if uniform < REQUIRED as i32 {
        return (uniform, 0, 0);
    }
    let budget = (WEIGHT - block.mass()) as i32;
    let (base, covered) = covered.map_or((far as i32, 0), |mass| (far as i32 - 1, mass as i32));
    let mut right = EndSearch::new(block, m as i32, global as i32, base, far as i32, budget);
    let mut left = EndSearch::new(
        block.reverse(FULL_LENGTH),
        m as i32,
        global as i32,
        base,
        far as i32,
        budget,
    );
    let base_error: i32 = (WIDTH..=2 * MARGIN)
        .map(|d| (4 - right.long[d]) * right.center[d - WIDTH])
        .sum();
    let fixed = full_near_total(block, FULL_LENGTH) + budget * base + covered;
    // The full lag profile forces enough nearly one-sided copies in the
    // rank-scored interior for these deductions. See the lag-716 proof note.
    let run_end_slack = |slope: i32| exterior_rank_slack(m, slope);
    let separate_centers = || {
        let (error, remaining_weights) = exterior_center_budget(block, far);
        let removed_weights = std::array::from_fn(|i| right.center[i] - remaining_weights[i]);
        (error, removed_weights)
    };
    let updated_penalties = |end: &EndSearch, removed_weights: &[i32; MARGIN]| {
        std::array::from_fn(|y| {
            let i = FULL_LENGTH + y;
            let removed: i32 = removed_weights.iter().enumerate()
                .filter(|&(j, _)| i - (WIDTH + j) < FULL_LENGTH)
                .map(|(j, &weight)| weight * end.site[i - (WIDTH + j)])
                .sum();
            end.cross_penalty[y] - removed
        })
    };
    let use_relaxation = std::env::var_os("WAIST716_RELAXED_END").is_some();
    if relaxed_only || use_relaxation {
        let relaxed = |error: i32, left_penalty: &[i32; END_LENGTH], right_penalty: &[i32; END_LENGTH]| {
            (1..=4)
                .map(|slope| {
                    let offset = slope * (slope - 1) / 2;
                    let mut scores = left.relaxed_copy_scores(slope, left_penalty);
                    scores.extend(right.relaxed_copy_scores(slope, right_penalty));
                    scores.sort_unstable_by(|a, b| b.cmp(a));
                    let score: i32 = scores.into_iter().take(budget as usize).sum();
                    (slope * fixed + offset * budget + error + score - run_end_slack(slope))
                        .div_euclid(slope)
                })
                .min()
                .unwrap()
        };
        let mut relaxed_bound = relaxed(base_error, &left.cross_penalty, &right.cross_penalty);
        if relaxed_bound >= REQUIRED as i32 {
            let (separate_error, removed_weights) = separate_centers();
            if separate_error < base_error {
                // These distances now have an independent bound for all exterior
                // centers, so their penalties for known pairs are omitted.
                relaxed_bound = relaxed_bound.min(relaxed(
                    separate_error,
                    &updated_penalties(&left, &removed_weights),
                    &updated_penalties(&right, &removed_weights),
                ));
            }
        }
        if relaxed_only || relaxed_bound < REQUIRED as i32 {
            return (relaxed_bound, 0, 0);
        }
    }
    let combine = |left_scores: [i32; 4], right_scores: [i32; 4]| {
        left_scores
            .into_iter()
            .zip(right_scores)
            .enumerate()
            .map(|(index, (left_score, right_score))| {
                let slope = index as i32 + 1;
                let offset = slope * (slope - 1) / 2;
                (slope * fixed + offset * budget + base_error + left_score + right_score
                    - run_end_slack(slope))
                    .div_euclid(slope)
            })
            .min()
            .unwrap()
    };
    let conditioned_left = if use_relaxation {
        let left_upper = std::array::from_fn(|index| left.conditioned_ceiling(index as i32 + 1));
        let right_upper = std::array::from_fn(|index| right.conditioned_ceiling(index as i32 + 1));
        let upper = combine(left_upper, right_upper);
        if upper < REQUIRED as i32 {
            return (upper, 0, 0);
        }
        Some(left_upper)
    } else {
        None
    };
    right.visit();
    if let Some(conditioned) = conditioned_left {
        let left_upper = std::array::from_fn(|index| {
            let independent = left.relaxed_copy_scores(index as i32 + 1, &left.cross_penalty)
                .into_iter()
                .take(budget as usize)
                .sum::<i32>();
            independent.min(conditioned[index])
        });
        let partial = combine(left_upper, right.best);
        if partial < REQUIRED as i32 {
            return (partial, 0, right.count);
        }
    }
    left.visit();
    (combine(left.best, right.best), left.count, right.count)
}

fn contained_high_window_mass(block: Word, far: u32, words_by_mass: &[Vec<(Word, &[Lift])>]) -> Option<u32> {
    if far < 5 {
        return None;
    }
    let compatible: Vec<_> = words_by_mass[far as usize]
        .iter()
        .map(|&(word, _)| word)
        .filter(|&word| compatible_cluster(word, block, FULL_LENGTH))
        .collect();
    if compatible.iter().enumerate().any(|(i, &word)| {
        compatible[i + 1..]
            .iter()
            .any(|&other| far_compatible(word, other))
    }) {
        None
    } else {
        Some(far + 13)
    }
}

#[derive(Clone, Copy)]
struct Lift {
    lower: u64,
    upper: u64,
    short_overlaps: u128,
}

const fn packed_short_budget(include_limit: bool) -> u128 {
    let mut packed = 0;
    let mut lag = 1;
    while lag < WIDTH {
        let limit = if include_limit { binary_overlap(lag) } else { 0 };
        packed |= ((128 + limit) as u128) << (8 * (lag - 1));
        lag += 1;
    }
    packed
}

fn short_budget_respected(overlaps: u128) -> bool {
    const GUARD_BITS: u128 = packed_short_budget(false);
    const GUARDED_LIMITS: u128 = packed_short_budget(true);
    // A raw overlap in a word of at most 64 sites is at most 126. Each
    // accepted lift contributes at most 26, so a sum of three is also
    // below 128. The subtraction cannot borrow into another byte, and
    // its high bit stays set exactly when the corresponding limit holds.
    (GUARDED_LIMITS - overlaps) & GUARD_BITS == GUARD_BITS
}

fn local_lifts(word: Word, length: usize) -> Vec<Lift> {
    debug_assert!(length <= u64::BITS as usize);
    let singles = word.positive ^ word.double;
    let fixed = singles & singles.wrapping_neg();
    let assignable = singles ^ fixed;
    let mut lifts = Vec::new();
    let mut subset = assignable;
    loop {
        let lower = word.double | subset | fixed;
        let upper = word.double | (assignable ^ subset);
        let same = |lag: usize| {
            (lower & (lower >> lag)).count_ones() + (upper & (upper >> lag)).count_ones()
        };
        let different = |lag: usize| {
            (lower & (upper >> lag)).count_ones() + (upper & (lower >> lag)).count_ones()
        };
        let short_overlaps = (1..WIDTH).fold(0, |packed, lag| {
            packed | (u128::from(same(lag)) << (8 * (lag - 1)))
        });
        if short_budget_respected(short_overlaps)
            && (WIDTH..length).all(|lag: usize| same(lag) <= 2 && different(lag) <= 2)
        {
            lifts.push(Lift {
                lower,
                upper,
                short_overlaps,
            });
        }
        if subset == 0 {
            break;
        }
        subset = (subset - 1) & assignable;
    }
    lifts
}

fn directed_cross(first: Lift, second: Lift, offset: usize) -> bool {
    let low = second.lower >> offset;
    let high = second.upper >> offset;
    (first.lower & low).count_ones() + (first.upper & high).count_ones() <= 2
        && (first.lower & high).count_ones() + (first.upper & low).count_ones() <= 2
}

struct CrossOffsets {
    checked: u64,
    saturated: u64,
}

impl CrossOffsets {
    fn new(block: Word, window: Word, negative: bool) -> Option<Self> {
        let mut ones = 0;
        let mut twos = 0;
        let mut fours = 0;
        let mut positions = window.positive;
        while positions != 0 {
            let position = positions.trailing_zeros();
            positions &= positions - 1;
            let align = |mask: u64| {
                if negative {
                    // Bit d now denotes block position position-d.
                    (mask.reverse_bits() >> (63 - position)) & !1
                } else {
                    // Bit d denotes block position position+d.
                    mask >> position
                }
            };
            let single = align(block.positive ^ block.double);
            let double = align(block.double);
            let (add_one, add_two, add_four) = if window.double & (1_u64 << position) == 0 {
                (single, double, 0)
            } else {
                (0, single, double)
            };
            // The three added masks are disjoint. Carries and overflow
            // are computed independently for each displacement.
            let into_two = add_two | (ones & add_one);
            let into_four = add_four | (twos & into_two);
            if fours & into_four != 0 {
                return None;
            }
            ones ^= add_one;
            twos ^= into_two;
            fours |= into_four;
            if fours & (ones | twos) != 0 {
                return None;
            }
        }
        Some(Self { checked: (ones & twos) | fours, saturated: fours })
    }

    fn passes(&self, first: Lift, second: Lift) -> bool {
        let mut remaining = self.checked;
        while remaining != 0 {
            let offset = remaining.trailing_zeros();
            let same = (first.lower & (second.lower >> offset)).count_ones()
                + (first.upper & (second.upper >> offset)).count_ones();
            // The opposite-layer count is the folded overlap minus `same`.
            let minimum = 1 + ((self.saturated >> offset) & 1) as u32;
            if same < minimum || same > 2 {
                return false;
            }
            remaining &= remaining - 1;
        }
        true
    }
}

struct CrossChecks {
    word_against_block: CrossOffsets,
    block_against_word: CrossOffsets,
}

impl CrossChecks {
    fn new(block: Word, word: Word) -> Option<Self> {
        Some(Self {
            word_against_block: CrossOffsets::new(block, word, false)?,
            block_against_word: CrossOffsets::new(block, word, true)?,
        })
    }

    fn passes(&self, block: Lift, word: Lift) -> bool {
        short_budget_respected(block.short_overlaps + word.short_overlaps)
            && self.word_against_block.passes(word, block)
            && self.block_against_word.passes(block, word)
    }
}

struct FarCandidate<'a> {
    word: Word,
    lifts: &'a [Lift],
    cross: CrossChecks,
}

fn parse(s: &str) -> Word {
    let val = |name: &str| {
        s.split_once(name)
            .unwrap()
            .1
            .split(|c: char| !c.is_ascii_digit())
            .next()
            .unwrap()
            .parse()
            .unwrap()
    };
    Word {
        positive: val("positive: "),
        double: val("double: "),
    }
}

fn compatible_cross(first: Lift, second: Lift) -> bool {
    (0..WIDTH).all(|lag| {
        directed_cross(first, second, lag) && (lag == 0 || directed_cross(second, first, lag))
    })
}

fn separated_pair(block: Lift, far: &[FarCandidate<'_>]) -> bool {
    let eligible: Vec<_> = far
        .iter()
        .filter_map(|candidate| {
            let lifts: Vec<_> = candidate.lifts
                .iter()
                .copied()
                .filter(|&lift| candidate.cross.passes(block, lift))
                .collect();
            (!lifts.is_empty()).then_some((candidate.word, lifts))
        })
        .collect();
    for (i, &(a, ref first)) in eligible.iter().enumerate() {
        for (b, second) in &eligible[i + 1..] {
            if !far_compatible(a, *b) {
                continue;
            }
            for &a in first {
                for &b in second {
                    if short_budget_respected(block.short_overlaps + a.short_overlaps + b.short_overlaps)
                        && compatible_cross(a, b)
                    {
                        return true;
                    }
                }
            }
        }
    }
    false
}

fn has_folded_triangle(candidates: &[FarCandidate<'_>]) -> bool {
    let mut earlier_neighbors: Vec<Vec<usize>> = vec![Vec::new(); candidates.len()];
    for (i, first) in candidates.iter().enumerate() {
        for (j, second) in candidates[..i].iter().enumerate() {
            if !far_compatible(first.word, second.word) {
                continue;
            }
            if earlier_neighbors[i].iter().any(|k| earlier_neighbors[j].binary_search(k).is_ok()) {
                return true;
            }
            earlier_neighbors[i].push(j);
        }
    }
    false
}

fn endpoint_gap_mass_cap(
    endpoints: Word,
    distance: usize,
    available_long: &[u32; WIDTH + 2 * MARGIN],
) -> u32 {
    let length = WIDTH + distance;
    let gap = WIDTH..distance;
    let mut slots = [2; MARGIN];
    let mut residual = [0; WIDTH + 2 * MARGIN];
    let coefficient = |position: usize, lag: usize| {
        let left = position.checked_sub(lag).map_or(0, |site| digit(endpoints, site));
        let right = if position + lag < length { digit(endpoints, position + lag) } else { 0 };
        (left + right) as usize
    };
    // The gap has fewer than thirteen sites, so there are no long pairs
    // with both endpoints in the gap.
    for lag in WIDTH..length {
        residual[lag] = available_long[lag] - endpoints.product(endpoints.shr(lag));
        for position in gap.clone() {
            let cost = coefficient(position, lag) as u32;
            if cost > 0 {
                slots[position - WIDTH] = slots[position - WIDTH].min(residual[lag] / cost);
            }
        }
    }
    let mut maximum: u32 = slots[..gap.len()].iter().sum();
    for lag in WIDTH..length {
        let mut copies_at_cost = [0; 5];
        for position in gap.clone() {
            copies_at_cost[coefficient(position, lag)] += slots[position - WIDTH];
        }
        let mut budget = residual[lag];
        let mut count = copies_at_cost[0];
        for (cost, slots) in copies_at_cost.into_iter().enumerate().skip(1) {
            let cost = cost as u32;
            let used = slots.min(budget / cost);
            count += used;
            budget -= used * cost;
        }
        maximum = maximum.min(count);
    }
    maximum
}

fn tight_coverage(block: Word, candidates: &[FarCandidate<'_>], mass: u32) -> u32 {
    let mut coverage = mass;
    let available_short: [u32; WIDTH] = std::array::from_fn(|lag| {
        if lag == 0 { 0 } else { binary_overlap(lag) - block.overlap_lower(block.shr(lag)) }
    });
    let available_long: [u32; WIDTH + 2 * MARGIN] = std::array::from_fn(|lag| {
        if lag < WIDTH { 0 } else { 4 - block.product(block.shr(lag)) }
    });
    let mut long_pair_budget = 0;
    let mut excess = 0;
    for distance in 1..=2 * MARGIN {
        let length = WIDTH + distance;
        long_pair_budget += available_long[length - 1];
        while (excess + 1) * (excess + 2) / 2 <= long_pair_budget {
            excess += 1;
        }
        if distance >= WIDTH && mass + excess <= coverage {
            continue;
        }
        let overlap = WIDTH.saturating_sub(distance);
        for first in candidates.iter().map(|candidate| candidate.word) {
            for second in candidates.iter().map(|candidate| candidate.word) {
                let left = first.shr(distance).prefix(overlap);
                let right = second.prefix(overlap);
                if left.positive != right.positive || left.double != right.double {
                    continue;
                }
                let right = second.shifted(distance);
                let joint = Word {
                    positive: first.positive | right.positive,
                    double: first.double | right.double,
                };
                if !valid(joint, length, mass)
                    || (1..WIDTH).any(|lag| joint.overlap_lower(joint.shr(lag)) > available_short[lag])
                    || (WIDTH..length).any(|lag| joint.product(joint.shr(lag)) > available_long[lag])
                    || !(0..FULL_LENGTH).all(|d| block.shr(d).product(joint) <= 4)
                    || !(1..length).all(|d| joint.shr(d).product(block) <= 4)
                {
                    continue;
                }
                let max_mass = if distance <= WIDTH {
                    joint.mass()
                } else {
                    (mass + excess).min(joint.mass() + endpoint_gap_mass_cap(joint, distance, &available_long))
                };
                coverage = coverage.max(max_mass);
            }
        }
    }
    coverage
}

#[derive(Clone, Copy)]
struct FarCoverage {
    spans: u32,
    total_mass: u32,
}

fn two_span_mass_cap(block: Word, window_mass: u32, per_span: u32) -> u32 {
    // Greedy starts are at least 25 sites apart. The spans have at most 37
    // sites, so their intersection cannot contain a pair at distance >= 13.
    // Both spans therefore draw on the same 24 folded overlap budgets.
    let long_pair_budget: u32 = (WIDTH..WIDTH + 2 * MARGIN)
        .map(|lag| 4 - block.product(block.shr(lag)))
        .sum();
    let forced_pairs = |excess: u32| excess * (excess + 1) / 2;
    let total_excess = (0..=2 * (per_span - window_mass))
        .take_while(|&excess| {
            // A balanced split minimizes the sum of the two triangular counts.
            forced_pairs(excess / 2) + forced_pairs(excess.div_ceil(2)) <= long_pair_budget
        })
        .last()
        .unwrap();
    per_span.max(2 * window_mass + total_excess)
}

fn choose_far_windows(
    block: Word,
    block_lifts: &[Lift],
    words_by_mass: &[Vec<(Word, &[Lift])>],
    upper_mass: u32,
    allow_two_spans: bool,
) -> (u32, Option<FarCoverage>, usize) {
    for mass in (1..=upper_mass).rev() {
        let candidates: Vec<_> = words_by_mass[mass as usize]
            .iter()
            .filter_map(|&(word, lifts)| {
                let cross = CrossChecks::new(block, word)?;
                block_lifts
                    .iter()
                    .any(|&first| lifts.iter().any(|&second| cross.passes(first, second)))
                    .then_some(FarCandidate { word, lifts, cross })
            })
            .collect();
        if candidates.is_empty() {
            continue;
        }
        let can_occur_separately =
            mass <= 4 || block_lifts.iter().any(|&lift| separated_pair(lift, &candidates));
        let spans = if !can_occur_separately {
            Some(1)
        } else if allow_two_spans && mass >= 7 && !has_folded_triangle(&candidates) {
            // Far starts form one interval after cutting at the anchor.
            // Three greedy starts 25 sites apart would form a folded triangle.
            Some(2)
        } else {
            None
        };
        let covered = spans.map(|spans| {
            let per_span = tight_coverage(block, &candidates, mass);
            let total_mass = if spans == 2 {
                two_span_mass_cap(block, mass, per_span)
            } else {
                per_span
            };
            FarCoverage { spans, total_mass }
        });
        return (mass, covered, candidates.len());
    }
    (0, None, 0)
}

fn main() {
    let words: Vec<_> = (0..3_u32.pow(WIDTH as u32))
        .map(|i| Word::from_ternary(i, WIDTH))
        .filter(|&word| valid(word, WIDTH, WEIGHT))
        .map(|word| (word, word.mass()))
        .collect();
    let mut cap_words = words.clone();
    cap_words.sort_unstable_by_key(|&(word, mass)| {
        (std::cmp::Reverse(mass), word.positive, word.double)
    });
    let mut words_by_mass = vec![Vec::new(); 2 * WIDTH + 1];
    for &(word, mass) in &words {
        words_by_mass[mass as usize].push(word);
    }

    let lift_candidates: Vec<Vec<_>> = words_by_mass
        .iter()
        .map(|group| group.iter().copied().map(|word| (word, local_lifts(word, WIDTH))).collect())
        .collect();
    let all_lifts: Vec<Vec<_>> = lift_candidates.iter()
        .map(|group| group.iter().map(|(word, lifts)| (*word, lifts.as_slice())).collect())
        .collect();
    let strips: Vec<_> = (0..3_u32.pow(MARGIN as u32))
        .map(|i| Word::from_ternary(i, MARGIN))
        .collect();
    let capped_at_six = std::env::var_os("WAIST716_FAR_AT_MOST_SIX").is_some();
    let try_relaxed = std::env::var_os("WAIST716_RELAXED_END").is_some();
    // This reduction assumes all representatives preceding the requested
    // interval were closed, including any separately treated residuals.
    let use_support_order = std::env::var_os("WAIST716_CANONICAL_SUPPORT").is_some();
    let far_cap: Option<u32> = std::env::var("WAIST716_FAR_CAP")
        .ok()
        .map(|value| value.parse().expect("positive far mass cap"));
    assert!(far_cap.is_none_or(|cap| cap > 0));
    let requested_mass: Vec<u32> = std::env::args()
        .skip(1)
        .map(|mass| mass.parse().unwrap())
        .collect();
    for m in requested_mass {
        let mut anchor_count = 0;
        let mut initial_count = 0;
        let mut exact_count = 0;
        let mut final_count = 0;
        let mut joined_count = 0;
        let mut joined_pair_count = 0;
        let mut lift_count = 0;
        let mut far_counts = [0; 2 * WIDTH + 1];
        let mut far_mass_survivors = 0;
        let mut far_mass_max = None;
        let mut split_max = None;
        let mut split_work = 0_usize;
        let mut exact_max = None;
        let mut tightened_max = None;
        let mut support_reductions = 0;
        let mut earlier_window_reductions = 0;
        let anchor_limit = std::env::var("WAIST717_ANCHOR_LIMIT")
            .ok()
            .map(|v| v.parse::<usize>().unwrap())
            .unwrap_or(usize::MAX);
        let anchor_start = std::env::var("WAIST717_ANCHOR_START")
            .ok()
            .map(|value| value.parse::<usize>().unwrap())
            .unwrap_or(0);
        let mut anchors = 0;
        for &(anchor, mass) in &words {
            if mass != m {
                continue;
            }
            let reverse = anchor.reverse(WIDTH);
            if (anchor.positive, anchor.double) > (reverse.positive, reverse.double) {
                continue;
            }
            if anchors == anchor_limit {
                break;
            }
            anchors += 1;
            if anchors <= anchor_start {
                continue;
            }
            if anchors % 250 == 0 {
                eprintln!("mass {m}, anchors {anchors}, initial {initial_count}, split outcomes {far_mass_survivors}, surviving 0, maximum {split_max:?}, split visits {split_work}");
            }
            if use_support_order && has_earlier_support_representative(anchor) {
                support_reductions += 1;
                continue;
            }
            let mut left_caps = caps_descending(reverse, &cap_words, m);
            let mut right_caps = caps_descending(anchor, &cap_words, m);
            // Separated mass-eight windows have been excluded at lag 716.
            if m == 8 {
                let upper = if capped_at_six { 6 } else { 7 };
                left_caps[WIDTH - 1] = left_caps[WIDTH - 1].min(upper);
                right_caps[WIDTH - 1] = right_caps[WIDTH - 1].min(upper);
            }
            if let Some(cap) = far_cap {
                left_caps[WIDTH - 1] = left_caps[WIDTH - 1].min(cap);
                right_caps[WIDTH - 1] = right_caps[WIDTH - 1].min(cap);
            }
            let mut anchored_span = None;
            let refine_anchor = (8..=10).contains(&m) || (m == 11 && far_cap == Some(7));
            if refine_anchor && left_caps[WIDTH - 1] >= 7 {
                let lifts = local_lifts(anchor, WIDTH);
                let (far, covered, _) =
                    choose_far_windows(anchor, &lifts, &all_lifts, left_caps[WIDTH - 1], true);
                if far == 0 {
                    // All exterior copies would lie within twelve sites of
                    // an end of the anchor, where at most 2*m copies fit.
                    assert!(WEIGHT > 3 * m);
                    continue;
                }
                left_caps[WIDTH - 1] = far;
                right_caps[WIDTH - 1] = far;
                anchored_span = covered;
            }
            let global = left_caps[WIDTH - 1];
            assert_eq!(global, right_caps[WIDTH - 1]);
            let cap = left_caps[0].max(right_caps[0]);
            let n = WEIGHT - m;
            let centers: Vec<_> = (WIDTH..=2 * MARGIN)
                .map(|lag| (cap - 1).min((2 * (2 * WIDTH - 1 - lag)) as u32))
                .collect();
            let far_centers: [u32; MARGIN] =
                std::array::from_fn(|i| (global - 1).min((2 * (MARGIN - i)) as u32));
            let far_window = anchored_span.or_else(|| {
                far_window_mass(anchor, &words, global, cap).map(|mass| FarCoverage {
                    spans: 1,
                    total_mass: mass,
                })
            });
            let (rank_baseline, covered_mass) =
                far_window.map_or((global, 0), |coverage| (global - 1, coverage.total_mass));
            let max_t = 4 * centers.iter().sum::<u32>();
            let max_error = max_t.min((n + max_t) / 2);
            let left = margins(anchor, &strips, &left_caps, m);
            let right = margins(reverse, &strips, &right_caps, m);
            let right_best = right.iter().map(|r| 2 * r.mixed + r.excess).max().unwrap();
            let base = m * m + n * global;
            let mut left_exact = vec![None; left.len()];
            let mut right_exact = vec![None; right.len()];
            let mut precise_covered_mass = None;
            let mut anchor_far_words = None;
            for (left_index, l) in left.iter().enumerate() {
                if base + 2 * l.mixed + l.excess + right_best + max_error < REQUIRED {
                    continue;
                }
                let prefix = anchor.shifted(MARGIN).join(l.word);
                'right: for (right_index, r) in right.iter().enumerate() {
                    let rank_bound = (n * cap).min(n * global + l.excess + r.excess);
                    let fixed = m * m + 2 * (l.mixed + r.mixed) + rank_bound;
                    if fixed + max_error < REQUIRED {
                        continue;
                    }
                    let combined = prefix.join(r.word.reverse(MARGIN).shifted(WIDTH + MARGIN));
                    let mut t = 0;
                    for (i, &center) in centers.iter().enumerate() {
                        let h = combined.product(combined.shr(WIDTH + i));
                        if h > 4 {
                            continue 'right;
                        }
                        t += (4 - h) * center;
                    }
                    if fixed + t.min((n + t) / 2) < REQUIRED
                        || !valid(combined, WIDTH + 2 * MARGIN, m)
                    {
                        continue;
                    }
                    initial_count += 1;
                    let initial_length = WIDTH + 2 * MARGIN;
                    if use_support_order && has_earlier_maximum_mass_window(combined, initial_length, anchor, m) {
                        earlier_window_reductions += 1;
                        continue;
                    }
                    let early_bound = uniform_exterior_bound(
                        combined,
                        initial_length,
                        m,
                        global,
                        far_window.map(|coverage| coverage.total_mass),
                        // In block coordinates the crossing starts are 25..=36,
                        // or 13..=24 relative to the anchor. The opposite end
                        // uses the caps of the reflected anchor.
                        [&right_caps, &left_caps],
                    );
                    if early_bound < REQUIRED as i32 {
                        split_max = Some(split_max.unwrap_or(0).max(early_bound));
                        continue;
                    }
                    let far_t: u32 = far_centers
                        .iter()
                        .enumerate()
                        .map(|(i, center)| (4 - combined.product(combined.shr(WIDTH + i))) * center)
                        .sum();
                    let left_options = left_exact[left_index].get_or_insert_with(|| {
                        exact_side_options(reverse, l, &left_caps, rank_baseline, &far_centers, m)
                    });
                    let right_options = right_exact[right_index].get_or_insert_with(|| {
                        exact_side_options(anchor, r, &right_caps, rank_baseline, &far_centers, m)
                    });
                    let core = (2
                        * (m * m + 2 * (l.mixed + r.mixed) + n * rank_baseline + covered_mass)
                        + n
                        + far_t) as i32;
                    let left_score = left_options
                        .iter()
                        .map(|(score, _)| *score)
                        .max()
                        .unwrap_or(i32::MIN / 4);
                    let right_score = right_options
                        .iter()
                        .map(|(score, _)| *score)
                        .max()
                        .unwrap_or(i32::MIN / 4);
                    let exact = core + left_score + right_score;
                    exact_max = Some(exact_max.unwrap_or(0).max(exact.div_euclid(2)));
                    if exact < 2 * REQUIRED as i32 {
                        continue;
                    }
                    exact_count += 1;
                    let tightened = if far_window.is_some_and(|coverage| coverage.spans == 1) {
                        *precise_covered_mass.get_or_insert_with(|| {
                            anchor_count += 1;
                            let bound = exact_far_mass(anchor, &words, global);
                            covered_mass.min(bound)
                        })
                    } else {
                        covered_mass
                    };
                    let final_upper = (exact - 2 * (covered_mass - tightened) as i32).div_euclid(2);
                    tightened_max = Some(tightened_max.unwrap_or(0).max(final_upper));
                    if final_upper >= REQUIRED as i32 {
                        final_count += 1;
                        let mut matched = false;
                        let reduced_core = core - 2 * (covered_mass - tightened) as i32;
                        for &(left_score, left_word) in left_options.iter() {
                            if reduced_core + left_score + right_score < 2 * REQUIRED as i32 {
                                continue;
                            }
                            let prefix = left_word.reverse(3 * WIDTH - 2);
                            for &(right_score, right_word) in right_options.iter() {
                                if reduced_core + left_score + right_score < 2 * REQUIRED as i32 {
                                    continue;
                                }
                                let joined =
                                    prefix.join(right_word.shr(WIDTH).shifted(3 * WIDTH - 2));
                                if valid(joined, WIDTH + 4 * MARGIN, m) {
                                    matched = true;
                                    joined_pair_count += 1;
                                    // Any realization has a first reflection representative
                                    // among all of its maximum-mass windows.
                                    if use_support_order && has_earlier_maximum_mass_window(joined, FULL_LENGTH, anchor, m) {
                                        earlier_window_reductions += 1;
                                        continue;
                                    }
                                    // The anchor is part of the joined block. Any
                                    // word compatible with the whole block must
                                    // first be compatible with this fixed subset.
                                    let far_words = anchor_far_words.get_or_insert_with(|| {
                                        all_lifts[..=global as usize]
                                            .iter()
                                            .map(|group| {
                                                group.iter().copied()
                                                    .filter(|&(word, _)| far_compatible(anchor, word))
                                                    .collect()
                                            })
                                            .collect::<Vec<Vec<_>>>()
                                    });
                                    let far = full_far_cap(
                                        joined,
                                        WIDTH + 4 * MARGIN,
                                        far_words,
                                        global,
                                    );
                                    far_counts[far as usize] += 1;
                                    let near_mass = (joined.mass() - m + 4 * global).min(n);
                                    let raw = reduced_core + left_score + right_score;
                                    let reduction = 2
                                        * (rank_baseline.saturating_sub(far) * (n - near_mass))
                                            as i32;
                                    let tightened = raw - reduction;
                                    far_mass_max = Some(
                                        far_mass_max.unwrap_or(0).max(tightened.div_euclid(2)),
                                    );
                                    if tightened >= 2 * REQUIRED as i32 {
                                        far_mass_survivors += 1;
                                        if try_relaxed && far > 0 {
                                            // The folded cap already bounds all distant windows.
                                            // A relaxed bound below the target closes this block
                                            // without searching for a common binary lift.
                                            let (quick, _, _) = split_rank_bound(
                                                joined, m, global, far, None, true,
                                            );
                                            if quick < REQUIRED as i32 {
                                                split_max = Some(split_max.unwrap_or(0).max(quick));
                                                continue;
                                            }
                                        }
                                        if !local_lift_exists(joined, FULL_LENGTH) {
                                            continue;
                                        }
                                        lift_count += 1;
                                        let lifts = local_lifts(joined, FULL_LENGTH);
                                        debug_assert!(!lifts.is_empty());
                                        let (refined, covered, _) =
                                            choose_far_windows(joined, &lifts, far_words, far, false);
                                        let covered = covered.map(|coverage| coverage.total_mass);
                                        let original_covered = if refined == far || refined == 0 {
                                            contained_high_window_mass(joined, far, far_words)
                                        } else {
                                            None
                                        };
                                        let (bound, left_cases, right_cases) =
                                            if refined == 0 && WEIGHT - joined.mass() > 2 * m {
                                                (0, 0, 0)
                                            } else {
                                                let covered = match (covered, original_covered) {
                                                    (Some(a), Some(b)) => Some(a.min(b)),
                                                    (Some(a), None) | (None, Some(a)) => Some(a),
                                                    (None, None) => None,
                                                };
                                                let cap = if refined == 0 { far } else { refined };
                                                split_rank_bound(joined, m, global, cap, covered, false)
                                            };
                                        split_work += left_cases + right_cases;
                                        split_max = Some(split_max.unwrap_or(0).max(bound));
                                        if bound >= REQUIRED as i32 {
                                            if use_support_order {
                                                println!("earlier_support_reductions={support_reductions}");
                                                println!("earlier_window_reductions={earlier_window_reductions}");
                                            }
                                            println!("split residual {joined:?} far={far} split_bound={bound} earlier={} left={left_cases} right={right_cases}", tightened.div_euclid(2));
                                            println!("first_residual representative={anchors} occupied={} doubled={} far_cap={global}", anchor.positive, anchor.double);
                                            return;
                                        }
                                    }
                                }
                            }
                        }
                        if matched {
                            joined_count += 1;
                        }
                    }
                }
            }
        }
        if use_support_order {
            println!("earlier_support_reductions={support_reductions}");
            println!("earlier_window_reductions={earlier_window_reductions}");
        }
        println!("m={m} anchor_start={anchor_start} anchor_stop={anchors} initial={initial_count} exact={exact_count} final={final_count} joined={joined_count} feasible_extension_pairs={joined_pair_count} lifts_after_folded_bounds={lift_count} folded_far_counts={far_counts:?} tightened={far_mass_survivors} tightened_max={far_mass_max:?} split_survivors=0 split_max={split_max:?} split_work={split_work} checked_anchors={anchor_count} maxima={exact_max:?},{tightened_max:?}");
    }
}
