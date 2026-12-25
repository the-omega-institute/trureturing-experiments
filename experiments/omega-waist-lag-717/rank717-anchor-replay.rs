const WIDTH: usize = 12;
const MARGIN: usize = WIDTH - 1;
const WEIGHT: u32 = 58;
const REQUIRED: u32 = 540;

#[derive(Clone, Copy, Debug)]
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

fn binary_overlap(lag: usize) -> u32 {
    30 - 4 * lag.min(7) as u32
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
    // The starts of distant maximum-mass windows differ by at most 22.
    // Their union lies in 34 sites and has at most 4(34-12) distant
    // pairs of copies, so the rank-separation bound gives cap + 12.
    Some(exterior_cap + 12)
}

fn digit(word: Word, index: usize) -> i32 {
    word.shr(index).prefix(1).mass() as i32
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
    let mut candidates = vec![start];
    for i in 0..MARGIN {
        let position = 2 * WIDTH - 1 + i;
        let mut next = Vec::new();
        for prefix in candidates {
            for value in 0..=2 {
                let extension = prefix.join(Word::from_ternary(value, 1).shifted(position));
                if valid(extension, position + 1, bound) {
                    next.push(extension);
                }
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
        if window_masses
            .iter()
            .enumerate()
            .any(|(i, &mass)| mass > caps[i] as i32)
        {
            continue;
        }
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
    let sites: Vec<_> = (0..length).filter(|&i| digit(word, i) == 1).collect();
    let mut same = vec![0; length];
    let mut different = vec![0; length];
    for d in 1..length {
        let lower = word.overlap_lower(word.shr(d));
        same[d] = lower;
        different[d] = lower;
    }

    fn choose(
        sites: &[usize],
        bits: &mut [bool],
        position: usize,
        same: &mut [u32],
        different: &mut [u32],
    ) -> bool {
        if position == sites.len() {
            return true;
        }
        let x = sites[position];
        let values = if position == 0 {
            &[false][..]
        } else {
            &[false, true][..]
        };
        for &value in values {
            let mut valid = true;
            bits[position] = value;
            for prior in 0..position {
                let d = x - sites[prior];
                if value == bits[prior] {
                    same[d] += 1;
                    valid &= same[d] <= binary_overlap(d);
                } else {
                    different[d] += 1;
                    valid &= d < WIDTH || different[d] <= 2;
                }
            }
            if valid && choose(sites, bits, position + 1, same, different) {
                return true;
            }
            for prior in 0..position {
                let d = x - sites[prior];
                if value == bits[prior] {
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
        &mut vec![false; sites.len()],
        0,
        &mut same,
        &mut different,
    )
}

fn full_far_cap(joined: Word, length: usize, words_by_mass: &[Vec<Word>], anchor_cap: u32) -> u32 {
    (1..=anchor_cap)
        .rev()
        .find(|&mass| {
            words_by_mass[mass as usize]
                .iter()
                .any(|&word| compatible_cluster(word, joined, length))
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
    base: i32,
    center: [i32; MARGIN],
    budget: i32,
    occupied: Vec<usize>,
    mixed_coefficient: [i32; END_LENGTH],
    cross_penalty: [i32; END_LENGTH],
    best: [i32; 4],
    count: usize,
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

    fn visit(&mut self, i: usize, mass: i32) {
        let known = self.occupied.partition_point(|&j| j < FULL_LENGTH);
        self.visit_occupied(i, mass, known);
    }

    fn visit_occupied(&mut self, start: usize, mass: i32, known: usize) {
        self.count += 1;
        let scores = self.score_occupied(&self.occupied[known..]);
        for (best, score) in self.best.iter_mut().zip(scores) {
            *best = (*best).max(score);
        }
        for i in start..JOIN_LENGTH {
            let first = i + 1 - WIDTH;
            let running: i32 = self.site[first..i].iter().sum();
            let window_cap = if first >= FULL_LENGTH {
                self.external_cap
            } else {
                self.full_width_cap
            };
            let mut cap = self.singleton_caps[i - FULL_LENGTH]
                .min(window_cap - running)
                .min(self.budget - mass);
            if i < FULL_LENGTH + WIDTH {
                let first_exterior_mass: i32 = self.site[FULL_LENGTH..i].iter().sum();
                cap = cap.min(self.external_cap - first_exterior_mass);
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
                    continue;
                }
                self.change_pairs(i, digit, 1);
                self.site[i] = digit;
                self.occupied.push(i);
                self.visit_occupied(i + 1, mass + digit, known);
                assert_eq!(self.occupied.pop(), Some(i));
                self.site[i] = 0;
                self.change_pairs(i, digit, -1);
            }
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

fn split_rank_bound(
    block: Word,
    m: u32,
    global: u32,
    far: u32,
    covered: Option<u32>,
) -> (i32, usize, usize) {
    assert!(far >= 1);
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
    right.visit(FULL_LENGTH, 0);
    left.visit(FULL_LENGTH, 0);
    let fixed = full_near_total(block, FULL_LENGTH) + budget * base + covered;
    let bound = (1..=4)
        .map(|slope| {
            let offset = slope * (slope - 1) / 2;
            (slope * fixed
                + offset * budget
                + base_error
                + left.best[slope as usize - 1]
                + right.best[slope as usize - 1])
                .div_euclid(slope)
        })
        .min()
        .unwrap();
    (bound, left.count, right.count)
}

fn contained_high_window_mass(block: Word, far: u32, words_by_mass: &[Vec<Word>]) -> Option<u32> {
    if far < 5 {
        return None;
    }
    let compatible: Vec<_> = words_by_mass[far as usize]
        .iter()
        .copied()
        .filter(|&word| compatible_cluster(word, block, FULL_LENGTH))
        .collect();
    if compatible.iter().enumerate().any(|(i, &word)| {
        compatible[i + 1..]
            .iter()
            .any(|&other| far_compatible(word, other))
    }) {
        None
    } else {
        Some(far + 12)
    }
}

#[derive(Clone, Copy)]
struct Lift {
    lower: u64,
    upper: u64,
    internal: [u32; WIDTH],
}

fn local_lifts(word: Word, length: usize) -> Vec<Lift> {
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
        let internal = std::array::from_fn(|lag: usize| same(lag));
        if (1..WIDTH).all(|lag: usize| internal[lag] <= binary_overlap(lag))
            && (WIDTH..length).all(|lag: usize| same(lag) <= 2 && different(lag) <= 2)
        {
            lifts.push(Lift {
                lower,
                upper,
                internal,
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

fn compatibility(block: Word, word: Word) -> bool {
    (0..FULL_LENGTH).all(|d| block.shr(d).product(word) <= 4)
        && (1..WIDTH).all(|d| word.shr(d).product(block) <= 4)
}

fn compatible_lifts(block: Lift, word: Lift) -> bool {
    (1..WIDTH).all(|lag: usize| block.internal[lag] + word.internal[lag] <= binary_overlap(lag))
        && (0..FULL_LENGTH).all(|d| directed_cross(word, block, d))
        && (1..WIDTH).all(|d| directed_cross(block, word, d))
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

fn separated_pair(block: Lift, far: &[(Word, Vec<Lift>)]) -> bool {
    let eligible: Vec<_> = far
        .iter()
        .filter_map(|(word, assignments)| {
            let lifts: Vec<_> = assignments
                .iter()
                .copied()
                .filter(|&lift| compatible_lifts(block, lift))
                .collect();
            (!lifts.is_empty()).then_some((*word, lifts))
        })
        .collect();
    for (i, &(a, ref first)) in eligible.iter().enumerate() {
        for (b, second) in &eligible[i + 1..] {
            if !far_compatible(a, *b) {
                continue;
            }
            for &a in first {
                for &b in second {
                    if (1..WIDTH).all(|lag| {
                        block.internal[lag] + a.internal[lag] + b.internal[lag]
                            <= binary_overlap(lag)
                    }) && compatible_cross(a, b)
                    {
                        return true;
                    }
                }
            }
        }
    }
    false
}

fn tight_coverage(block: Word, candidates: &[(Word, Vec<Lift>)], mass: u32) -> u32 {
    let mut coverage = mass;
    let last_tested_distance = 2 * MARGIN;
    for distance in 1..=last_tested_distance {
        let length = WIDTH + distance;
        let excess = (0..=2 * length as u32)
            .take_while(|&e| e * (e + 1) / 2 <= 4 * (length - WIDTH) as u32)
            .last()
            .unwrap();
        if distance >= WIDTH && mass + excess <= coverage {
            continue;
        }
        let overlap = WIDTH.saturating_sub(distance);
        for &(first, _) in candidates {
            for &(second, _) in candidates {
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
                    || !(0..FULL_LENGTH).all(|d| block.shr(d).product(joint) <= 4)
                    || !(1..length).all(|d| joint.shr(d).product(block) <= 4)
                {
                    continue;
                }
                let max_mass = if overlap > 0 {
                    joint.mass()
                } else {
                    (mass + excess).min(joint.mass() + 2 * (distance - WIDTH) as u32)
                };
                coverage = coverage.max(max_mass);
            }
        }
    }
    coverage
}

fn choose_far_windows(
    block: Word,
    block_lifts: &[Lift],
    words_by_mass: &[Vec<(Word, Vec<Lift>)>],
    upper_mass: u32,
) -> (u32, Option<u32>, usize) {
    for mass in (1..=upper_mass).rev() {
        let candidates: Vec<_> = words_by_mass[mass as usize]
            .iter()
            .filter(|(word, lifts)| {
                compatibility(block, *word)
                    && block_lifts.iter().any(|&first| {
                        lifts.iter().any(|&second| compatible_lifts(first, second))
                    })
            })
            .cloned()
            .collect();
        if candidates.is_empty() {
            continue;
        }
        let can_occur_separately =
            mass <= 4 || block_lifts.iter().any(|&lift| separated_pair(lift, &candidates));
        let covered = (!can_occur_separately).then(|| tight_coverage(block, &candidates, mass));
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
    let strips: Vec<_> = (0..3_u32.pow(MARGIN as u32))
        .map(|i| Word::from_ternary(i, MARGIN))
        .collect();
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
        let mut split_survivors = 0;
        let mut split_max = None;
        let mut split_work = 0_usize;
        let mut exact_max = None;
        let mut tightened_max = None;
        let anchor_limit = std::env::var("WAIST717_ANCHOR_LIMIT")
            .ok()
            .map(|v| v.parse::<usize>().unwrap())
            .unwrap_or(usize::MAX);
        let anchor_start = std::env::var("WAIST717_ANCHOR_START")
            .ok()
            .map(|value| value.parse::<usize>().unwrap())
            .unwrap_or(0);
        let split_off: std::collections::BTreeSet<usize> = std::env::var("WAIST717_SEPARATE_ANCHORS")
            .map(|raw| raw.split(',').map(|field| field.parse().unwrap()).collect())
            .unwrap_or_default();
        assert!(split_off.iter().all(|&index| anchor_start < index && index <= anchor_limit));
        let mut omitted = Vec::new();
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
            if split_off.contains(&anchors) {
                omitted.push((anchors, anchor.positive, anchor.double));
                continue;
            }
            if anchors % 250 == 0 {
                eprintln!("mass {m}, anchors {anchors}, initial {initial_count}, split outcomes {far_mass_survivors}, surviving {split_survivors}, maximum {split_max:?}, split visits {split_work}");
            }
            let mut left_caps = caps_descending(reverse, &cap_words, m);
            let mut right_caps = caps_descending(anchor, &cap_words, m);
            // Separated mass-eight windows have been excluded at lag 717.
            if m == 8 {
                left_caps[WIDTH - 1] = left_caps[WIDTH - 1].min(7);
                right_caps[WIDTH - 1] = right_caps[WIDTH - 1].min(7);
            }
            let mut anchored_span = None;
            if m == 9 && left_caps[WIDTH - 1] >= 7 {
                let lifts = local_lifts(anchor, WIDTH);
                let (far, covered, _) =
                    choose_far_windows(anchor, &lifts, &lift_candidates, left_caps[WIDTH - 1]);
                if far == 0 {
                    // All exterior copies would lie within eleven sites of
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
            let far_window = anchored_span.or_else(|| far_window_mass(anchor, &words, global, cap));
            let (rank_baseline, covered_mass) =
                far_window.map_or((global, 0), |mass| (global - 1, mass));
            let max_t = 4 * centers.iter().sum::<u32>();
            let max_error = max_t.min((n + max_t) / 2);
            let left = margins(anchor, &strips, &left_caps, m);
            let right = margins(reverse, &strips, &right_caps, m);
            let right_best = right.iter().map(|r| 2 * r.mixed + r.excess).max().unwrap();
            let base = m * m + n * global;
            let mut left_exact = vec![None; left.len()];
            let mut right_exact = vec![None; right.len()];
            let mut precise_covered_mass = None;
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
                    let tightened = if far_window.is_some() {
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
                                    if local_lift_exists(joined, WIDTH + 4 * MARGIN) {
                                        lift_count += 1;
                                        let far = full_far_cap(
                                            joined,
                                            WIDTH + 4 * MARGIN,
                                            &words_by_mass,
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
                                            let lifts = local_lifts(joined, FULL_LENGTH);
                                            debug_assert!(!lifts.is_empty());
                                            let (refined, covered, _) =
                                                choose_far_windows(joined, &lifts, &lift_candidates, far);
                                            let original_covered = if refined == far || refined == 0 {
                                                contained_high_window_mass(joined, far, &words_by_mass)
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
                                                    split_rank_bound(joined, m, global, cap, covered)
                                                };
                                            split_work += left_cases + right_cases;
                                            split_max = Some(split_max.unwrap_or(0).max(bound));
                                            if bound >= REQUIRED as i32 {
                                                split_survivors += 1;
                                                println!("split residual {joined:?} far={far} split_bound={bound} earlier={} left={left_cases} right={right_cases}", tightened.div_euclid(2));
                                            }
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
        assert_eq!(omitted.len(), split_off.len());
        println!("separately_checked={omitted:?}");
        println!("m={m} anchor_start={anchor_start} anchor_stop={anchors} initial={initial_count} exact={exact_count} final={final_count} joined={joined_count} feasible_extension_pairs={joined_pair_count} lifts={lift_count} far_counts={far_counts:?} tightened={far_mass_survivors} tightened_max={far_mass_max:?} split_survivors={split_survivors} split_max={split_max:?} split_work={split_work} checked_anchors={anchor_count} maxima={exact_max:?},{tightened_max:?}");
    }
}
