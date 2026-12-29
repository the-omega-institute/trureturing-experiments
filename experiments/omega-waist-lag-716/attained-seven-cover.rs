mod short_leg_budget {
    include!("short-leg-budget.rs");
}
#[path = "span-binary-budgets.rs"]
mod span_binary_budgets;

const WIDTH: usize = 13;
const MARGIN: usize = WIDTH - 1;
const WEIGHT: u32 = 58;
const REQUIRED: u32 = 548;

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
    // The starts of distant maximum-mass windows differ by at most 18.
    // Their union lies in 28 sites and has at most 4(28-10) distant
    // pairs of copies, so the rank-separation bound gives cap + 11.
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

    fn score(&self) -> [i32; 4] {
        let mut prefix = [0; END_LENGTH + 1];
        let site = &self.site[FULL_LENGTH..];
        for i in 0..END_LENGTH {
            prefix[i + 1] = prefix[i] + site[i];
        }
        let cap: [i32; MARGIN] = std::array::from_fn(|i| prefix[i + WIDTH] - prefix[i]);
        let mut rank = 0;
        let mut exact_mass = 0;
        let mut mixed = 0;
        let mut correction = 0;
        for y in 0..END_LENGTH {
            let v = site[y];
            if v == 0 {
                continue;
            }
            if y < MARGIN {
                rank += v * (prefix[y + WIDTH] - self.base);
                exact_mass += v;
            } else {
                let first = y - MARGIN;
                let bound = cap[first..]
                    .iter()
                    .copied()
                    .max()
                    .unwrap_or(self.base)
                    .max(self.base);
                rank += v * (bound - self.base);
            }
            mixed += v * self.mixed_coefficient[y];
            correction -= v * self.cross_penalty[y];
            if y >= WIDTH {
                for x in 0..=y - WIDTH {
                    if site[x] == 0 {
                        continue;
                    }
                    let first = (y - MARGIN).max(MARGIN);
                    let actual = if x + WIDTH > first {
                        prefix[x + WIDTH] - prefix[first]
                    } else {
                        0
                    };
                    correction += v * site[x] * (actual - self.center[y - x - WIDTH]);
                }
            }
        }
        std::array::from_fn(|i| {
            let slope = (i + 1) as i32;
            slope * (rank + 2 * mixed) + correction - slope * (slope - 1) / 2 * exact_mass
        })
    }

    fn visit(&mut self, i: usize, mass: i32) {
        if i == JOIN_LENGTH {
            self.count += 1;
            let scores = self.score();
            for (best, score) in self.best.iter_mut().zip(scores) {
                *best = (*best).max(score);
            }
            return;
        }
        let first = i + 1 - WIDTH;
        let running: i32 = self.site[first..i].iter().sum();
        let window_cap = if first >= FULL_LENGTH {
            self.external_cap
        } else {
            self.full_width_cap
        };
        let cap = self.singleton_caps[i - FULL_LENGTH]
            .min(window_cap - running)
            .min(self.budget - mass);
        if cap < 0 {
            return;
        }
        self.site[i] = 0;
        self.visit(i + 1, mass);
        for v in 1..=cap {
            let allowed = self.occupied.iter().all(|&j| {
                let lag = i - j;
                if lag < WIDTH {
                    self.short[lag] + (v + self.site[j] - 2).max(0) <= binary_overlap(lag) as i32
                } else {
                    self.long[lag] + v * self.site[j] <= 4
                }
            });
            if !allowed {
                continue;
            }
            for &j in &self.occupied {
                let lag = i - j;
                if lag < WIDTH {
                    self.short[lag] += (v + self.site[j] - 2).max(0);
                } else {
                    self.long[lag] += v * self.site[j];
                }
            }
            self.site[i] = v;
            self.occupied.push(i);
            self.visit(i + 1, mass + v);
            assert_eq!(self.occupied.pop(), Some(i));
            for &j in &self.occupied {
                let lag = i - j;
                if lag < WIDTH {
                    self.short[lag] -= (v + self.site[j] - 2).max(0);
                } else {
                    self.long[lag] -= v * self.site[j];
                }
            }
        }
        self.site[i] = 0;
    }
}

#[derive(Clone, Copy, Default)]
struct TwoBlockEndScore {
    word: Word,
    linear: i32,
    correction: i32,
    midpoint: i32,
}

struct TwoBlockEnd {
    length: usize,
    cross_initial: LongOverlaps,
    cross_blocked: u128,
    other_reversed: Word,
    cross_origin: usize,
    occupied: Vec<usize>,
    mixed_weights: [i32; END_LENGTH],
    cross_weights: [i32; END_LENGTH],
    midpoint_weights: [i32; END_LENGTH],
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
    best: [i32; 4],
    best3_nonempty: i32,
    best3_midpoint: i32,
    count: usize,
}

impl TwoBlockEnd {
    fn new(
        word: Word,
        length: usize,
        other_word: Word,
        other_length: usize,
        full_width_cap: i32,
        external_cap: i32,
        base: i32,
        far: i32,
        budget: i32,
        short_used: &[u32; WIDTH],
    ) -> Self {
        let mut side = Self {
            length,
            cross_initial: LongOverlaps::default(),
            cross_blocked: 0,
            other_reversed: other_word.reverse(other_length),
            cross_origin: FULL_LENGTH + 1 - other_length,
            occupied: Vec::with_capacity(JOIN_LENGTH),
            mixed_weights: [0; END_LENGTH],
            cross_weights: [0; END_LENGTH],
            midpoint_weights: [0; END_LENGTH],
            site: [0; JOIN_LENGTH],
            long: [0; JOIN_LENGTH],
            short: short_used.map(|used| used as i32),
            singleton_caps: [2; END_LENGTH],
            full_width_cap,
            external_cap,
            far_cap: far,
            base,
            center: std::array::from_fn(|i| (far - 1).min((2 * (MARGIN - i)) as i32)),
            budget,
            best: [i32::MIN / 4; 4],
            best3_nonempty: i32::MIN / 4,
            best3_midpoint: i32::MIN / 4,
            count: 0,
        };
        for i in 0..length {
            side.site[i] = digit(word, i);
            if side.site[i] > 0 {
                side.occupied.push(i);
            }
        }
        let mut cross = [0; JOIN_LENGTH + FULL_LENGTH];
        for i in 0..length {
            for j in 0..other_length {
                cross[i + FULL_LENGTH - j] += digit(other_word, j) * side.site[i];
            }
        }
        for (lag, &count) in cross[..length + FULL_LENGTH].iter().enumerate() {
            if count > 4 {
                side.cross_blocked |= 1_u128 << lag;
            } else {
                side.cross_initial.set_initial(lag, count);
            }
        }
        for d in WIDTH..length {
            side.long[d] = word.product(word.shr(d)) as i32;
        }
        for i in length..length + END_LENGTH {
            let local_index = i - length;
            for &j in &side.occupied {
                let lag = i - j;
                let mass = side.site[j];
                if lag < WIDTH {
                    side.mixed_weights[local_index] += mass;
                } else if lag <= 2 * MARGIN {
                    side.cross_weights[local_index] += mass * side.center[lag - WIDTH];
                    if lag == 2 * MARGIN && side.center[lag - WIDTH] == 2 {
                        side.midpoint_weights[local_index] += mass;
                    }
                }
            }
            for v in (1..=2).rev() {
                if (0..other_length)
                    .all(|j| cross[i + FULL_LENGTH - j] + v * digit(other_word, j) <= 4)
                    && (0..length).all(|j| {
                        let lag = i - j;
                        if lag < WIDTH {
                            side.short[lag] + (v + side.site[j] - 2).max(0)
                                <= binary_overlap(lag) as i32
                        } else {
                            side.long[lag] + v * side.site[j] <= 4
                        }
                    })
                {
                    side.singleton_caps[i - length] = v;
                    break;
                }
                side.singleton_caps[i - length] = 0;
            }
        }
        side
    }

    fn omit_center_correction(&mut self, distance: usize) {
        let weight = std::mem::take(&mut self.center[distance - WIDTH]);
        for (offset, penalty) in self.cross_weights.iter_mut().enumerate() {
            let position = self.length + offset;
            if let Some(known) = position.checked_sub(distance).filter(|&j| j < self.length) {
                *penalty -= weight * self.site[known];
            }
        }
    }

    fn visit(&mut self) {
        self.visit_occupied(self.length, 0, 0, TwoBlockEndScore::default(), self.cross_initial);
    }

    fn relaxed_scores(&self) -> [i32; 4] {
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
        std::array::from_fn(|index| {
            let slope = index as i32 + 1;
            let intercept = slope * (slope - 1) / 2;
            let mut halves = [Vec::new(), Vec::new()];
            for y in 0..END_LENGTH {
                let (cap, offset) = if y < MARGIN {
                    // The center also sees the part of the prefix before y.
                    (prefix_caps[y], intercept)
                } else {
                    let cap = windows[y - MARGIN..].iter().copied().fold(self.base, i32::max);
                    (cap, 0)
                };
                // For a long pair wholly in this end, its exterior centers
                // and right endpoint fit in the far window starting at MARGIN.
                // The geometric center cap also holds, so dropping the
                // correction for this pair can only increase the score.
                let score = slope * (cap - self.base + 2 * self.mixed_weights[y])
                    - self.cross_weights[y] - offset;
                if score > 0 {
                    halves[y / MARGIN].extend(std::iter::repeat_n(score, self.singleton_caps[y] as usize));
                }
            }
            let mut copies = Vec::new();
            // These end strips belong to gaps of at least 48 sites. The
            // window beginning at MARGIN is far from both fixed blocks.
            for (mut half, cap) in halves.into_iter().zip([self.external_cap, self.far_cap]) {
                half.sort_unstable_by(|a, b| b.cmp(a));
                copies.extend(half.into_iter().take(cap as usize));
            }
            copies.sort_unstable_by(|a, b| b.cmp(a));
            copies.into_iter().take(self.budget as usize).sum()
        })
    }

    fn conditioned_scores(&self) -> [i32; 4] {
        let mut slots = [0; END_LENGTH + 1];
        for (index, &cap) in self.singleton_caps.iter().enumerate() {
            slots[index + 1] = slots[index] + cap;
        }
        let early_cap = self.external_cap.min(self.budget).min(slots[MARGIN]);
        let mut best = [0; 4];
        for early_mass in 0..=early_cap {
            let late_cap = self.far_cap.min(self.budget - early_mass);
            let mut late_rank_caps = [self.base; MARGIN + 1];
            for start in (0..MARGIN).rev() {
                let early_slots = slots[MARGIN] - slots[start];
                let late_slots = slots[start + WIDTH] - slots[MARGIN];
                let window_cap = (early_mass.min(early_slots) + late_cap.min(late_slots))
                    .min(self.external_cap);
                late_rank_caps[start] = late_rank_caps[start + 1].max(window_cap);
            }
            for (index, maximum) in best.iter_mut().enumerate() {
                let slope = index as i32 + 1;
                let intercept = slope * (slope - 1) / 2;
                let mut early = Vec::new();
                let mut late = Vec::new();
                for position in 0..END_LENGTH {
                    let (rank_cap, offset) = if position < MARGIN {
                        let nearby_late_slots = slots[position + WIDTH] - slots[MARGIN];
                        (early_mass + late_cap.min(nearby_late_slots), intercept)
                    } else {
                        (late_rank_caps[position - MARGIN], 0)
                    };
                    let score = slope * (rank_cap - self.base + 2 * self.mixed_weights[position])
                        - self.cross_weights[position] - offset;
                    let copies = self.singleton_caps[position] as usize;
                    // The first half supplies exactly early_mass copies,
                    // even when a copy has negative score.
                    if position < MARGIN {
                        early.extend(std::iter::repeat_n(score, copies));
                    } else if score > 0 {
                        late.extend(std::iter::repeat_n(score, copies));
                    }
                }
                early.sort_unstable_by(|a, b| b.cmp(a));
                late.sort_unstable_by(|a, b| b.cmp(a));
                let score = early.into_iter().take(early_mass as usize).sum::<i32>()
                    + late.into_iter().take(late_cap as usize).sum::<i32>();
                *maximum = (*maximum).max(score);
            }
        }
        best
    }

    fn visit_occupied(
        &mut self, start: usize, mass: i32, early_mass: i32, score: TwoBlockEndScore,
        cross: LongOverlaps,
    ) {
        self.count += 1;
        let scores = self.end_scores(score, early_mass);
        self.best3_midpoint = self.best3_midpoint.max(scores[2] + score.midpoint);
        if early_mass > 0 {
            self.best3_nonempty = self.best3_nonempty.max(scores[2]);
        }
        for (best, score) in self.best.iter_mut().zip(scores) {
            *best = (*best).max(score);
        }
        if start == self.length + END_LENGTH || mass == self.budget {
            return;
        }
        let mut running: i32 = self.site[start + 1 - WIDTH..start].iter().sum();
        for i in start..self.length + END_LENGTH {
            let first = i + 1 - WIDTH;
            let window_cap = if first >= self.length {
                self.external_cap
            } else {
                self.full_width_cap
            };
            let mut cap = self.singleton_caps[i - self.length]
                .min(window_cap - running)
                .min(self.budget - mass);
            if i < self.length + WIDTH {
                cap = cap.min(self.external_cap - mass);
            }
            if i >= self.length + MARGIN {
                cap = cap.min(self.far_cap - (mass - early_mass));
            }
            // Align each occupied position j of the other block with
            // displacement counter i + FULL_LENGTH - j.
            let shift = i + self.cross_origin;
            let positive = u128::from(self.other_reversed.positive) << shift;
            let doubled = u128::from(self.other_reversed.double) << shift;
            let partners = LongOverlaps { ones: positive ^ doubled, twos: doubled, fours: 0 };
            if positive & self.cross_blocked != 0 {
                cap = 0;
            }
            for digit in 1..=cap {
                let Some(next_cross) = cross.add(partners, digit) else { break };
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
                    break;
                }
                self.change_pairs(i, digit, 1);
                let offset = i - self.length;
                let next_score = self.extend_score(score, offset, digit, early_mass);
                let next_early_mass = early_mass + if offset < MARGIN { digit } else { 0 };
                self.site[i] = digit;
                self.occupied.push(i);
                self.visit_occupied(i + 1, mass + digit, next_early_mass, next_score, next_cross);
                assert_eq!(self.occupied.pop(), Some(i));
                self.site[i] = 0;
                self.change_pairs(i, digit, -1);
            }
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

    fn extend_score(
        &self,
        mut score: TwoBlockEndScore,
        y: usize,
        value: i32,
        early_mass: i32,
    ) -> TwoBlockEndScore {
        let early_rank = if y < MARGIN {
            value * (2 * early_mass + value - self.base)
        } else {
            let near_early = score.word.prefix(MARGIN).shr(y - MARGIN).mass() as i32;
            value * near_early
        };
        score.linear += early_rank + 2 * value * self.mixed_weights[y];
        score.correction -= value * self.cross_weights[y];
        score.midpoint += value * self.midpoint_weights[y];
        if y >= WIDTH {
            let late_centers = score.word.shr(MARGIN);
            let mut earlier = score.word.prefix(y - WIDTH + 1).positive;
            while earlier != 0 {
                let x = earlier.trailing_zeros() as usize;
                earlier &= earlier - 1;
                let cap = self.center[y - x - WIDTH];
                if cap > 0 {
                    // The late common centers are at offsets 12 through x+12.
                    // They all precede y and cannot change in an extension.
                    let actual = late_centers.prefix(x + 1).mass() as i32;
                    score.correction += value * digit(score.word, x) * (actual - cap);
                }
            }
        }
        score.word.positive |= 1 << y;
        if value == 2 {
            score.word.double |= 1 << y;
        }
        score
    }

    fn end_scores(&self, score: TwoBlockEndScore, early_mass: i32) -> [i32; 4] {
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
    fn score_occupied(&self, end: &[usize]) -> ([i32; 4], i32) {
        let site = &self.site[self.length..self.length + END_LENGTH];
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
        let mut midpoint = 0;
        for (index, &position) in end.iter().enumerate() {
            let y = position - self.length;
            let v = site[y];
            if y < MARGIN {
                rank += v * (prefix[y + WIDTH] - self.base);
                exact_mass += v;
            } else {
                rank += v * (suffix_cap[y - MARGIN] - self.base);
            }
            mixed += v * self.mixed_weights[y];
            correction -= v * self.cross_weights[y];
            midpoint += v * self.midpoint_weights[y];
            for &earlier in &end[..index] {
                let x = earlier - self.length;
                let lag = y - x;
                if lag < WIDTH {
                    break;
                }
                if self.center[lag - WIDTH] == 0 {
                    continue;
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
        let scores = std::array::from_fn(|i| {
            let slope = (i + 1) as i32;
            let intercept = slope * (slope - 1) / 2;
            slope * (rank + 2 * mixed) + correction - intercept * exact_mass
        });
        (scores, scores[2] + midpoint)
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

fn middle_two_block_bound(
    block: Word,
    second: Word,
    global_cap: i32,
    third_cap: u32,
    base: i32,
    coverage: i32,
    short_used: &[u32; WIDTH],
    use_short_leg_bounds: bool,
) -> (i32, usize) {
    let budget = (WEIGHT - block.mass() - second.mass()) as i32;
    let cap = third_cap as i32;
    let h = second.mass() as i32;
    let mut ends = [
        TwoBlockEnd::new(block, WIDTH, second, WIDTH, global_cap, global_cap, base, cap, budget, short_used),
        TwoBlockEnd::new(
            block.reverse(WIDTH),
            WIDTH,
            second.reverse(WIDTH),
            WIDTH,
            global_cap,
            global_cap,
            base,
            cap,
            budget,
            short_used,
        ),
        TwoBlockEnd::new(second, WIDTH, block, WIDTH, h, h, base, cap, budget, short_used),
        TwoBlockEnd::new(
            second.reverse(WIDTH),
            WIDTH,
            block.reverse(WIDTH),
            WIDTH,
            h,
            h,
            base,
            cap,
            budget,
            short_used,
        ),
    ];
    let mut error: i32 = (WIDTH..=2 * MARGIN)
        .map(|d| (4 - ends[0].long[d]) * ends[0].center[d - WIDTH])
        .sum();
    if use_short_leg_bounds {
        // No long pair has both endpoints in a single anchor. Cross-anchor
        // pairs can only reduce the available budget of four per lag.
        let short_remaining = std::array::from_fn(|lag| {
            if lag < 7 { 0 } else { (binary_overlap(lag) - short_used[lag]) as i32 }
        });
        let (joint_error, capacities) = short_leg_budget::center_budget(cap, short_remaining, [4; MARGIN]);
        error = joint_error;
        for (index, &capacity) in capacities.iter().enumerate() {
            if capacity == 0 && ends[0].center[index] > 0 {
                for end in &mut ends {
                    end.omit_center_correction(WIDTH + index);
                }
            }
        }
    }
    let core = full_near_total(block, WIDTH) + full_near_total(second, WIDTH) + budget * base + coverage;
    let relaxed_upper = |end_scores: [[i32; 4]; 4]| (1..=4)
        .map(|slope| {
            let offset = slope * (slope - 1) / 2;
            let end_sum: i32 = end_scores.iter().map(|end| end[slope as usize - 1]).sum();
            (slope * core + offset * budget + error + end_sum).div_euclid(slope)
        })
        .min()
        .unwrap();
    let relaxed_ends = ends.each_ref().map(TwoBlockEnd::relaxed_scores);
    let first_upper = relaxed_upper(relaxed_ends);
    if first_upper < REQUIRED as i32 {
        return (first_upper, 0);
    }
    let conditioned_ends = std::array::from_fn(|end| {
        let conditioned = ends[end].conditioned_scores();
        std::array::from_fn(|slope| conditioned[slope].min(relaxed_ends[end][slope]))
    });
    let conditioned_upper = relaxed_upper(conditioned_ends);
    if conditioned_upper < REQUIRED as i32 {
        return (conditioned_upper, 0);
    }
    for end in &mut ends {
        end.visit();
    }
    let slope_three_end_sum: i32 = ends.iter().map(|end| end.best[2]).sum();
    let nonempty_penalty = ends
        .iter()
        .map(|end| end.best3_nonempty - end.best[2])
        .max()
        .unwrap();
    // If every exterior strip is empty, the first occupied site of
    // an exterior line is an interior center with a one-sided neighborhood.
    // At this center the rank-three intercept contributes three units of slack.
    let refined_three_end_sum = (-3).max(slope_three_end_sum + nonempty_penalty);
    let upper = (1..=4)
        .map(|slope| {
            let offset = slope * (slope - 1) / 2;
            (slope * core
                + offset * budget
                + error
                + if slope == 3 && base == cap {
                    refined_three_end_sum
                } else {
                    ends.iter().map(|end| end.best[slope as usize - 1]).sum()
                })
            .div_euclid(slope)
        })
        .min()
        .unwrap();
    let upper = if cap >= 3 && !use_short_leg_bounds {
        // A distance-24 pair has only one midpoint. A doubled midpoint
        // requires two lag-12 binary overlaps, and its endpoints must
        // both be single. Thus at most one uncorrected pair can
        // contribute a second midpoint copy.
        let remaining_midpoint = 4 - ends[0].long[2 * MARGIN];
        let refined_error = error - (remaining_midpoint - 1).max(0);
        let refined_ends: i32 = ends.iter().map(|end| end.best3_midpoint).sum();
        let improved = (3 * core + 3 * budget + refined_error + refined_ends).div_euclid(3);
        upper.min(improved)
    } else {
        upper
    };
    (upper, ends.iter().map(|end| end.count).sum())
}

#[derive(Clone, Copy, Default)]
struct LongOverlaps {
    ones: u128,
    twos: u128,
    fours: u128,
}

impl LongOverlaps {
    fn set_initial(&mut self, distance: usize, count: i32) {
        self.ones |= u128::from(count & 1 != 0) << distance;
        self.twos |= u128::from(count & 2 != 0) << distance;
        self.fours |= u128::from(count & 4 != 0) << distance;
    }

    fn at(self, distance: usize) -> i32 {
        let bit = 1_u128 << distance;
        i32::from(self.ones & bit != 0)
            + 2 * i32::from(self.twos & bit != 0)
            + 4 * i32::from(self.fours & bit != 0)
    }

    fn total(self, mask: u128) -> i32 {
        (self.ones & mask).count_ones() as i32
            + 2 * (self.twos & mask).count_ones() as i32
            + 4 * (self.fours & mask).count_ones() as i32
    }

    fn add(self, mut partners: Self, value: i32) -> Option<Self> {
        if value == 2 {
            if partners.fours != 0 {
                return None;
            }
            partners = Self { ones: 0, twos: partners.ones, fours: partners.twos };
        }
        let carry_to_twos = self.ones & partners.ones;
        let twos_xor = self.twos ^ partners.twos;
        let carry_to_fours = (self.twos & partners.twos) | (twos_xor & carry_to_twos);
        let fours_xor = self.fours ^ partners.fours;
        let carry_to_eights = (self.fours & partners.fours) | (fours_xor & carry_to_fours);
        let sum = Self {
            ones: self.ones ^ partners.ones,
            twos: twos_xor ^ carry_to_twos,
            fours: fours_xor ^ carry_to_fours,
        };
        // Each bit is a different lag. A count above four has an
        // eight's bit, or a four's bit together with a lower bit.
        let exceeds_four = carry_to_eights | (sum.fours & (sum.ones | sum.twos));
        (exceeds_four == 0).then_some(sum)
    }
}

const SHORT_LAG_MASK: u128 = (1 << WIDTH) - 2;
const LONG_LAG_MASK: u128 = !((1 << WIDTH) - 1);

#[derive(Clone, Copy)]
struct LeastFarWindow {
    second: Word,
    reversed: bool,
}

impl LeastFarWindow {
    fn precedes_second(self, occupied: u128, doubled: u128, start: usize, known: u64) -> bool {
        let mask = (1_u64 << WIDTH) - 1;
        let window = Word {
            positive: (occupied >> start) as u64 & mask,
            double: (doubled >> start) as u64 & mask,
        };
        let different = known & ((window.positive ^ self.second.positive)
            | (window.double ^ self.second.double));
        if different == 0 {
            return false;
        }
        let first_difference = if self.reversed {
            different.trailing_zeros()
        } else {
            u64::BITS - 1 - different.leading_zeros()
        };
        digit(window, first_difference as usize) < digit(self.second, first_difference as usize)
    }
}

struct ShortGap {
    site: [i32; 3 * FULL_LENGTH],
    occupied: u128,
    doubled: u128,
    window_mass: [i32; 3 * FULL_LENGTH],
    square_mass: i32,
    near: [i32; WIDTH],
    long: LongOverlaps,
    binary: [i32; WIDTH],
    caps: [i32; 4 * MARGIN],
    len: usize,
    stop: usize,
    far: i32,
    base: i32,
    coverage: i32,
    hull_pair_weights: [i32; MARGIN],
    extra_centers: i32,
    anchor_mass: i32,
    anchor_far: i32,
    second_mass: i32,
    budget: i32,
    least_far: Option<LeastFarWindow>,
    smaller_far_windows: u64,
    count: usize,
}

impl ShortGap {
    fn new(block: Word, second: Word, length: usize, far: i32, base: i32, coverage: i32, budget: i32, anchor_caps: (i32, i32), short_used: &[u32; WIDTH]) -> Option<Self> {
        // The fixed anchors have no cross edges at the short lags.
        assert!((MARGIN..4 * MARGIN).contains(&length));
        let stop = WIDTH + length;
        let len = stop + WIDTH;
        let mut gap = Self {
            site: [0; 3 * FULL_LENGTH],
            occupied: u128::from(block.positive) | (u128::from(second.positive) << stop),
            doubled: u128::from(block.double) | (u128::from(second.double) << stop),
            window_mass: [0; 3 * FULL_LENGTH],
            square_mass: 0,
            near: [0; WIDTH],
            long: LongOverlaps::default(),
            binary: short_used.map(|used| used as i32),
            caps: [0; 4 * MARGIN],
            len,
            stop,
            far,
            base,
            coverage,
            hull_pair_weights: std::array::from_fn(|i| (far - 1).min((2 * (MARGIN - i)) as i32)),
            extra_centers: 0,
            anchor_mass: anchor_caps.0,
            anchor_far: anchor_caps.1,
            second_mass: second.mass() as i32,
            budget,
            least_far: None,
            smaller_far_windows: 0,
            count: 0,
        };
        for i in 0..WIDTH {
            gap.site[i] = digit(block, i);
        }
        for i in 0..WIDTH {
            gap.site[stop + i] = digit(second, i);
        }
        gap.square_mass = gap.site[..len].iter().map(|value| value * value).sum();
        for (start, window) in gap.site[..len].windows(WIDTH).enumerate() {
            gap.window_mass[start] = window.iter().sum();
        }
        for d in 1..WIDTH {
            gap.near[d] = gap.site[..len].windows(d + 1).map(|w| w[0] * w[d]).sum();
        }
        for d in WIDTH..len {
            let count = gap.site[..len].windows(d + 1).map(|w| w[0] * w[d]).sum();
            if count > 4 {
                return None;
            }
            gap.long.set_initial(d, count);
        }
        for i in WIDTH..stop {
            for v in (1..=2).rev() {
                if gap.allowed(i, v).is_some() {
                    gap.caps[i - WIDTH] = v;
                    break;
                }
            }
        }
        Some(gap)
    }

    fn require_least_far(&mut self, second: Word, reversed: bool) -> bool {
        let least = LeastFarWindow { second, reversed };
        self.least_far = Some(least);
        self.smaller_far_windows = 0;
        if !reversed {
            // A window overlapping the second block has a fixed suffix.
            // In the forward order those are its most significant digits.
            for start in (WIDTH + MARGIN).max(self.stop + 1 - WIDTH)..self.stop {
                let known_suffix = u64::MAX << (self.stop - start);
                if least.precedes_second(self.occupied, self.doubled, start, known_suffix) {
                    self.smaller_far_windows |= 1_u64 << start;
                }
            }
        }
        !(WIDTH + MARGIN..self.stop).any(|start| {
            self.window_mass[start] == 7
                && least.precedes_second(self.occupied, self.doubled, start, u64::MAX)
        })
    }

    fn pair(&self, at: usize, lag: usize) -> (i32, i32) {
        (
            if lag <= at { self.site[at - lag] } else { 0 },
            if at + lag < self.len {
                self.site[at + lag]
            } else {
                0
            },
        )
    }

    fn window_cap(&self, start: usize) -> i32 {
        if start < WIDTH + MARGIN {
            return self.anchor_mass;
        }
        if start + WIDTH + MARGIN <= self.stop {
            return self.far;
        }
        if self.smaller_far_windows & (1_u64 << start) != 0 {
            return 6;
        }
        self.second_mass
    }

    fn affected_short_lags(&self, at: usize) -> impl Iterator<Item = usize> {
        let left_shift = u128::BITS as usize - 1 - at;
        let mut mask = SHORT_LAG_MASK
            & ((self.occupied >> at) | (self.occupied.reverse_bits() >> left_shift));
        std::iter::from_fn(move || {
            if mask == 0 {
                return None;
            }
            let lag = mask.trailing_zeros() as usize;
            mask &= mask - 1;
            Some(lag)
        })
    }

    fn allowed(&self, at: usize, v: i32) -> Option<LongOverlaps> {
        let first = (at + 1).saturating_sub(WIDTH);
        let last = at.min(self.len - WIDTH);
        let new_site = 1_u128 << at;
        if (first..=last).any(|start| {
            let mass = self.window_mass[start] + v;
            mass > self.window_cap(start)
                || (mass == 7
                    && start >= WIDTH + MARGIN
                    && self.least_far.is_some_and(|least| {
                        // At mass seven this far window cannot accept another
                        // copy in any completion. Its current code is final.
                        let occupied = self.occupied | new_site;
                        let doubled = self.doubled | if v == 2 { new_site } else { 0 };
                        least.precedes_second(occupied, doubled, start, u64::MAX)
                    }))
        }) {
            return None;
        }
        if !self.affected_short_lags(at).all(|d| {
            let (a, b) = self.pair(at, d);
            self.binary[d] + (a + v - 2).max(0) + (b + v - 2).max(0) <= binary_overlap(d) as i32
        }) {
            return None;
        }
        let single = self.occupied ^ self.doubled;
        let left_shift = u128::BITS as usize - 1 - at;
        let left_single = (single.reverse_bits() >> left_shift) & LONG_LAG_MASK;
        let right_single = (single >> at) & LONG_LAG_MASK;
        let left_double = (self.doubled.reverse_bits() >> left_shift) & LONG_LAG_MASK;
        let right_double = (self.doubled >> at) & LONG_LAG_MASK;
        // At a given lag a site on either side has at most two copies.
        // A carry from two single sites cannot coincide with a double site.
        let partners = LongOverlaps {
            ones: left_single ^ right_single,
            twos: left_double ^ right_double ^ (left_single & right_single),
            fours: left_double & right_double,
        };
        self.long.add(partners, v)
    }

    fn update_site(&mut self, at: usize, v: i32, direction: i32) {
        for d in self.affected_short_lags(at) {
            let (a, b) = self.pair(at, d);
            self.near[d] += direction * v * (a + b);
            self.binary[d] += direction * ((a + v - 2).max(0) + (b + v - 2).max(0));
        }
        let first = at + 1 - WIDTH;
        let last = at.min(self.len - WIDTH);
        for load in &mut self.window_mass[first..=last] {
            *load += direction * v;
        }
        self.square_mass += direction * v * v;
        self.site[at] += direction * v;
        self.occupied ^= 1_u128 << at;
        self.doubled ^= u128::from(v == 2) << at;
    }

    fn remaining_gap_mass(&self, start: usize, mass: i32) -> usize {
        let window_cap = self.anchor_mass.max(self.far).max(self.second_mass);
        let suffix = ((1_u128 << (self.stop - start)) - 1) & LONG_LAG_MASK;
        let pair_budget = 4 * suffix.count_ones() as i32 - self.long.total(suffix);
        // Among the new copies, any pair separated in order by at least
        // window_cap copies uses a long overlap. Those pairs can only
        // spend the budgets still available in this unassigned suffix.
        let mut excess = 0;
        while (excess + 1) * (excess + 2) / 2 <= pair_budget {
            excess += 1;
        }
        (self.budget - mass).min(window_cap + excess) as usize
    }

    fn relaxed(&self, start: usize, mass: i32) -> [i32; 4] {
        let fixed = self.square_mass + 2 * self.near.iter().sum::<i32>();
        let error = self.center_error();
        let remaining = self.remaining_gap_mass(start, mass);
        // There are fewer than 48 sites in the gap and at most two
        // copies per site. Keep the four reward lists on the stack.
        let mut choices = [[0; 8 * MARGIN]; 4];
        let mut counts = [0; 4];
        for position in start..self.stop {
            let max_count = self.caps[position - WIDTH];
            if max_count == 0 {
                continue;
            }
            let mix = self.window_mass[position - MARGIN]
                + self.window_mass[position] - self.site[position];
            let first = (position - MARGIN).max(start);
            let end = (position + MARGIN + 1).min(self.stop);
            let local_max: i32 = self.caps[first - WIDTH..end - WIDTH].iter().sum();
            let neighborhood_cap =
                self.window_cap(position - MARGIN) + self.window_cap(position) - 1;
            let inside = local_max.min(neighborhood_cap - mix).min(remaining as i32);
            let penalty: i32 = (WIDTH..=2 * MARGIN)
                .map(|d| {
                    let (a, b) = self.pair(position, d);
                    (a + b) * self.hull_pair_weights[d - WIDTH]
                })
                .sum();
            for (index, rewards) in choices.iter_mut().enumerate() {
                let slope = index as i32 + 1;
                let intercept = slope * (slope - 1) / 2;
                let reward = slope * (inside + 2 * mix - self.base) - intercept - penalty;
                if reward > 0 {
                    let count = &mut counts[index];
                    let next = *count + max_count as usize;
                    rewards[*count..next].fill(reward);
                    *count = next;
                }
            }
        }
        std::array::from_fn(|i| {
            let slope = (i + 1) as i32;
            let intercept = slope * (slope - 1) / 2;
            let rewards = &mut choices[i][..counts[i]];
            let take = remaining.min(rewards.len());
            if 0 < take && take < rewards.len() {
                rewards.select_nth_unstable_by(take, |a, b| b.cmp(a));
            }
            slope * (fixed + (self.budget - mass) * self.base + self.coverage)
                + intercept * (self.budget - mass)
                + error
                + rewards[..take].iter().sum::<i32>()
        })
    }

    fn center_error(&self) -> i32 {
        self.extra_centers + (WIDTH..=2 * MARGIN)
            .map(|d| (4 - self.long.at(d)) * self.hull_pair_weights[d - WIDTH])
            .sum::<i32>()
    }

    fn completed_bound(&self, mass: i32, end_scores: &[i32; 4]) -> i32 {
        let hull_k = self.square_mass + 2 * self.near.iter().sum::<i32>();
        let pair_error = self.center_error();
        let remaining = self.budget - mass;
        let core = hull_k + remaining * self.base + self.coverage;
        // Each slope bounds this same completed gap with its exterior
        // ends, so the minimizing slope can depend on the gap occupancy.
        core + [
            pair_error + end_scores[0],
            (remaining + pair_error + end_scores[1]).div_euclid(2),
            (3 * remaining + pair_error + end_scores[2]).div_euclid(3),
            (6 * remaining + pair_error + end_scores[3]).div_euclid(4),
        ].into_iter().min().unwrap()
    }

    fn visit(&mut self, at: usize, mass: i32, end_scores: &[i32; 4], maximum: &mut i32) {
        if at < self.stop && (at - WIDTH) % 5 == 0 && at > WIDTH {
            let bound = self
                .relaxed(at, mass)
                .iter()
                .zip(end_scores)
                .enumerate()
                .map(|(i, (gap, end))| (gap + end).div_euclid((i + 1) as i32))
                .min()
                .unwrap();
            if bound < REQUIRED as i32 {
                *maximum = (*maximum).max(bound);
                return;
            }
        }
        if at == self.stop {
            self.count += 1;
            *maximum = (*maximum).max(self.completed_bound(mass, end_scores));
            return;
        }
        self.visit(at + 1, mass, end_scores, maximum);
        for v in 1..=self.caps[at - WIDTH].min(self.budget - mass) {
            let Some(long) = self.allowed(at, v) else {
                break;
            };
            let previous_long = std::mem::replace(&mut self.long, long);
            self.update_site(at, v, 1);
            self.visit(at + 1, mass + v, end_scores, maximum);
            self.update_site(at, v, -1);
            self.long = previous_long;
        }
    }
}

fn short_gap_limits(tight_gap_after_second: bool) -> [usize; 2] {
    if !tight_gap_after_second {
        return [4 * MARGIN; 2];
    }
    // The least far-seven window cannot advance one site past an empty
    // first site while remaining separated from the mass-eight anchor.
    // This leaves exactly twelve intervening sites after that window.
    [MARGIN, MARGIN + 1]
}

fn short_two_block_bound(
    block: Word,
    second: Word,
    anchor_caps: (i32, i32),
    third_cap: u32,
    base: i32,
    coverage: i32,
    short_used: &[u32; WIDTH],
    require_least_far: bool,
    use_short_leg_bounds: bool,
) -> (i32, usize) {
    let budget = (WEIGHT - block.mass() - second.mass()) as i32;
    let cap = third_cap as i32;
    let h = second.mass() as i32;
    let mut result = (0, 0);
    let tight_gap_after_second = require_least_far && second.positive & 1 == 0;
    let ordinary_weights = std::array::from_fn(|i| (cap - 1).min((2 * (MARGIN - i)) as i32));
    let (exterior_weights, hull_pair_weights, extra_centers) = if use_short_leg_bounds {
        let short_remaining = std::array::from_fn(|lag| {
            if lag < 7 { 0 } else { (binary_overlap(lag) - short_used[lag]) as i32 }
        });
        let (full_error, exterior) = short_leg_budget::center_budget(cap, short_remaining, [4; MARGIN]);
        let hull = std::array::from_fn(|i| {
            if ordinary_weights[i] > 0 && exterior[i] == 0 { (MARGIN - i) as i32 } else { exterior[i] }
        });
        // The separate bound charges one copy per eligible center and a
        // shared allowance for doubled centers. Hull pairs consume the
        // first charge, while the exterior-end corrections omit these lags.
        (exterior, hull, full_error - 4 * hull.iter().sum::<i32>())
    } else {
        (ordinary_weights, ordinary_weights, 0)
    };
    for ((block, second, reversed), limit) in [
        (block, second, false),
        (block.reverse(WIDTH), second.reverse(WIDTH), true),
    ].into_iter().zip(short_gap_limits(tight_gap_after_second)) {
        if limit == MARGIN {
            continue;
        }
        let mut left = TwoBlockEnd::new(
            block.reverse(WIDTH),
            WIDTH,
            second.reverse(WIDTH),
            WIDTH,
            anchor_caps.1,
            anchor_caps.1,
            base,
            cap,
            budget,
            short_used,
        );
        let mut right = TwoBlockEnd::new(second, WIDTH, block, WIDTH, h, h, base, cap, budget, short_used);
        for (index, &weight) in exterior_weights.iter().enumerate() {
            if ordinary_weights[index] > 0 && weight == 0 {
                left.omit_center_correction(WIDTH + index);
                right.omit_center_correction(WIDTH + index);
            }
        }
        let relaxed_left = left.relaxed_scores();
        let relaxed_right = right.relaxed_scores();
        let mut relaxed_orientation = 0;
        for length in MARGIN..limit {
            let Some(mut gap) = ShortGap::new(block, second, length, cap, base, coverage, budget, anchor_caps, short_used) else {
                continue;
            };
            gap.hull_pair_weights = hull_pair_weights;
            gap.extra_centers = extra_centers;
            if require_least_far && !gap.require_least_far(second, reversed) {
                continue;
            }
            let relaxed_gap = gap.relaxed(WIDTH, 0);
            let cut = (0..4)
                .map(|i| (relaxed_gap[i] + relaxed_left[i] + relaxed_right[i]).div_euclid(i as i32 + 1))
                .min()
                .unwrap();
            relaxed_orientation = relaxed_orientation.max(cut);
            if relaxed_orientation >= REQUIRED as i32 {
                break;
            }
        }
        if relaxed_orientation < REQUIRED as i32 {
            result.0 = result.0.max(relaxed_orientation);
            continue;
        }
        for (end, relaxed) in [(&mut left, relaxed_left), (&mut right, relaxed_right)] {
            if relaxed == [0; 4] {
                // This branch uses only the four unrestricted maxima.
                // The empty end attains every zero upper bound.
                end.best = [0; 4];
                end.count = 1;
            } else {
                end.visit();
            }
        }
        result.1 += left.count + right.count;
        let mut end_scores = std::array::from_fn(|i| left.best[i] + right.best[i]);
        let max_gap_long_pairs = 4 * (4 * MARGIN - 1 - WIDTH);
        let max_excess = (0..=WEIGHT as usize)
            .take_while(|extra| extra * (extra + 1) / 2 <= max_gap_long_pairs)
            .last()
            .unwrap() as i32;
        if budget - (anchor_caps.1 + max_excess) > anchor_caps.1 + h {
            // The long gap exceeds the diameter of any radius-MARGIN run.
            // A run outside its end strips contributes an interior endpoint.
            end_scores[2] -= 3;
        }
        for length in MARGIN..limit {
            let Some(mut gap) = ShortGap::new(block, second, length, cap, base, coverage, budget, anchor_caps, short_used) else {
                continue;
            };
            gap.hull_pair_weights = hull_pair_weights;
            gap.extra_centers = extra_centers;
            if require_least_far && !gap.require_least_far(second, reversed) {
                continue;
            }
            let relaxed = gap.relaxed(WIDTH, 0);
            let relaxed_cut = (1..=4)
                .map(|slope| {
                    let i = slope as usize - 1;
                    (relaxed[i] + end_scores[i]).div_euclid(slope)
                })
                .min()
                .unwrap();
            if relaxed_cut < REQUIRED as i32 {
                result.0 = result.0.max(relaxed_cut);
                continue;
            }
            gap.visit(WIDTH, 0, &end_scores, &mut result.0);
            result.1 += gap.count;
        }
    }
    result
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

fn compatible_lifts(block: Lift, word: Lift) -> bool {
    (1..WIDTH).all(|lag: usize| block.internal[lag] + word.internal[lag] <= binary_overlap(lag))
        && (0..FULL_LENGTH).all(|d| directed_cross(word, block, d))
        && (1..WIDTH).all(|d| directed_cross(block, word, d))
}

fn minimum_internal_overlaps(pairs: &[(Lift, Lift)]) -> [u32; WIDTH] {
    assert!(!pairs.is_empty());
    let mut minimum = [u32::MAX; WIDTH];
    for &(first, second) in pairs {
        for (lag, used) in minimum.iter_mut().enumerate() {
            *used = (*used).min(first.internal[lag] + second.internal[lag]);
        }
    }
    minimum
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

fn compatibility(block: Word, word: Word) -> bool {
    (0..FULL_LENGTH).all(|d| block.shr(d).product(word) <= 4)
        && (1..WIDTH).all(|d| word.shr(d).product(block) <= 4)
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

fn compatible_with_both(
    anchor_lift_pairs: &[(Lift, Lift)],
    third_lifts: &[Lift],
) -> bool {
    anchor_lift_pairs.iter().any(|&(block, second)| {
        third_lifts.iter().copied().any(|third| {
            (1..WIDTH).all(|lag| {
                block.internal[lag] + second.internal[lag] + third.internal[lag]
                    <= binary_overlap(lag)
            }) && compatible_cross(block, third)
                && compatible_cross(second, third)
        })
    })
}


fn parse_word(field: &str) -> Word {
    let (positive, double) = field.split_once(',').unwrap();
    Word { positive: positive.parse().unwrap(), double: double.parse().unwrap() }
}

fn field(field: &str, key: &str) -> u32 {
    field.strip_prefix(key).unwrap().parse().unwrap()
}

fn fits_anchors(word: Word, length: usize, a: Word, b: Word) -> bool {
    [a, b].iter().all(|&anchor| {
        (0..length).all(|d| word.shr(d).product(anchor) <= 4) &&
        (1..WIDTH).all(|d| anchor.shr(d).product(word) <= 4)
    })
}

fn fill_span(
    word: Word, first_free: usize, last_free: usize,
    length: usize, anchors: (Word, Word), ceiling: u32, best: &mut u32,
) {
    let mass = word.mass();
    *best = (*best).max(mass);
    if first_free == last_free || *best == ceiling ||
        mass + 2 * (last_free - first_free) as u32 <= *best {
        return;
    }
    for digit in (0..=2).rev() {
        let next = word.join(Word::from_ternary(digit, 1).shifted(first_free));
        if next.mass() <= ceiling && valid(next, length, 7) &&
            fits_anchors(next, length, anchors.0, anchors.1) {
            fill_span(next, first_free + 1, last_free, length, anchors, ceiling, best);
        }
    }
}

fn exact_two_anchor_cover(a: Word, b: Word, candidates: &[Word]) -> u32 {
    let mut coverage = 7;
    for distance in 1..=2 * MARGIN {
        let length = WIDTH + distance;
        let overlap = WIDTH.saturating_sub(distance);
        let extra = (0..=2 * length as u32)
            .take_while(|e| e * (e + 1) / 2 <= 4 * distance as u32)
            .last()
            .unwrap();
        for &first in candidates {
            for &last in candidates {
                let left = first.shr(distance).prefix(overlap);
                let right = last.prefix(overlap);
                if left.positive != right.positive || left.double != right.double {
                    continue;
                }
                let tail = last.shifted(distance);
                let joint = Word {
                    positive: first.positive | tail.positive,
                    double: first.double | tail.double,
                };
                if !valid(joint, length, 7) {
                    continue;
                }
                if !fits_anchors(joint, length, a, b) {
                    continue;
                }
                if overlap > 0 {
                    coverage = coverage.max(joint.mass());
                } else {
                    let bound = (7 + extra).min(joint.mass() + 2 * (distance - WIDTH) as u32);
                    if bound > coverage {
                        fill_span(joint, WIDTH, distance, length, (a, b), bound, &mut coverage);
                    }
                }
            }
        }
    }
    coverage
}


#[derive(Clone, Copy)]
struct Span {
    length: usize,
    positive: u128,
    doubled: u128,
    mass: usize,
}

fn two_span_mass_cap(per_span: u32) -> i32 {
    const FAR_MASS: u32 = 7;
    // Pairs at distance at least thirteen cannot belong to both greedy
    // spans. Their combined budget is four at each of distances 13..=36.
    let pair_budget = 4 * (2 * MARGIN) as u32;
    let pairs_for = |excess: u32| excess * (excess + 1) / 2;
    let mut excess = 2 * (per_span - FAR_MASS);
    // At fixed total excess, the two triangular counts are minimized by
    // dividing the excess as evenly as possible between the spans.
    while pairs_for(excess / 2) + pairs_for(excess.div_ceil(2)) > pair_budget {
        excess -= 1;
    }
    (2 * FAR_MASS + excess) as i32
}

fn product(first: Span, second: Span, lag: usize) -> u32 {
    (first.positive & (second.positive >> lag)).count_ones()
        + (first.doubled & (second.positive >> lag)).count_ones()
        + (first.positive & (second.doubled >> lag)).count_ones()
        + (first.doubled & (second.doubled >> lag)).count_ones()
}

fn binary_lower(first: Span, second: Span, lag: usize) -> u32 {
    (first.doubled & (second.positive >> lag)).count_ones()
        + (first.positive & (second.doubled >> lag)).count_ones()
}

fn packed_long_overlaps(span: Span) -> u128 {
    (WIDTH..span.length).fold(0, |packed, lag| {
        let overlap = product(span, span, lag);
        debug_assert!(overlap <= 4);
        packed | (u128::from(overlap) << (4 * (lag - WIDTH)))
    })
}

fn shared_long_budget(first: u128, second: u128) -> bool {
    const LANES: u128 = 0x1111_1111_1111_1111_1111_1111;
    const GUARD: u128 = 8 * LANES;
    // Each lane sums two counts in 0..=4. Subtracting from twelve
    // cannot borrow across lanes, and the guard stays set up to four.
    let remaining = 12 * LANES - (first + second);
    remaining & GUARD == GUARD
}

fn separated_spans(first: Span, second: Span, anchor_short: &[u32; WIDTH]) -> bool {
    (0..first.length).all(|lag| product(second, first, lag) <= 4)
        && (1..second.length).all(|lag| product(first, second, lag) <= 4)
        && (1..13).all(|lag|
            binary_lower(first, first, lag) + binary_lower(second, second, lag)
                + anchor_short[lag] <= 30 - 4 * (lag as u32).min(7))
}

fn nearby_spans(
    first: Span,
    second: Span,
    lag: usize,
    anchors: [Span; 2],
    anchor_short: &[u32; WIDTH],
    best: usize,
) -> Option<Span> {
    let overlap = first.length.saturating_sub(lag).min(second.length);
    let shared = (1u128 << overlap) - 1;
    if (first.positive >> lag) & shared != second.positive & shared ||
        (first.doubled >> lag) & shared != second.doubled & shared {
        return None;
    }
    let length = first.length.max(second.length + lag);
    let positive = first.positive | (second.positive << lag);
    let doubled = first.doubled | (second.doubled << lag);
    let joint = Span { length, positive, doubled, mass: (positive.count_ones() + doubled.count_ones()) as usize };
    if joint.mass <= best {
        return None;
    }
    // Both spans are far from the anchors. Their combined contribution
    // at any cross offset must still fit the same overlap budget.
    for anchor in anchors {
        if (0..length).any(|d| product(anchor, joint, d) > 4)
            || (1..WIDTH).any(|d| product(joint, anchor, d) > 4)
        {
            return None;
        }
    }
    let width_cap = (1 << 13) - 1;
    // Each span has already checked its own windows. Only windows
    // starting before the second span and ending outside the first need a test.
    let valid = (first.length + 1 - WIDTH..lag.min(length + 1 - WIDTH)).all(|start|
        ((positive >> start) & width_cap).count_ones() +
        ((doubled >> start) & width_cap).count_ones() <= 7)
        && (1..13).all(|d| binary_lower(joint, joint, d) + anchor_short[d] <= 30 - 4*(d as u32).min(7))
        && (13..length).all(|d| product(joint, joint, d) <= 4);
    valid.then_some(joint)
}

fn collect_span(
    word: Word, next: usize, stop: usize, length: usize, a: Word, b: Word,
    out: &mut std::collections::BTreeSet<(usize, u64, u64)>,
) {
    if next==stop {
        out.insert((length, word.positive, word.double));
        return;
    }
    for digit in 0..=2 {
        let next_word = word.join(Word::from_ternary(digit,1).shifted(next));
        if valid(next_word, length, 7) && fits_anchors(next_word, length, a, b) {
            collect_span(next_word,next+1,stop,length,a,b,out);
        }
    }
}

fn span_cover(
    a: Word,
    b: Word,
    words: &[Word],
    loose_cover: i32,
    anchor_short: &[u32; WIDTH],
    allow_two: bool,
    require_shared_lift: bool,
) -> i32 {
    let anchors = [a, b].map(|word| Span {
        length: WIDTH,
        positive: word.positive.into(),
        doubled: word.double.into(),
        mass: word.mass() as usize,
    });
    let mut shapes = std::collections::BTreeSet::new();
    for &first in words {
        for &last in words {
            for distance in 0..=2 * MARGIN {
                let length = WIDTH + distance;
                let overlap = WIDTH.saturating_sub(distance);
                let left = first.shr(distance).prefix(overlap);
                let right = last.prefix(overlap);
                if left.positive != right.positive || left.double != right.double {
                    continue;
                }
                let shifted = last.shifted(distance);
                let joint = Word {
                    positive: first.positive | shifted.positive,
                    double: first.double | shifted.double,
                };
                if !valid(joint, length, 7) || !fits_anchors(joint, length, a, b) {
                    continue;
                }
                if overlap > 0 {
                    shapes.insert((length, joint.positive, joint.double));
                } else {
                    collect_span(joint, WIDTH, distance, length, a, b, &mut shapes);
                }
            }
        }
    }
    let compatible = |first, second| {
        !require_shared_lift || match second {
            Some(other) => span_binary_budgets::compatible_binary_spans(&[anchors[0], anchors[1], first, other]),
            None => span_binary_budgets::compatible_binary_spans(&[anchors[0], anchors[1], first]),
        }
    };
    let mut spans: Vec<_> = shapes.into_iter().filter_map(|(length, positive, doubled)| {
        let span = Span {
            length,
            positive: positive as u128,
            doubled: doubled as u128,
            mass: (positive.count_ones() + doubled.count_ones()) as usize,
        };
        compatible(span, None).then(|| (span, packed_long_overlaps(span)))
    }).collect();
    spans.sort_unstable_by_key(|(span, _)| std::cmp::Reverse(span.mass));
    let mut cover = spans.first().map_or(0, |(span, _)| span.mass);
    if !allow_two {
        return loose_cover.min(cover as i32);
    }
    for &(first, first_long) in &spans {
        for &(second, second_long) in &spans {
            let sum = first.mass + second.mass;
            if sum <= cover {
                break;
            }
            // Even at the smallest allowed start separation, the spans
            // share at most twelve sites. No long pair belongs to both.
            if !shared_long_budget(first_long, second_long) {
                continue;
            }
            if separated_spans(first, second, anchor_short) && compatible(first, Some(second)) {
                cover = sum;
                if cover as i32 >= loose_cover {
                    return loose_cover;
                }
                continue;
            }
            for distance in 2 * MARGIN + 1..first.length + MARGIN {
                if let Some(joint) = nearby_spans(first, second, distance, anchors, anchor_short, cover) {
                    if !compatible(joint, None) {
                        continue;
                    }
                    cover = joint.mass;
                    if cover as i32 >= loose_cover {
                        return loose_cover;
                    }
                }
            }
        }
    }
    loose_cover.min(cover as i32)
}

fn main() {
    let mut args = std::env::args().skip(1);
    let first = parse_word(&args.next().expect("anchor masks positive,double"));
    let requested = match args.next().as_deref() {
        None => Vec::new(),
        Some("--refine") => args.map(|value| parse_word(&value)).collect::<Vec<_>>(),
        Some(_) => panic!("expected --refine followed by second-window masks"),
    };
    let global = first.mass();
    assert!((8..=12).contains(&global) && valid(first, WIDTH, global));
    let global = global as i32;
    let words: Vec<_> = (0..3_u32.pow(WIDTH as u32))
        .map(|i| Word::from_ternary(i, WIDTH))
        .filter(|&word| (1..=7).contains(&word.mass()) && valid(word, WIDTH, 7))
        .filter(|&word| far_compatible(first, word))
        .map(|word| (word, local_lifts(word, WIDTH)))
        .collect();
    let lifts = local_lifts(first, WIDTH);
    let mut pairs = 0;
    let mut survivors = 0;
    let mut largest = 0;
    for (second, second_lifts) in words.iter().filter(|(word, _)| word.mass() == 7) {
        if !requested.is_empty() && !requested.iter().any(|word| {
            (word.positive, word.double) == (second.positive, second.double)
        }) {
            continue;
        }
        let ab: Vec<_> = lifts.iter().copied().flat_map(|a| {
            second_lifts.iter().copied()
                .filter(move |&b| compatible_lifts(a, b))
                .map(move |b| (a, b))
        }).collect();
        if ab.is_empty() { continue; }
        // Every actual lift appears in ab up to swapping the two layers
        // in either word. Such swaps preserve internal overlap totals.
        let short_used = minimum_internal_overlaps(&ab);
        let candidates: Vec<_> = words.iter().filter(|(word, c_lifts)| {
            word.mass() == 7 && far_compatible(*second, *word) &&
            compatible_with_both(&ab, c_lifts)
        }).collect();
        let mut two_spans = false;
        let (cap, base, mut cover) = if candidates.is_empty() {
            let cap = words.iter().filter(|(word, c_lifts)| {
                word.mass() <= 6 && far_compatible(*second, *word) &&
                compatible_with_both(&ab, c_lifts)
            }).map(|(word,_)| word.mass()).max().unwrap_or(1);
            (cap, cap as i32, 0)
        } else {
            let separated = candidates.iter().enumerate().any(|(i, (c, c_lifts))| {
                candidates[i + 1..].iter().any(|(d, d_lifts)| {
                    far_compatible(*c, *d) && ab.iter().any(|&(x, y)| {
                        c_lifts.iter().copied().any(|z| {
                            compatible_cross(x, z) && compatible_cross(y, z) &&
                            d_lifts.iter().copied().any(|w| {
                                (1..WIDTH).all(|lag| {
                                    x.internal[lag] + y.internal[lag] + z.internal[lag] + w.internal[lag]
                                        <= binary_overlap(lag)
                                }) && compatible_cross(x, w) && compatible_cross(y, w) && compatible_cross(z, w)
                            })
                        })
                    })
                })
            });
            if separated {
                let triple = candidates.iter().enumerate().any(|(i, (c, c_lifts))| {
                    candidates[i + 1..].iter().enumerate().any(|(k, (d, d_lifts))| {
                        if !far_compatible(*c, *d) { return false; }
                        candidates[i + k + 2..].iter().any(|(e, e_lifts)| {
                            far_compatible(*c, *e) && far_compatible(*d, *e) &&
                            ab.iter().any(|&(x, y)| {
                                c_lifts.iter().copied().any(|z| {
                                    compatible_cross(x, z) && compatible_cross(y, z) &&
                                    d_lifts.iter().copied().any(|w| {
                                        compatible_cross(x, w) && compatible_cross(y, w) && compatible_cross(z, w) &&
                                        e_lifts.iter().copied().any(|v| {
                                            (1..WIDTH).all(|lag| {
                                                x.internal[lag] + y.internal[lag] + z.internal[lag] +
                                                    w.internal[lag] + v.internal[lag] <= binary_overlap(lag)
                                            }) && compatible_cross(x, v) && compatible_cross(y, v) &&
                                                compatible_cross(z, v) && compatible_cross(w, v)
                                        })
                                    })
                                })
                            })
                        })
                    })
                });
                if triple {
                    (7, 7, 0)
                } else {
                    let digits: Vec<_> = candidates.iter().map(|(word, _)| *word).collect();
                    two_spans = true;
                    (7, 6, two_span_mass_cap(exact_two_anchor_cover(first, *second, &digits)))
                }
            } else {
                let digits: Vec<_> = candidates.iter().map(|(word, _)| *word).collect();
                (7, 6, exact_two_anchor_cover(first, *second, &digits) as i32)
            }
        };
        // A hypothetical mass-eight completion can present its least
        // separated mass-seven word in the enumeration order above.
        let tight_gap_after_second = global == 8 && second.positive & 1 == 0;
        let mut middle = if !tight_gap_after_second {
            middle_two_block_bound(first, *second, global, cap, base, cover, &short_used, false).0
        } else {
            0
        };
        let mut short = short_two_block_bound(
            first, *second, (global, global), cap, base, cover, &short_used, global == 8, false,
        ).0;
        if middle >= REQUIRED as i32 {
            middle = middle.min(middle_two_block_bound(first, *second, global, cap, base, cover, &short_used, true).0);
        }
        if two_spans && middle.max(short) >= REQUIRED as i32 {
            let digits: Vec<_> = candidates.iter().map(|(word, _)| *word).collect();
            let revised = span_cover(first, *second, &digits, cover, &short_used, true, false);
            if revised < cover {
                cover = revised;
                if !tight_gap_after_second {
                    middle = middle.min(middle_two_block_bound(first, *second, global, cap, base, cover, &short_used, false).0);
                }
                if middle >= REQUIRED as i32 {
                    middle = middle.min(middle_two_block_bound(first, *second, global, cap, base, cover, &short_used, true).0);
                }
                short = short.min(short_two_block_bound(
                    first, *second, (global, global), cap, base, cover, &short_used, global == 8, false,
                ).0);
            }
        }
        if short >= REQUIRED as i32 {
            short = short.min(short_two_block_bound(
                first, *second, (global, global), cap, base, cover, &short_used, global == 8, true,
            ).0);
        }
        if middle.max(short) >= REQUIRED as i32 && base < cap as i32 {
            let least = LeastFarWindow { second: *second, reversed: false };
            let digits: Vec<_> = candidates.iter().map(|(word, _)| *word).filter(|word| {
                global != 8 || !least.precedes_second(word.positive.into(), word.double.into(), 0, u64::MAX)
            }).collect();
            let revised = span_cover(first, *second, &digits, cover, &short_used, two_spans, true);
            if revised < cover {
                cover = revised;
                if middle >= REQUIRED as i32 {
                    middle = middle.min(middle_two_block_bound(first, *second, global, cap, base, cover, &short_used, false).0);
                    if middle >= REQUIRED as i32 {
                        middle = middle.min(middle_two_block_bound(first, *second, global, cap, base, cover, &short_used, true).0);
                    }
                }
                if short >= REQUIRED as i32 {
                    short = short.min(short_two_block_bound(
                        first, *second, (global, global), cap, base, cover, &short_used, global == 8, false,
                    ).0);
                    if short >= REQUIRED as i32 {
                        short = short.min(short_two_block_bound(
                            first, *second, (global, global), cap, base, cover, &short_used, global == 8, true,
                        ).0);
                    }
                }
            }
        }
        let upper = middle.max(short);
        largest = largest.max(upper);
        pairs += 1;
        if upper >= REQUIRED as i32 || !requested.is_empty() {
            survivors += usize::from(upper >= REQUIRED as i32);
            println!("second={second:?} candidates={} cap={cap} base={base} cover={cover} middle={middle} short={short}", candidates.len());
        }
    }
    assert!(requested.is_empty() || requested.len() == pairs, "at least one requested second window was not checked");
    println!("first={first:?} attained_far=7 pairs={pairs} maximum={largest} survivors={survivors}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_block_end_packed_cross_keeps_exact_maxima_and_visit_counts() {
        let first = parse_word("4223,0");
        let second = parse_word("5461,0");
        let short_used = std::array::from_fn(|lag| {
            first.overlap_lower(first.shr(lag)) + second.overlap_lower(second.shr(lag))
        });
        let budget = (WEIGHT - first.mass() - second.mass()) as i32;
        for (anchor, other, best, expected_visits) in [
            (first, second, [3, 11, 18, 28], 600_829),
            (second, first, [1, 8, 18, 30], 264_412),
            (first.reverse(WIDTH), second.reverse(WIDTH), [3, 11, 18, 28], 138_580),
            (second.reverse(WIDTH), first.reverse(WIDTH), [0, 0, 0, 2], 338_330),
        ] {
            let cap = anchor.mass() as i32;
            let mut end = TwoBlockEnd::new(anchor, WIDTH, other, WIDTH, cap, cap, 6, 7, budget, &short_used);
            end.visit();
            assert_eq!(end.best, best);
            assert_eq!(end.best3_nonempty, best[2]);
            assert_eq!(end.best3_midpoint, best[2]);
            assert_eq!(end.count, expected_visits);
        }
    }

    #[test]
    fn conditioned_end_ceiling_dominates_exact_scores() {
        let first = parse_word("45,45");
        let second = parse_word("5461,0");
        let short_used = std::array::from_fn(|lag| {
            first.overlap_lower(first.shr(lag)) + second.overlap_lower(second.shr(lag))
        });
        for (anchor, other) in [(first, second), (second, first)] {
            let cap = anchor.mass() as i32;
            let budget = (WEIGHT - first.mass() - second.mass()) as i32;
            for (base, far) in [(6, 7), (7, 7), (5, 6), (6, 6)] {
                let mut end = TwoBlockEnd::new(anchor, WIDTH, other, WIDTH, cap, cap, base, far, budget, &short_used);
                let conditioned = end.conditioned_scores();
                end.visit();
                assert!(end.best.into_iter().zip(conditioned).all(|(exact, upper)| exact <= upper));
            }
        }
    }

    #[test]
    fn two_block_end_increment_matches_direct_scores() {
        let first = parse_word("4287,0");
        let second = parse_word("5461,0");
        let short_used = std::array::from_fn(|lag| {
            first.overlap_lower(first.shr(lag)) + second.overlap_lower(second.shr(lag))
        });
        let offsets = [0, 1, 4, 8, 10, 11, 12, 14, 16, 19, 22, 23];
        let mut end = TwoBlockEnd::new(first, WIDTH, second, WIDTH, 8, 8, 6, 7, 43, &short_used);
        for omit in [false, true] {
            if omit {
                end.omit_center_correction(WIDTH);
                end.omit_center_correction(2 * MARGIN);
            }
            for mut code in 0..3_u32.pow(8) {
                end.site[WIDTH..WIDTH + END_LENGTH].fill(0);
                let mut score = TwoBlockEndScore::default();
                let mut early_mass = 0;
                let mut occupied = Vec::new();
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
                    end.site[WIDTH + offset] = value;
                    occupied.push(WIDTH + offset);
                    let scores = end.end_scores(score, early_mass);
                    assert_eq!(
                        (scores, scores[2] + score.midpoint),
                        end.score_occupied(&occupied),
                    );
                }
            }
        }
    }

    #[test]
    fn triangular_long_pair_counts_cap_two_spans() {
        assert_eq!(two_span_mass_cap(7), 14);
        assert_eq!(two_span_mass_cap(12), 24);
        assert_eq!(two_span_mass_cap(20), 32);
    }

    #[test]
    fn nearby_spans_cannot_spend_the_same_cross_budget_twice() {
        let first = Span { length: 37, positive: 1 << 35, doubled: 1 << 35, mass: 2 };
        let second = Span { length: WIDTH, positive: 1, doubled: 1, mass: 2 };
        let anchor = Span { length: WIDTH, positive: 5, doubled: 5, mass: 4 };
        let empty = Span { length: WIDTH, positive: 0, doubled: 0, mass: 0 };
        assert!(nearby_spans(first, second, 37, [empty; 2], &[0; WIDTH], 3).is_some());
        assert!(nearby_spans(first, second, 37, [anchor, empty], &[0; WIDTH], 3).is_none());
    }

    #[test]
    fn long_overlaps_share_a_budget_even_when_spans_overlap() {
        for lane in 0..24 {
            for first in 0..=4_u128 {
                for second in 0..=4_u128 {
                    let shift = lane * 4;
                    assert_eq!(shared_long_budget(first << shift, second << shift), first + second <= 4);
                }
            }
        }
        let first = Span {
            length: 37,
            positive: (1 << 36) | 1,
            doubled: (1 << 36) | 1,
            mass: 4,
        };
        assert_eq!(packed_long_overlaps(first), 4_u128 << (4 * (36 - WIDTH)));
        assert!(!shared_long_budget(packed_long_overlaps(first), packed_long_overlaps(first)));
    }

    #[test]
    fn short_gap_packed_addition_respects_each_lag_independently() {
        let distances = [13, 14, 63, 64, 72];
        for count in 0..=4 {
            for partners in 0..=4 {
                for value in 1..=2 {
                    for distance in distances {
                        let mut before = LongOverlaps::default();
                        let mut incoming = LongOverlaps::default();
                        for d in distances {
                            before.set_initial(d, if d == distance { count } else { 2 });
                            incoming.set_initial(d, if d == distance { partners } else { 1 });
                        }
                        let expected = count + value * partners;
                        let after = before.add(incoming, value);
                        assert_eq!(after.is_some(), expected <= 4);
                        if let Some(after) = after {
                            for d in distances {
                                assert_eq!(after.at(d), if d == distance { expected } else { 2 + value });
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn short_gap_keeps_folded_pairs_and_charges_compatible_lifts() {
        let first = parse_word("585,585");
        let second = parse_word("5461,0");
        let mut pairs = Vec::new();
        for first_lift in local_lifts(first, WIDTH) {
            for second_lift in local_lifts(second, WIDTH) {
                if compatible_lifts(first_lift, second_lift) {
                    pairs.push((first_lift, second_lift));
                }
            }
        }
        assert_eq!(pairs.len(), 37);

        let short_used = minimum_internal_overlaps(&pairs);
        assert_eq!(short_used[1..], [0, 1, 6, 1, 0, 4, 0, 0, 2, 0, 0, 0]);
        let gap = ShortGap::new(first, second, MARGIN, 7, 6, 24, 43, (8, 8), &short_used).unwrap();
        assert_eq!(gap.binary[2], 1);
        assert_eq!(gap.near[2], 6);
        assert_eq!(gap.near[3], 12);
    }

    #[test]
    fn gap_updates_match_full_counts_and_rollback() {
        let first = parse_word("585,585");
        let second = parse_word("5461,0");
        let short_used = std::array::from_fn(|lag| {
            first.overlap_lower(first.shr(lag)) + second.overlap_lower(second.shr(lag))
        });
        for length in [MARGIN, 4 * MARGIN - 1] {
            let mut gap = ShortGap::new(first, second, length, 7, 6, 24, 43, (8, 8), &short_used).unwrap();
            let check = |gap: &ShortGap| {
                assert_eq!(gap.square_mass, gap.site[..gap.len].iter().map(|value| value * value).sum());
                let occupied = (0..gap.len).filter(|&position| gap.site[position] > 0)
                    .fold(0, |mask, position| mask | (1_u128 << position));
                let doubled = (0..gap.len).filter(|&position| gap.site[position] == 2)
                    .fold(0, |mask, position| mask | (1_u128 << position));
                assert_eq!(gap.occupied, occupied);
                assert_eq!(gap.doubled, doubled);
                for (start, window) in gap.site[..gap.len].windows(WIDTH).enumerate() {
                    assert_eq!(gap.window_mass[start], window.iter().sum());
                }
                for lag in 1..gap.len {
                    let count: i32 = (0..gap.len - lag).map(|i| gap.site[i] * gap.site[i + lag]).sum();
                    if lag < WIDTH {
                        assert_eq!(gap.near[lag], count);
                        let is_gap = |i| (WIDTH..gap.stop).contains(&i);
                        let additional: i32 = (0..gap.len - lag)
                            .filter(|&i| is_gap(i) || is_gap(i + lag))
                            .map(|i| (gap.site[i] + gap.site[i + lag] - 2).max(0))
                            .sum();
                        assert_eq!(gap.binary[lag], short_used[lag] as i32 + additional);
                    } else {
                        assert_eq!(gap.long.at(lag), count);
                    }
                }
                for start in WIDTH..=gap.stop {
                    let pair_budget: i32 = (WIDTH..gap.stop - start).map(|lag| 4 - gap.long.at(lag)).sum();
                    let cap = gap.anchor_mass.max(gap.far).max(gap.second_mass);
                    let excess = (0..=WEIGHT as i32).take_while(|e| e * (e + 1) / 2 <= pair_budget).last().unwrap();
                    let mass: i32 = gap.site[WIDTH..gap.stop].iter().sum();
                    assert_eq!(gap.remaining_gap_mass(start, mass), (gap.budget - mass).min(cap + excess) as usize);
                }
            };
            check(&gap);
            let mut assigned = Vec::new();
            for at in WIDTH..gap.stop {
                if at % 3 == 0 {
                    continue;
                }
                for v in (1..=2).rev() {
                    let direct = (at + 1 - WIDTH..=at).all(|start| {
                        gap.site[start..start + WIDTH].iter().sum::<i32>() + v <= gap.window_cap(start)
                    }) && (1..gap.len).all(|lag| {
                        let (a, b) = gap.pair(at, lag);
                        if lag < WIDTH {
                            gap.binary[lag] + (a + v - 2).max(0) + (b + v - 2).max(0) <= binary_overlap(lag) as i32
                        } else {
                            gap.long.at(lag) + v * (a + b) <= 4
                        }
                    });
                    let allowed = gap.allowed(at, v);
                    assert_eq!(allowed.is_some(), direct);
                    if let Some(long) = allowed {
                        let previous = std::mem::replace(&mut gap.long, long);
                        gap.update_site(at, v, 1);
                        assigned.push((at, v, previous));
                        check(&gap);
                        break;
                    }
                }
            }
            assert!(!assigned.is_empty());
            for (at, v, previous) in assigned.into_iter().rev() {
                gap.update_site(at, v, -1);
                gap.long = previous;
                check(&gap);
            }
        }
    }

    #[test]
    fn completed_gap_can_use_a_different_slope_for_each_occupancy() {
        let first = parse_word("585,585");
        let second = parse_word("5461,0");
        let short_used = std::array::from_fn(|lag| {
            first.overlap_lower(first.shr(lag)) + second.overlap_lower(second.shr(lag))
        });
        let mut gap = ShortGap::new(first, second, 18, 7, 6, 24, 43, (8, 8), &short_used).unwrap();
        let end_scores = [0, 126, 400, 400];
        let mut direct_bounds = [[0; 4]; 2];
        for (positions, direct) in [&[21, 29][..], &[22][..]].into_iter().zip(&mut direct_bounds) {
            let initial_long = gap.long;
            for &position in positions {
                gap.long = gap.allowed(position, 1).unwrap();
                gap.update_site(position, 1, 1);
            }
            let mass = positions.len() as i32;
            let occupancy = &gap.site[..gap.len];
            let correlations: Vec<i32> = (0..=2 * MARGIN)
                .map(|lag| occupancy.iter().zip(&occupancy[lag..]).map(|(a, b)| a * b).sum())
                .collect();
            let hull_k = correlations[0] + 2 * correlations[1..WIDTH].iter().sum::<i32>();
            let pair_error: i32 = (WIDTH..=2 * MARGIN)
                .map(|d| (4 - correlations[d]) * (2 * (25 - d) as i32).min(6))
                .sum();
            let remaining = 43 - mass;
            *direct = std::array::from_fn(|i| {
                let slope = (i + 1) as i32;
                (slope * (hull_k + remaining * 6 + 24) + slope * (slope - 1) / 2 * remaining
                    + pair_error + end_scores[i]).div_euclid(slope)
            });
            assert_eq!(gap.completed_bound(mass, &end_scores), *direct.iter().min().unwrap());
            for &position in positions.iter().rev() {
                gap.update_site(position, 1, -1);
            }
            gap.long = initial_long;
        }
        assert_eq!(direct_bounds, [[563, 568, 633, 607], [564, 563, 626, 599]]);
        assert_eq!(direct_bounds.map(|bounds| *bounds.iter().min().unwrap()), [563, 563]);
        assert_eq!((0..4).map(|i| direct_bounds[0][i].max(direct_bounds[1][i])).min(), Some(564));
    }

    #[test]
    fn least_far_window_with_an_empty_start_requires_a_twelve_site_following_gap() {
        let cycle = 729;
        let separation = WIDTH + MARGIN;
        let separated = |start| (separation..=cycle - separation).contains(&start);
        for starts_empty in [false, true] {
            let [before_limit, after_limit] = short_gap_limits(starts_empty);
            for second_start in separation..=cycle - separation {
                let before = second_start - WIDTH;
                let after = cycle - second_start - WIDTH;
                let retained = if before < 4 * MARGIN {
                    before < before_limit
                } else if after < 4 * MARGIN {
                    after < after_limit
                } else {
                    !starts_empty
                };
                assert_eq!(retained, !starts_empty || !separated(second_start + 1));
            }
        }
    }

    #[test]
    fn far_window_comparison_uses_the_original_ternary_order() {
        let reverse_code = |word| (0..WIDTH).fold(0, |code, at| 3 * code + digit(word, at));
        let start = 38;
        for second_code in 0..3_u32.pow(4) {
            let second = Word::from_ternary(second_code, WIDTH);
            for code in 0..3_u32.pow(4) {
                let window = Word::from_ternary(code, WIDTH);
                let occupied = u128::from(window.positive) << start;
                let doubled = u128::from(window.double) << start;
                let forward = LeastFarWindow { second, reversed: false };
                let reverse = LeastFarWindow { second, reversed: true };
                assert_eq!(forward.precedes_second(occupied, doubled, start, u64::MAX), code < second_code);
                assert_eq!(reverse.precedes_second(occupied, doubled, start, u64::MAX), reverse_code(window) < reverse_code(second));
            }
        }
    }

    #[test]
    fn reject_earlier_far_window_once_its_mass_reaches_seven() {
        let first = parse_word("4287,0");
        let second = parse_word("5461,0");
        let short_used = std::array::from_fn(|lag| {
            first.overlap_lower(first.shr(lag)) + second.overlap_lower(second.shr(lag))
        });
        let mut gap = ShortGap::new(first, second, 25, 7, 7, 0, 43, (8, 8), &short_used).unwrap();
        let site = 34;
        assert_eq!(gap.window_mass[site], 5);
        assert!(gap.allowed(site, 2).is_some());
        assert!(gap.require_least_far(second, false));
        assert_eq!(gap.window_cap(site), 7);
        assert_eq!(gap.window_cap(site + 1), 6);
        assert!(gap.allowed(site, 1).is_some());
        assert!(gap.allowed(site, 2).is_none());
        assert!(gap.require_least_far(second, true));
        assert_eq!(gap.window_cap(site + 1), 7);
        assert!(gap.allowed(site, 2).is_some());
    }

    #[test]
    fn shared_short_legs_close_the_short_gap_at_representative_23788() {
        let anchor = parse_word("6207,0");
        let second = parse_word("4825,0");
        let second_lifts = local_lifts(second, WIDTH);
        let pairs: Vec<_> = local_lifts(anchor, WIDTH).into_iter().flat_map(|a| {
            second_lifts.iter().copied().filter(move |&b| compatible_lifts(a, b)).map(move |b| (a, b))
        }).collect();
        let short_used = minimum_internal_overlaps(&pairs);
        let bound = |share| {
            short_two_block_bound(anchor, second, (8, 8), 7, 6, 23, &short_used, true, share).0
        };
        assert_eq!(bound(false), 548);
        assert_eq!(bound(true), 547);
    }

    #[test]
    fn short_leg_budget_closes_the_long_gap_at_representative_5225() {
        let first = parse_word("561,561");
        let second = parse_word("5461,0");
        let short_used = std::array::from_fn(|lag| {
            first.overlap_lower(first.shr(lag)) + second.overlap_lower(second.shr(lag))
        });
        let (ordinary, _) = middle_two_block_bound(first, second, 8, 7, 6, 24, &short_used, false);
        let (with_short_legs, _) = middle_two_block_bound(first, second, 8, 7, 6, 24, &short_used, true);
        assert_eq!(ordinary, 549);
        assert_eq!(with_short_legs, 543);
    }
}
