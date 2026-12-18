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

struct TwoBlockEnd {
    length: usize,
    other: Vec<i32>,
    other_occupied: Vec<(usize, i32)>,
    occupied: Vec<usize>,
    mixed_weights: [i32; END_LENGTH],
    cross_weights: [i32; END_LENGTH],
    midpoint_weights: [i32; END_LENGTH],
    cross: [i32; JOIN_LENGTH + FULL_LENGTH],
    site: [i32; JOIN_LENGTH],
    long: [i32; JOIN_LENGTH],
    short: [i32; WIDTH],
    singleton_caps: [i32; END_LENGTH],
    full_width_cap: i32,
    external_cap: i32,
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
    ) -> Self {
        let mut side = Self {
            length,
            other: (0..other_length).map(|j| digit(other_word, j)).collect(),
            other_occupied: (0..other_length)
                .map(|j| (j, digit(other_word, j)))
                .filter(|&(_, mass)| mass > 0)
                .collect(),
            occupied: Vec::with_capacity(JOIN_LENGTH),
            mixed_weights: [0; END_LENGTH],
            cross_weights: [0; END_LENGTH],
            midpoint_weights: [0; END_LENGTH],
            cross: [0; JOIN_LENGTH + FULL_LENGTH],
            site: [0; JOIN_LENGTH],
            long: [0; JOIN_LENGTH],
            short: [0; WIDTH],
            singleton_caps: [2; END_LENGTH],
            full_width_cap,
            external_cap,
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
        for i in 0..length {
            for (j, &v) in side.other.iter().enumerate() {
                side.cross[i + FULL_LENGTH - j] += v * side.site[i];
            }
        }
        for d in 1..WIDTH {
            side.short[d] = word.overlap_lower(word.shr(d)) as i32;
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
                if side
                    .other
                    .iter()
                    .enumerate()
                    .all(|(j, &w)| side.cross[i + FULL_LENGTH - j] + v * w <= 4)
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

    fn visit(&mut self, i: usize, mass: i32) {
        let known = self.occupied.partition_point(|&j| j < self.length);
        self.visit_occupied(i, mass, known);
    }

    fn visit_occupied(&mut self, start: usize, mass: i32, known: usize) {
        self.count += 1;
        let end = &self.occupied[known..];
        let (scores, midpoint) = self.score_occupied(end);
        self.best3_midpoint = self.best3_midpoint.max(midpoint);
        if end.first().is_some_and(|&j| j < self.length + MARGIN) {
            self.best3_nonempty = self.best3_nonempty.max(scores[2]);
        }
        for (best, score) in self.best.iter_mut().zip(scores) {
            *best = (*best).max(score);
        }
        for i in start..self.length + END_LENGTH {
            let first = i + 1 - WIDTH;
            let running: i32 = self.site[first..i].iter().sum();
            let window_cap = if first >= self.length {
                self.external_cap
            } else {
                self.full_width_cap
            };
            let mut cap = self.singleton_caps[i - self.length]
                .min(window_cap - running)
                .min(self.budget - mass);
            if i < self.length + WIDTH {
                let exterior_used: i32 = self.site[self.length..i].iter().sum();
                cap = cap.min(self.external_cap - exterior_used);
            }
            for digit in 1..=cap {
                let allowed = self.other_occupied.iter().all(|&(j, other)| {
                    self.cross[i + FULL_LENGTH - j] + digit * other <= 4
                }) && self.occupied.iter().all(|&j| {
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
        for &(j, other) in &self.other_occupied {
            self.cross[site + FULL_LENGTH - j] += sign * digit * other;
        }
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

fn middle_two_block_bound(block: Word, second: Word, global_cap: i32, third_cap: u32, base: i32, coverage: i32) -> (i32, usize) {
    let budget = (WEIGHT - block.mass() - second.mass()) as i32;
    let cap = third_cap as i32;
    let h = second.mass() as i32;
    let mut ends = [
        TwoBlockEnd::new(block, WIDTH, second, WIDTH, global_cap, global_cap, base, cap, budget),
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
        ),
        TwoBlockEnd::new(second, WIDTH, block, WIDTH, h, h, base, cap, budget),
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
        ),
    ];
    let error: i32 = (WIDTH..=2 * MARGIN)
        .map(|d| (4 - ends[0].long[d]) * ends[0].center[d - WIDTH])
        .sum();
    for (i, end) in ends.iter_mut().enumerate() {
        end.visit(if i < 2 { WIDTH } else { WIDTH }, 0);
    }
    let core = full_near_total(block, WIDTH) + full_near_total(second, WIDTH) + budget * base + coverage;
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
    let upper = if cap >= 3 {
        // A distance-22 pair has only one midpoint. A doubled midpoint
        // requires two lag-11 binary overlaps, and its endpoints must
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
    if upper >= REQUIRED as i32 {
        let scores: Vec<_> = ends
            .iter()
            .map(|end| (end.best[2], end.best3_nonempty))
            .collect();
        eprintln!("uncut middle block={block:?} second={second:?} core={core} error={error} scores={scores:?} refined={refined_three_end_sum}");
    }
    (upper, ends.iter().map(|end| end.count).sum())
}

struct ShortGap {
    site: [i32; 3 * FULL_LENGTH],
    long: [i32; 3 * FULL_LENGTH],
    binary: [i32; WIDTH],
    caps: [i32; 4 * MARGIN],
    len: usize,
    stop: usize,
    far: i32,
    base: i32,
    coverage: i32,
    anchor_mass: i32,
    anchor_far: i32,
    second_mass: i32,
    budget: i32,
    best: [i32; 4],
    count: usize,
}

impl ShortGap {
    fn new(block: Word, second: Word, length: usize, far: i32, base: i32, coverage: i32, budget: i32, anchor_caps: (i32, i32)) -> Option<Self> {
        let stop = WIDTH + length;
        let len = stop + WIDTH;
        let mut gap = Self {
            site: [0; 3 * FULL_LENGTH],
            long: [0; 3 * FULL_LENGTH],
            binary: [0; WIDTH],
            caps: [0; 4 * MARGIN],
            len,
            stop,
            far,
            base,
            coverage,
            anchor_mass: anchor_caps.0,
            anchor_far: anchor_caps.1,
            second_mass: second.mass() as i32,
            budget,
            best: [i32::MIN / 4; 4],
            count: 0,
        };
        for i in 0..WIDTH {
            gap.site[i] = digit(block, i);
        }
        for i in 0..WIDTH {
            gap.site[stop + i] = digit(second, i);
        }
        for d in 1..len {
            gap.long[d] = (0..len - d).map(|i| gap.site[i] * gap.site[i + d]).sum();
            if d < WIDTH {
                gap.binary[d] = (0..len - d)
                    .map(|i| (gap.site[i] + gap.site[i + d] - 2).max(0))
                    .sum();
                if gap.binary[d] > binary_overlap(d) as i32 {
                    return None;
                }
            } else if gap.long[d] > 4 {
                return None;
            }
        }
        for i in WIDTH..stop {
            for v in (1..=2).rev() {
                if gap.allowed(i, v) {
                    gap.caps[i - WIDTH] = v;
                    break;
                }
            }
        }
        Some(gap)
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
        self.second_mass
    }

    fn allowed(&self, at: usize, v: i32) -> bool {
        let first = (at + 1).saturating_sub(WIDTH);
        let last = at.min(self.len - WIDTH);
        if (first..=last)
            .any(|i| self.site[i..i + WIDTH].iter().sum::<i32>() + v > self.window_cap(i))
        {
            return false;
        }
        (1..self.len).all(|d| {
            let (a, b) = self.pair(at, d);
            if d < WIDTH {
                self.binary[d] + (a + v - 2).max(0) + (b + v - 2).max(0) <= binary_overlap(d) as i32
            } else {
                self.long[d] + v * (a + b) <= 4
            }
        })
    }

    fn shift(&mut self, at: usize, v: i32, direction: i32) {
        if v == 0 {
            return;
        }
        for d in 1..self.len {
            let (a, b) = self.pair(at, d);
            self.long[d] += direction * v * (a + b);
            if d < WIDTH {
                self.binary[d] += direction * ((a + v - 2).max(0) + (b + v - 2).max(0));
            }
        }
    }

    fn relaxed(&self, start: usize, mass: i32) -> [i32; 4] {
        let square: i32 = self.site[..self.len].iter().map(|p| p * p).sum();
        let fixed = square + 2 * self.long[1..WIDTH].iter().sum::<i32>();
        let error: i32 = (WIDTH..=2 * MARGIN)
            .map(|d| (4 - self.long[d]) * (self.far - 1).min((2 * (2 * WIDTH - 1 - d)) as i32))
            .sum();
        std::array::from_fn(|i| {
            let slope = (i + 1) as i32;
            let intercept = slope * (slope - 1) / 2;
            let mut choices = Vec::new();
            for position in start..self.stop {
                let max_count = self.caps[position - WIDTH];
                if max_count == 0 {
                    continue;
                }
                let range = position - MARGIN..=position + MARGIN;
                let mix: i32 = range.clone().map(|j| self.site[j]).sum();
                let local_max: i32 = range
                    .filter(|&j| (start..self.stop).contains(&j))
                    .map(|j| self.caps[j - WIDTH])
                    .sum();
                let neighborhood_cap =
                    self.window_cap(position - MARGIN) + self.window_cap(position) - 1;
                let inside = local_max.min(neighborhood_cap - mix);
                let penalty: i32 = (WIDTH..=2 * MARGIN)
                    .map(|d| {
                        let (a, b) = self.pair(position, d);
                        (a + b) * (self.far - 1).min((2 * (2 * WIDTH - 1 - d)) as i32)
                    })
                    .sum();
                let reward = slope * (inside + 2 * mix - self.base) - intercept - penalty;
                if reward > 0 {
                    choices.extend(std::iter::repeat_n(reward, max_count as usize));
                }
            }
            choices.sort_unstable_by(|a, b| b.cmp(a));
            slope * (fixed + (self.budget - mass) * self.base + self.coverage)
                + intercept * (self.budget - mass)
                + error
                + choices
                    .iter()
                    .take((self.budget - mass) as usize)
                    .sum::<i32>()
        })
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
            let square: i32 = self.site[..self.len].iter().map(|p| p * p).sum();
            let hull_k = square + 2 * self.long[1..WIDTH].iter().sum::<i32>();
            let t: i32 = (WIDTH..=2 * MARGIN)
                .map(|d| (4 - self.long[d]) * (self.far - 1).min((2 * (2 * WIDTH - 1 - d)) as i32))
                .sum();
            let remaining = self.budget - mass;
            for slope in 1..=4 {
                let slope = slope as i32;
                let value = slope * (hull_k + remaining * self.base + self.coverage)
                    + slope * (slope - 1) / 2 * remaining
                    + t;
                self.best[slope as usize - 1] = self.best[slope as usize - 1].max(value);
            }
            return;
        }
        for v in 0..=self.caps[at - WIDTH].min(self.budget - mass) {
            if !self.allowed(at, v) {
                continue;
            }
            self.shift(at, v, 1);
            self.site[at] = v;
            self.visit(at + 1, mass + v, end_scores, maximum);
            self.site[at] = 0;
            self.shift(at, v, -1);
        }
    }
}

fn short_two_block_bound(block: Word, second: Word, anchor_caps: (i32, i32), third_cap: u32, base: i32, coverage: i32) -> (i32, usize) {
    let budget = (WEIGHT - block.mass() - second.mass()) as i32;
    let cap = third_cap as i32;
    let h = second.mass() as i32;
    let mut result = (0, 0);
    for (block, second) in [
        (block, second),
        (block.reverse(WIDTH), second.reverse(WIDTH)),
    ] {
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
        );
        let mut right = TwoBlockEnd::new(second, WIDTH, block, WIDTH, h, h, base, cap, budget);
        left.visit(WIDTH, 0);
        right.visit(WIDTH, 0);
        result.1 += left.count + right.count;
        let mut end_scores = std::array::from_fn(|i| left.best[i] + right.best[i]);
        // A width-twelve cap g puts at most g+15 copies in a
        // short gap of length <=43. Another copy would force 136 long
        // pairs, more than the available 4*(43-12) pairs.
        if budget - (anchor_caps.1 + 15) > anchor_caps.1 + h {
            // The other gap has length >=618. At most 49 copies cannot
            // bridge its first and last eleven sites at steps <=11.
            // A run meeting the interior has an interior endpoint.
            end_scores[2] -= 3;
        }
        for length in MARGIN..4 * MARGIN {
            let Some(mut gap) = ShortGap::new(block, second, length, cap, base, coverage, budget, anchor_caps) else {
                continue;
            };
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
            let cut = (1..=4)
                .map(|slope| {
                    let i = slope as usize - 1;
                    (gap.best[i] + end_scores[i]).div_euclid(slope)
                })
                .min()
                .unwrap();
            if cut >= REQUIRED as i32 {
                eprintln!("uncut short block={block:?} second={second:?} cap={cap} gap={length} cut={cut} gap_scores={:?} left={:?} right={:?}", gap.best, left.best, right.best);
            }
            result.0 = result.0.max(cut);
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
    block_lifts: &[Lift],
    second_lifts: &[Lift],
    third_lifts: &[Lift],
) -> bool {
    block_lifts.iter().any(|&block| {
        second_lifts.iter().copied().filter(|&second| compatible_lifts(block, second))
            .any(|second| third_lifts.iter().copied().filter(|&third| compatible_lifts(block, third))
                 .any(|third| compatible_cross(second, third)
                      && (1..WIDTH).all(|lag| {
                          block.internal[lag] + second.internal[lag] + third.internal[lag]
                              <= binary_overlap(lag)
                      })))
    })
}

fn main() {
    let mut args = std::env::args().skip(1);
    let first = Word {
        positive: args.next().expect("anchor occupied mask").parse().unwrap(),
        double: args.next().expect("anchor doubled mask").parse().unwrap(),
    };
    let baseline = std::fs::read_to_string(args.next().expect("completed far-seven output")).unwrap();
    let footer = baseline.lines().last().expect("far-seven summary");
    assert!(footer.starts_with(&format!("first={first:?} attained_far=7 ")));
    let branch_count: usize = footer.split_once("branches=").unwrap().1
        .split_whitespace().next().unwrap().parse().unwrap();
    let baseline_max: i32 = footer.split_once("maximum=").unwrap().1.parse().unwrap();
    let rows: Vec<_> = baseline.lines().filter(|line| line.starts_with("second=")).collect();
    assert_eq!(rows.len(), branch_count);
    let anchor_lifts = local_lifts(first, WIDTH);
    let mass_seven_words: Vec<_> = (0..3_u32.pow(WIDTH as u32))
        .map(|code| Word::from_ternary(code, WIDTH))
        .filter(|&word| word.mass() == 7 && valid(word, WIDTH, WEIGHT))
        .filter(|&word| far_compatible(first, word))
        .map(|word| (word, local_lifts(word, WIDTH)))
        .collect();
    let maximum = first.mass() as i32;
    let mut largest_old = 0;
    let mut largest_new = 0;
    let mut remaining = 0;
    for row in rows {
        let field = |name| row.split_once(name).unwrap().1.split_whitespace().next().unwrap()
            .parse::<i32>().unwrap();
        let old = field("middle=").max(field("short="));
        largest_old = largest_old.max(old);
        if old < REQUIRED as i32 {
            largest_new = largest_new.max(old);
            continue;
        }
        assert_eq!(field("third_cap="), 7);
        let second = parse(row);
        let second_lifts = local_lifts(second, WIDTH);
        let candidates: Vec<_> = mass_seven_words.iter()
            .filter(|(word, lifts)| {
                far_compatible(second, *word) && compatible_with_both(&anchor_lifts, &second_lifts, lifts)
            })
            .cloned().collect();
        // A word cannot form a separated pair with itself: its squared mass
        // exceeds four. For distinct words also test common lifts of both anchors.
        let mut separated = false;
        'pairs: for (i, (word, lifts)) in candidates.iter().enumerate() {
            for (other, other_lifts) in &candidates[i + 1..] {
                if !far_compatible(*word, *other) {
                    continue;
                }
                for &anchor in &anchor_lifts {
                    for &placed in &second_lifts {
                        if !compatible_lifts(anchor, placed) {
                            continue;
                        }
                        for &u in lifts {
                            if !compatible_lifts(anchor, u) || !compatible_cross(placed, u) {
                                continue;
                            }
                            for &v in other_lifts {
                                if compatible_lifts(anchor, v)
                                    && compatible_cross(placed, v)
                                    && compatible_cross(u, v)
                                    && (1..WIDTH).all(|lag| {
                                        anchor.internal[lag] + placed.internal[lag]
                                            + u.internal[lag] + v.internal[lag]
                                            <= binary_overlap(lag)
                                    })
                                {
                                    separated = true;
                                    break 'pairs;
                                }
                            }
                        }
                    }
                }
            }
        }
        let cover = (!separated && !candidates.is_empty())
            .then(|| tight_coverage(first, &candidates, 7).min(tight_coverage(second, &candidates, 7)));
        if let Some(coverage) = cover {
            let (middle, middle_visits) =
                middle_two_block_bound(first, second, maximum, 7, 6, coverage as i32);
            let (short, short_visits) =
                short_two_block_bound(first, second, (maximum, maximum), 7, 6, coverage as i32);
            let refined = middle.max(short).min(old);
            remaining += usize::from(refined >= REQUIRED as i32);
            largest_new = largest_new.max(refined);
            println!("second={second:?} third_count={} coverage={coverage} middle={middle} short={short} middle_visits={middle_visits} short_visits={short_visits}", candidates.len());
        } else {
            remaining += 1;
            largest_new = largest_new.max(old);
            println!("second={second:?} third_count={} original_bound={old}", candidates.len());
        }
    }
    assert_eq!(largest_old, baseline_max);
    println!("first={first:?} branches={branch_count} remaining={remaining} maximum={largest_new}");
}
