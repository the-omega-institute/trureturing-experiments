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

fn far_compatible(left: Word, right: Word) -> bool {
    (0..WIDTH).all(|offset| {
        left.product(right.shr(offset)) <= 4
            && (offset == 0 || right.product(left.shr(offset)) <= 4)
    })
}

#[derive(Clone, Copy)]
struct Lift {
    lower: u64,
    upper: u64,
    internal: [u32; WIDTH],
}

fn local_lifts(word: Word) -> Vec<Lift> {
    let singles = word.positive ^ word.double;
    let fixed = singles & singles.wrapping_neg();
    let mut lifts = Vec::new();
    let mut subset = singles ^ fixed;
    loop {
        let lower = word.double | subset | fixed;
        let upper = word.double | (singles ^ subset ^ fixed);
        let internal = std::array::from_fn(|lag| {
            (lower & (lower >> lag)).count_ones() + (upper & (upper >> lag)).count_ones()
        });
        if (1..WIDTH).all(|lag| internal[lag] <= binary_overlap(lag)) {
            lifts.push(Lift {
                lower,
                upper,
                internal,
            });
        }
        if subset == 0 {
            break;
        }
        subset = (subset - 1) & (singles ^ fixed);
    }
    lifts
}

fn directed_cross(first: Lift, second: Lift, offset: usize) -> bool {
    let low = second.lower >> offset;
    let high = second.upper >> offset;
    (first.lower & low).count_ones() + (first.upper & high).count_ones() <= 2
        && (first.lower & high).count_ones() + (first.upper & low).count_ones() <= 2
}

fn compatible_lifts(first: &[(u32, Lift)], second: &[(u32, Lift)]) -> bool {
    for &(_, a) in first {
        for &(_, b) in second {
            if !(1..WIDTH).all(|lag| a.internal[lag] + b.internal[lag] <= binary_overlap(lag)) {
                continue;
            }
            if (0..WIDTH).all(|offset| {
                directed_cross(a, b, offset) && (offset == 0 || directed_cross(b, a, offset))
            }) {
                return true;
            }
        }
    }
    false
}

fn main() {
    let words: Vec<_> = (0..3_u32.pow(WIDTH as u32))
        .map(|code| Word::from_ternary(code, WIDTH))
        .filter(|&word| word.mass() == 8 && valid(word, WIDTH, WEIGHT))
        .collect();
    let mut cache = std::collections::HashMap::new();
    let mut counts = [0; 4];
    for (i, &a) in words.iter().enumerate() {
        for (j, &b) in words.iter().enumerate().skip(i + 1) {
            if !far_compatible(a, b) {
                continue;
            }
            counts[0] += 1;
            cache.entry(i).or_insert_with(|| {
                local_lifts(a)
                    .into_iter()
                    .map(|x| (x.internal[1], x))
                    .collect::<Vec<_>>()
            });
            cache.entry(j).or_insert_with(|| {
                local_lifts(b)
                    .into_iter()
                    .map(|x| (x.internal[1], x))
                    .collect::<Vec<_>>()
            });
            if cache[&i].is_empty() || cache[&j].is_empty() {
                counts[1] += 1;
            } else if !compatible_lifts(&cache[&i], &cache[&j]) {
                counts[2] += 1;
            } else {
                counts[3] += 1;
                println!("{},{} {},{}", a.positive, a.double, b.positive, b.double);
            }
        }
    }
    eprintln!(
        "far_edges={} no_local_lift={} no_joint_lift={} liftable_edges={}",
        counts[0], counts[1], counts[2], counts[3]
    );
}
