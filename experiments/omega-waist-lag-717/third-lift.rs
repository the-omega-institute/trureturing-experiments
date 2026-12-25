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

fn cross(a: Lift, b: Lift) -> bool {
    (0..WIDTH).all(|d| directed_cross(a, b, d) && (d == 0 || directed_cross(b, a, d)))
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

fn main() {
    let mut words = vec![Vec::new(); 8];
    for code in 0..3_u32.pow(WIDTH as u32) {
        let word = Word::from_ternary(code, WIDTH);
        if word.mass() <= 7 && valid(word, WIDTH, WEIGHT) {
            words[word.mass() as usize].push(word);
        }
    }
    let raw = std::fs::read_to_string(std::env::args().nth(1).unwrap()).unwrap();
    for line in raw.lines().filter(|l| l.starts_with("unresolved pair")) {
        let (a, b) = line.split_once("} Word").unwrap();
        let (a, b) = (parse(a), parse(b));
        let b_lifts = local_lifts(b);
        let ab: Vec<_> = local_lifts(a)
            .into_iter()
            .flat_map(|x| b_lifts.iter().copied().map(move |y| (x, y)))
            .filter(|&(x, y)| {
                (1..WIDTH).all(|d| x.internal[d] + y.internal[d] <= binary_overlap(d))
                    && cross(x, y)
            })
            .collect();
        let allowed: Vec<_> = words[7]
            .iter()
            .copied()
            .filter(|&c| {
                far_compatible(a, c)
                    && far_compatible(b, c)
                    && local_lifts(c).into_iter().any(|z| {
                        ab.iter().any(|&(x, y)| {
                            (1..WIDTH).all(|d| {
                                x.internal[d] + y.internal[d] + z.internal[d] <= binary_overlap(d)
                            }) && cross(x, z)
                                && cross(y, z)
                        })
                    })
            })
            .collect();
        let edges = allowed
            .iter()
            .enumerate()
            .map(|(i, &x)| {
                allowed[i + 1..]
                    .iter()
                    .filter(|&&y| far_compatible(x, y))
                    .count()
            })
            .sum::<usize>();
        println!(
            "{},{} {},{} mass7={} edges={}",
            a.positive,
            a.double,
            b.positive,
            b.double,
            allowed.len(),
            edges
        );
    }
}
