const WIDTH: usize = 13;
const MARGIN: usize = WIDTH - 1;
const WEIGHT: u32 = 58;
const REQUIRED: u32 = 548;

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


fn parse_word(field: &str) -> Word {
    let (positive, double) = field.split_once(',').unwrap();
    Word { positive: positive.parse().unwrap(), double: double.parse().unwrap() }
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

fn tight_coverage(a: Word, b: Word, candidates: &[Word]) -> u32 {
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

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [path, start, end] = args.as_slice() else { panic!("expected pair list, first index, last index"); };
    let data = std::fs::read_to_string(path).unwrap();
    let rows: Vec<_> = data.lines().collect();
    let first_index: usize = start.parse().unwrap();
    let last_index: usize = end.parse().unwrap();
    assert!(1 <= first_index && first_index <= last_index && last_index <= rows.len());

    let words: Vec<_> = (0..3_u32.pow(WIDTH as u32))
        .map(|i| Word::from_ternary(i, WIDTH))
        .filter(|&word| word.mass() == 7 && valid(word, WIDTH, WEIGHT))
        .map(|word| (word, local_lifts(word)))
        .collect();
    assert_eq!(words.len(), 27602);
    let mut empty = 0;
    let mut localized = 0;
    let mut unlocalized = 0;
    for (offset, row) in rows[first_index - 1..last_index].iter().enumerate() {
        let index = first_index + offset;
        let (left, right) = row.split_once(' ').unwrap();
        let (a, b) = (parse_word(left), parse_word(right));
        assert!(a.mass() == 8 && b.mass() == 8 && far_compatible(a, b));
        let b_lifts = local_lifts(b);
        let ab: Vec<_> = local_lifts(a)
            .into_iter()
            .flat_map(|x| b_lifts.iter().copied().map(move |y| (x, y)))
            .filter(|&(x, y)| {
                (1..WIDTH).all(|lag| x.internal[lag] + y.internal[lag] <= binary_overlap(lag))
                    && cross(x, y)
            })
            .collect();
        assert!(!ab.is_empty());
        let candidates: Vec<_> = words
            .iter()
            .filter(|(c, lifts)| {
                far_compatible(a, *c) && far_compatible(b, *c) &&
                lifts.iter().any(|&z| ab.iter().any(|&(x, y)| {
                    (1..WIDTH).all(|d| x.internal[d] + y.internal[d] + z.internal[d] <= binary_overlap(d))
                        && cross(x, z) && cross(y, z)
                }))
            })
            .collect();
        let can_separate = candidates.iter().enumerate().any(|(i, (c, c_lifts))| {
            candidates[i + 1..].iter().any(|(d, d_lifts)| {
                far_compatible(*c, *d) && ab.iter().any(|&(x, y)| {
                    c_lifts.iter().copied().any(|z| {
                        cross(x, z) && cross(y, z) && d_lifts.iter().copied().any(|w| {
                            (1..WIDTH).all(|lag| {
                                x.internal[lag] + y.internal[lag] + z.internal[lag] + w.internal[lag]
                                    <= binary_overlap(lag)
                            }) && cross(x, w) && cross(y, w) && cross(z, w)
                        })
                    })
                })
            })
        });
        let (base, cap, cover) = if candidates.is_empty() {
            empty += 1;
            (6, 6, 0)
        } else if !can_separate {
            localized += 1;
            let digits: Vec<_> = candidates.iter().map(|(word, _)| *word).collect();
            (6, 7, tight_coverage(a, b, &digits))
        } else {
            unlocalized += 1;
            (7, 7, 0)
        };
        println!("pair={index} {row} candidates={} cap={cap} base={base} cover={cover}", candidates.len());
    }
    eprintln!("first={first_index} last={last_index} empty={empty} localized={localized} unlocalized={unlocalized}");
}
