// Enumerate separated fourteen-site windows for the lag-715 folded profile.
const WIDTH: usize = 14;
const HALF: usize = WIDTH / 2;
const CROSS_CAP: u32 = 4;

#[derive(Clone, Copy, Debug, Default)]
struct Window {
    left: [u32; HALF],
    right: [u32; HALF],
}

impl Window {
    fn at(self, index: usize) -> u32 {
        if index < HALF {
            self.left[index]
        } else {
            self.right[WIDTH - 1 - index]
        }
    }

    fn masks(self) -> (u32, u32) {
        (0..WIDTH).fold((0, 0), |(occupied, doubled), i| {
            (
                occupied | (u32::from(self.at(i) >= 1) << i),
                doubled | (u32::from(self.at(i) == 2) << i),
            )
        })
    }
}

fn compatible(a: Window, b: Window) -> bool {
    let (a_occupied, a_doubled) = a.masks();
    let (b_occupied, b_doubled) = b.masks();
    let cross = |left: (u32, u32), right: (u32, u32), d: usize| {
        let occupied = right.0 >> d;
        let doubled = right.1 >> d;
        (left.0 & occupied).count_ones()
            + (left.1 & occupied).count_ones()
            + (left.0 & doubled).count_ones()
            + (left.1 & doubled).count_ones()
    };
    let left = (a_occupied, a_doubled);
    let right = (b_occupied, b_doubled);
    // Offsets 7 through 13 and their negatives passed the prefix checks.
    if cross(left, right, 0) > CROSS_CAP
        || (1..HALF).any(|d| cross(left, right, d) > CROSS_CAP || cross(right, left, d) > CROSS_CAP)
    {
        return false;
    }
    (1..HALF).all(|d| {
        let used = (a_occupied & (a_doubled >> d)).count_ones()
            + (a_doubled & (a_occupied >> d)).count_ones()
            + (b_occupied & (b_doubled >> d)).count_ones()
            + (b_doubled & (b_occupied >> d)).count_ones();
        used <= 30 - 4 * d as u32
    })
}

fn forced(x: u32, y: u32) -> u32 {
    (x + y).saturating_sub(2)
}

struct Lift {
    layers: [u32; 2],
    internal: [u32; WIDTH],
}

fn lifts(occupied: u32, doubled: u32) -> impl Iterator<Item = Lift> {
    let single = occupied ^ doubled;
    // Exchanging the two layers of a window preserves feasibility.
    let variable = single & single.wrapping_sub(1);
    std::iter::successors(Some(variable), move |&selected| {
        selected.checked_sub(1).map(|previous| previous & variable)
    })
    .filter_map(move |selected| {
        let layers = [doubled | selected, doubled | (single ^ selected)];
        let internal = std::array::from_fn(|d| {
            layers
                .iter()
                .map(|&layer| (layer & (layer >> d)).count_ones())
                .sum()
        });
        (1..WIDTH)
            .all(|d| internal[d] <= 30 - 4 * d.min(7) as u32)
            .then_some(Lift { layers, internal })
    })
}

fn joint_lift(a: Window, b: Window) -> Option<([u32; 2], [u32; 2])> {
    let (a_occupied, a_doubled) = a.masks();
    let (b_occupied, b_doubled) = b.masks();
    let second: Vec<_> = lifts(b_occupied, b_doubled).collect();
    let align = |x: [u32; 2], y: [u32; 2], d: usize| {
        let aa = (x[0] & (y[0] >> d)).count_ones();
        let ab = (x[0] & (y[1] >> d)).count_ones();
        let ba = (x[1] & (y[0] >> d)).count_ones();
        let bb = (x[1] & (y[1] >> d)).count_ones();
        aa + bb <= 2 && ab + ba <= 2
    };
    for x in lifts(a_occupied, a_doubled) {
        for y in &second {
            if (1..WIDTH).all(|d| x.internal[d] + y.internal[d] <= 30 - 4 * d.min(7) as u32)
                && align(x.layers, y.layers, 0)
                && (1..WIDTH).all(|d| align(x.layers, y.layers, d) && align(y.layers, x.layers, d))
            {
                return Some((x.layers, y.layers));
            }
        }
    }
    None
}

#[derive(Default)]
struct Search {
    target: [u32; 2],
    checked: u64,
    census: Option<Vec<(Window, Window)>>,
    witness: Option<(Window, Window)>,
    require_lift: bool,
    layer_witness: Option<([u32; 2], [u32; 2])>,
}

impl Search {
    fn visit(&mut self, r: usize, sum: u32, mass: [u32; 2], a: &mut Window, b: &mut Window) {
        // Each added layer determines two more alignment coefficients. All
        // remaining coefficients contribute at most four each.
        if self.witness.is_some()
            || sum + CROSS_CAP * ((2 * (WIDTH - r) - 1) as u32) < self.target[0] * self.target[1]
        {
            return;
        }
        let remaining = 4 * (HALF - r) as u32;
        if (0..2).any(|i| mass[i] > self.target[i] || mass[i] + remaining < self.target[i]) {
            return;
        }
        if r == HALF {
            self.checked += 1;
            if !compatible(*a, *b) {
                return;
            }
            if self.require_lift {
                self.layer_witness = joint_lift(*a, *b);
                if self.layer_witness.is_none() {
                    return;
                }
            }
            if let Some(pairs) = self.census.as_mut() {
                pairs.push((*a, *b));
            } else {
                self.witness = Some((*a, *b));
            }
            return;
        }

        let mut inside = [0; 3];
        for i in 1..r {
            let j = r - i;
            inside[0] += forced(a.left[i], a.right[j]) + forced(b.left[i], b.right[j]);
            inside[1] += a.left[i] * b.right[j];
            inside[2] += b.left[i] * a.right[j];
        }
        if inside[0] > 2 || inside[1] > CROSS_CAP || inside[2] > CROSS_CAP {
            return;
        }
        for a_left in 0..=2 {
            for a_right in 0..=2 {
                let a_internal = if r == 0 {
                    forced(a_left, a_right)
                } else {
                    forced(a_left, a.right[0]) + forced(a.left[0], a_right)
                };
                if inside[0] + a_internal > 2 {
                    continue;
                }
                for b_left in 0..=2 {
                    for b_right in 0..=2 {
                        let b_internal = if r == 0 {
                            forced(b_left, b_right)
                        } else {
                            forced(b_left, b.right[0]) + forced(b.left[0], b_right)
                        };
                        if inside[0] + a_internal + b_internal > 2 {
                            continue;
                        }
                        let (ab, ba) = if r == 0 {
                            (a_left * b_right, b_left * a_right)
                        } else {
                            (
                                inside[1] + a_left * b.right[0] + a.left[0] * b_right,
                                inside[2] + b_left * a.right[0] + b.left[0] * a_right,
                            )
                        };
                        if ab > CROSS_CAP || ba > CROSS_CAP {
                            continue;
                        }
                        a.left[r] = a_left;
                        a.right[r] = a_right;
                        b.left[r] = b_left;
                        b.right[r] = b_right;
                        self.visit(
                            r + 1,
                            sum + ab + ba,
                            [mass[0] + a_left + a_right, mass[1] + b_left + b_right],
                            a,
                            b,
                        );
                    }
                }
            }
        }
    }
}

fn verify_lifted_caps() {
    let lifted_tests = [
        ([12, 7], false),
        ([16, 5], false),
        ([8, 8], true),
        ([9, 8], true),
        ([10, 8], true),
        ([11, 8], true),
        ([12, 6], true),
        ([13, 6], true),
        ([14, 6], true),
        ([15, 5], true),
        ([16, 4], true),
    ];
    for (target, expect_witness) in lifted_tests {
        let mut search = Search {
            target,
            require_lift: true,
            ..Search::default()
        };
        search.visit(0, 0, [0; 2], &mut Window::default(), &mut Window::default());
        assert_eq!(
            search.layer_witness.is_some(),
            expect_witness,
            "masses {target:?}"
        );
        println!(
            "masses={target:?} endpoint_pairs_checked={} first_joint={:?}",
            search.checked, search.layer_witness
        );
    }
}

fn anchor_census() {
    let mut reflection_count = [0u64; 2 * WIDTH + 1];
    let mut compact_count = reflection_count;
    let mut liftable_count = reflection_count;
    for occupied in 1u32..1 << WIDTH {
        let span = u32::BITS - occupied.leading_zeros();
        let reflect = |mask: u32, width: u32| mask.reverse_bits() >> (u32::BITS - width);
        let mut doubled = occupied;
        loop {
            if (1..WIDTH).all(|d| {
                let forced = (occupied & (doubled >> d)).count_ones()
                    + (doubled & (occupied >> d)).count_ones();
                forced <= 30 - 4 * d.min(7) as u32
            }) {
                let mass = (occupied.count_ones() + doubled.count_ones()) as usize;
                let masks = (occupied, doubled);
                if masks
                    <= (
                        reflect(occupied, WIDTH as u32),
                        reflect(doubled, WIDTH as u32),
                    )
                {
                    reflection_count[mass] += 1;
                }
                if occupied & 1 == 1 && masks <= (reflect(occupied, span), reflect(doubled, span)) {
                    compact_count[mass] += 1;
                    if lifts(occupied, doubled).next().is_some() {
                        liftable_count[mass] += 1;
                    } else if mass >= 8 {
                        println!("unliftable mass={mass} occupied={occupied} doubled={doubled}");
                    }
                }
            }
            if doubled == 0 {
                break;
            }
            doubled = (doubled - 1) & occupied;
        }
    }
    let expected_reflections = [
        45_495, 77_705, 111_301, 128_997, 117_141, 79_120, 37_502, 11_076, 1_612,
    ];
    assert_eq!(reflection_count[8..=16], expected_reflections);
    assert!(reflection_count[17..].iter().all(|&count| count == 0));
    for mass in 8..=16 {
        println!(
            "mass={mass} reflections={} compact={} liftable={}",
            reflection_count[mass], compact_count[mass], liftable_count[mass]
        );
    }
}

fn verify_mass_eleven_pairs() {
    let mut search = Search {
        target: [11, 8],
        require_lift: true,
        census: Some(Vec::new()),
        ..Search::default()
    };
    search.visit(0, 0, [0; 2], &mut Window::default(), &mut Window::default());
    let pairs = search.census.take().unwrap();
    let mut compact = Vec::new();
    for (first, second) in &pairs {
        let (occupied, doubled) = first.masks();
        let span = u32::BITS - occupied.leading_zeros();
        let reflected = (
            occupied.reverse_bits() >> (32 - span),
            doubled.reverse_bits() >> (32 - span),
        );
        if occupied & 1 != 0 && second.at(0) != 0 && (occupied, doubled) <= reflected {
            compact.push(((occupied, doubled), second.masks()));
        }
    }
    compact.sort_unstable();
    assert_eq!(
        compact,
        [
            ((2047, 0), (10243, 10243)),
            ((2047, 0), (12293, 12293)),
            ((3071, 0), (12293, 12293)),
            ((3071, 0), (12297, 12297)),
            ((3071, 0), (12301, 12289)),
            ((6139, 0), (12293, 12293))
        ]
    );
    println!(
        "masses=[11, 8] complete={} lifted={} compact={compact:?}",
        search.checked,
        pairs.len()
    );
}

fn main() {
    if std::env::args().nth(1).as_deref() == Some("--mass-eleven-pairs") {
        verify_mass_eleven_pairs();
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("--anchor-census") {
        anchor_census();
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("--lifted") {
        verify_lifted_caps();
        return;
    }
    let excluded_masses = [
        [10, 10],
        [11, 9],
        [14, 7],
        [12, 8],
        [16, 6],
        [13, 7],
        [15, 6],
        [10, 9],
        [9, 9],
    ];
    let compatible_masses = [
        [8, 8],
        [11, 8],
        [14, 6],
        [12, 7],
        [16, 5],
        [13, 6],
        [15, 5],
        [10, 8],
        [9, 8],
    ];
    for larger in 1..=16 {
        for smaller in 1..=larger {
            if (89..=102).contains(&(larger * smaller)) {
                assert!(excluded_masses.contains(&[larger, smaller]));
            }
        }
    }
    for (targets, expect_witness) in [
        (&excluded_masses[..], false),
        (&compatible_masses[..], true),
    ] {
        for &target in targets {
            let mut search = Search {
                target,
                ..Search::default()
            };
            search.visit(0, 0, [0; 2], &mut Window::default(), &mut Window::default());
            assert_eq!(
                search.witness.is_some(),
                expect_witness,
                "masses {target:?}"
            );
            println!(
                "masses={target:?} endpoint_pairs_checked={} first_compatible={:?}",
                search.checked,
                search.witness.map(|(a, b)| (a.masks(), b.masks()))
            );
        }
    }
}
