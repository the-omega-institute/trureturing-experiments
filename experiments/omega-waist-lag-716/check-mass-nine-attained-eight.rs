mod bounds {
    include!("attained-seven-cover.rs");

    pub fn check(positive: u64, double: u64, expected_count: Option<usize>) {
        let anchor = Word { positive, double };
        let mass = anchor.mass();
        assert!(matches!(mass, 9 | 10) && double & !positive == 0 && valid(anchor, WIDTH, mass));
        let anchor_lifts = local_lifts(anchor, WIDTH);
        // Every separated window has mass at most eight, since the folded
        // cross test excludes separated mass-nine windows.
        let candidates: Vec<_> = (0..3_u32.pow(WIDTH as u32))
            .map(|code| Word::from_ternary(code, WIDTH))
            .filter(|&word| {
                (1..=8).contains(&word.mass())
                    && valid(word, WIDTH, mass)
                    && far_compatible(anchor, word)
            })
            .map(|word| (word, local_lifts(word, WIDTH)))
            .collect();
        let mut count = 0;
        let mut maximum = 0;
        for (second, second_lifts) in candidates.iter().filter(|(word, _)| word.mass() == 8) {
            let mut pairs = Vec::new();
            for &first_lift in &anchor_lifts {
                for &second_lift in second_lifts {
                    if compatible_lifts(first_lift, second_lift) {
                        pairs.push((first_lift, second_lift));
                    }
                }
            }
            if pairs.is_empty() {
                continue;
            }
            let third_cap = candidates
                .iter()
                .filter(|(third, lifts)| {
                    far_compatible(*second, *third) && compatible_with_both(&pairs, lifts)
                })
                .map(|(word, _)| word.mass())
                .max()
                .unwrap_or(1);
            let short_used = minimum_internal_overlaps(&pairs);
            let base = third_cap as i32;
            let global = mass as i32;
            let long =
                middle_two_block_bound(anchor, *second, global, third_cap, base, 0, &short_used, false)
                    .0;
            let short =
                short_two_block_bound(anchor, *second, (global, global), third_cap, base, 0, &short_used, false, false).0;
            println!(
                "first={positive},{double} second={},{} cap={third_cap} long={long} short={short}",
                second.positive, second.double
            );
            maximum = maximum.max(long).max(short);
            count += 1;
        }
        if let Some(expected_count) = expected_count {
            assert_eq!(count, expected_count);
        }
        assert!(maximum < REQUIRED as i32);
        println!("first={positive},{double} pairs={count} maximum={maximum} survivors=0");
    }
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    match args.as_slice() {
        [] => {
            bounds::check(1019, 0, Some(13));
            bounds::check(1279, 0, Some(6));
            bounds::check(341, 85, Some(4));
        }
        [positive, double] => bounds::check(
            positive.parse().expect("integer occupied mask"),
            double.parse().expect("integer doubled mask"),
            None,
        ),
        [positive, double, expected_count] => bounds::check(
            positive.parse().expect("integer occupied mask"),
            double.parse().expect("integer doubled mask"),
            Some(expected_count.parse().expect("integer second-word count")),
        ),
        _ => panic!("expected no arguments or two masks and an optional second-word count"),
    }
}
