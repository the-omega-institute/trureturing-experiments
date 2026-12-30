fn multiply(mut left: usize, mut right: usize, field_size: usize, modulus: usize) -> usize {
    let mut product = 0;
    while right != 0 {
        if right & 1 != 0 {
            product ^= left;
        }
        right >>= 1;
        left <<= 1;
        if left & field_size != 0 {
            left ^= modulus;
        }
    }
    product
}

fn trace(mut value: usize, dimension: usize, field_size: usize, modulus: usize) -> usize {
    let mut sum = 0;
    for _ in 0..dimension {
        sum ^= value;
        value = multiply(value, value, field_size, modulus);
    }
    assert!(sum <= 1);
    sum
}

fn check_trace_support(dimension: usize, modulus: usize) {
    let field_size = 1 << dimension;
    let order = field_size - 1;
    let mut powers = Vec::with_capacity(order);
    let mut seen = vec![false; field_size];
    let mut element = 1;
    for _ in 0..order {
        assert_ne!(element, 0);
        assert!(!seen[element], "polynomial generator repeats early");
        seen[element] = true;
        powers.push(element);
        element = multiply(element, 2, field_size, modulus);
    }
    assert_eq!(element, 1);

    let sites: Vec<_> = (0..order)
        .filter(|&site| trace(powers[site], dimension, field_size, modulus) == 1)
        .collect();
    assert_eq!(sites.len(), field_size / 2);
    let mut coordinates = vec![0u128; order];
    let mut marked = 0u128;
    for (index, &site) in sites.iter().enumerate() {
        let bit = 1u128 << index;
        coordinates[site] = bit;
        let product = multiply(2, powers[site], field_size, modulus);
        if trace(product, dimension, field_size, modulus) == 1 {
            marked |= bit;
        }
    }
    assert_eq!(marked.count_ones() as usize, sites.len() / 2);

    // Offsets outside the odd subgroup have no supported triple.
    let mut pivots = vec![0u128; sites.len()];
    let mut rank = 0;
    let mut marked_count = 0;
    for a in 0..order {
        for b in 0..order {
            let mut row = 0u128;
            let mut count = 0;
            for &first in &sites {
                let second = coordinates[(first + a) % order];
                let third = coordinates[(first + b) % order];
                if second != 0 && third != 0 {
                    let endpoints = coordinates[first] ^ second;
                    row ^= endpoints;
                    count += u32::from((endpoints & marked).count_ones() == 1);
                }
            }
            assert_eq!((row & marked).count_ones() % 2, count % 2);
            if dimension == 5 && a == 1 {
                match b {
                    0 => assert_eq!(count, 4),
                    3 => assert_eq!(count, 2),
                    _ => {}
                }
            }
            if dimension >= 5 {
                assert_eq!(count % 2, 0, "odd parity at shifts {a}, {b}");
            }
            marked_count = marked_count.max(count);

            while row != 0 {
                let position = row.trailing_zeros() as usize;
                if pivots[position] == 0 {
                    pivots[position] = row;
                    rank += 1;
                    break;
                }
                row ^= pivots[position];
            }
        }
    }
    let variables = dimension - 1;
    let expected = 1 + variables + variables * (variables - 1) / 2;
    assert_eq!(rank, expected);
    assert!(marked_count > 0);
    println!(
        "d={dimension}: period={}, sites={}, rank={rank}, nullity={}, rows={}",
        4 * order,
        sites.len(),
        sites.len() - rank,
        order * order
    );
    if dimension == 5 {
        let crossings: Vec<_> = sites.iter().map(|site| 4 * site).collect();
        let marks: Vec<_> = crossings
            .iter()
            .enumerate()
            .filter_map(|(index, &site)| (marked & (1u128 << index) != 0).then_some(site))
            .collect();
        println!("period 124 crossings: {crossings:?}");
        println!("period 124 marked crossings: {marks:?}");
    }
}

fn main() {
    for (dimension, modulus) in [(4, 0x13), (5, 0x25), (6, 0x43), (7, 0x83), (8, 0x11d)] {
        check_trace_support(dimension, modulus);
    }
}
