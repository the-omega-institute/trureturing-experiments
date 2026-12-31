// Exact finite leakage check for the primitive order-11 band of binary words.
const SCALE: i64 = 1_000_000_000;
const COS_UPPER: [i64; 6] = [SCALE, 841_253_533, 415_415_014, -142_314_838,
                             -654_860_733, -959_492_973];

fn main() {
    let mut nonconstant = 0;
    let mut largest = 0;
    for code in 1..(1_u32 << 20) {
        // Subtract a minimum and rotate that zero to index zero.
        let mut counts = [0_i64; 11];
        for (i, count) in counts.iter_mut().skip(1).enumerate() {
            *count = i64::from((code >> (2 * i)) & 3);
        }
        let sum: i64 = counts.iter().sum();
        let square_sum: i64 = counts.iter().map(|&n| n * n).sum();
        let primitive = 11 * square_sum - sum * sum;
        assert!(primitive > 0);
        let mut selected_upper = square_sum * SCALE;
        for i in 1..11 {
            for j in (i + 1)..11 {
                let distance = j - i;
                selected_upper += 2 * counts[i] * counts[j] * COS_UPPER[distance.min(11-distance)];
            }
        }
        // Conversion from the pair energy 2|A|² to a fraction of all primitive energy.
        let paired = 2 * selected_upper;
        assert!(paired >= 0);
        assert!(51 * paired <= 50 * SCALE * primitive);
        largest = largest.max((10000 * paired + SCALE * primitive - 1) / (SCALE * primitive));
        nonconstant += 1;
    }
    assert_eq!(nonconstant, 4_u32.pow(10) - 1);
    println!("{nonconstant} nonconstant residue vectors; selected fraction <= {largest}/10000");
    println!("Complementary primitive energy is at least 1/50 of selected energy.");
}
