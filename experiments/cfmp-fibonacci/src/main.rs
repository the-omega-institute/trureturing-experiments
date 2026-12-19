mod algebra;
mod covers;
mod policy;
mod words;
use serde_json::json;
fn main() {
    let report = json!({"primitive":algebra::primitive(),"observation":algebra::observation(),
        "words":words::check(),"covers":covers::check(),
        "status":"Exact finite supplements; written general proofs, no new formal certification."});
    println!("{}", serde_json::to_string_pretty(&report).unwrap());
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn historical_reports() {
        assert_eq!(
            algebra::primitive(),
            json!({"enumerated_kernel_states":29640,"exact_decoder_checks":3920,
            "modular_kernel_cases":180,"primitive_pairs":3920,"ramified_pairs":636})
        );
        assert_eq!(algebra::observation()["moduli"], 79);
        assert_eq!(
            words::check(),
            json!({"fricke_grid_tests":3375,"word_tests":1365})
        );
        let covers = covers::check();
        assert_eq!(covers["families"][2]["link"], json!([4, 750, 500]));
        assert_eq!(covers["actual_packet_checks"], 15);
    }
    #[test]
    fn both_factors_are_needed_for_ramification() {
        for (norm, modulus, size) in [(15, 25, 5), (14, 25, 1), (15, 24, 1), (14, 24, 1)] {
            assert_eq!(policy::kernel_size(norm, modulus), size);
        }
    }
}
