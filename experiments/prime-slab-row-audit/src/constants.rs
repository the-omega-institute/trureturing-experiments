use crate::PRIMES;
use serde_json::{Value, json};

pub fn validate(document: &Value) -> Result<(), &'static str> {
    let keys = [
        "schema_version",
        "kind",
        "primes",
        "rows",
        "triple_order",
        "mask_convention",
        "search_executed",
        "exponent_boxes_generated",
    ];
    let obj = document.as_object().ok_or("input schema mismatch")?;
    if obj.len() != keys.len() || !keys.iter().all(|name| obj.contains_key(*name)) {
        return Err("input schema mismatch");
    }
    if document["schema_version"] != 1
        || document["kind"] != "constant-prime-corner-order-input"
        || document["search_executed"] != false
        || document["exponent_boxes_generated"] != 0
    {
        return Err("input is not a prospective constant certificate");
    }
    if document["primes"] != json!(PRIMES) {
        return Err("fixed prime alphabet mismatch");
    }
    let rows = document["rows"]
        .as_array()
        .filter(|v| v.len() == 56)
        .ok_or("constant row count")?;
    let mut index = 0;
    for (a, &first) in PRIMES.iter().enumerate() {
        for (b, &second) in PRIMES.iter().enumerate().skip(a + 1) {
            for &third in &PRIMES[b + 1..] {
                let primes = [first, second, third];
                let row = &rows[index];
                let keys = ["triple_index", "primes", "sorted_masks", "subset_products"];
                if !row
                    .as_object()
                    .is_some_and(|obj| obj.len() == 4 && keys.iter().all(|k| obj.contains_key(*k)))
                {
                    return Err("constant row schema");
                }
                if row["triple_index"] != index || row["primes"] != json!(primes) {
                    return Err("constant triple order/identity");
                }
                let mut corners: Vec<(u32, u32)> = (0..8)
                    .map(|mask| {
                        let product = primes
                            .iter()
                            .enumerate()
                            .filter(|(i, _)| (mask >> i) & 1 != 0)
                            .map(|(_, v)| *v)
                            .product();
                        (product, mask)
                    })
                    .collect();
                corners.sort_unstable();
                let masks: Vec<_> = corners.iter().map(|c| c.1).collect();
                let products: Vec<_> = corners.iter().map(|c| c.0).collect();
                let declared_masks = row["sorted_masks"]
                    .as_array()
                    .ok_or("constant integer types")?;
                let declared_products = row["subset_products"]
                    .as_array()
                    .ok_or("constant integer types")?;
                if !declared_masks
                    .iter()
                    .chain(declared_products)
                    .all(|v| v.is_number() && (v.is_i64() || v.is_u64()))
                {
                    return Err("constant integer types");
                }
                let mut sorted = declared_masks
                    .iter()
                    .map(|v| v.as_u64().unwrap_or(u64::MAX))
                    .collect::<Vec<_>>();
                sorted.sort_unstable();
                if sorted != (0..8).collect::<Vec<_>>() {
                    return Err("each binary mask must occur once");
                }
                if row["sorted_masks"] != json!(masks) || row["subset_products"] != json!(products)
                {
                    return Err("corner product or ordering mismatch");
                }
                index += 1;
            }
        }
    }
    Ok(())
}
