"""Verify a strict inlet exclusion and a bracketed auxiliary sign change."""
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

import transfer as m

record = json.loads(Path(sys.argv[1]).read_text())
gradient = [m.I(*ends) for ends in record["covector_inlet_integer_intervals"]]
_, *comparator = [m.I(*ends) for ends in record["comparator_suffix_inlet_box"]]
_, *full_inlet = [m.I(*ends) for ends in record["box_at_suffix_inlet"]]
p_min = Q(1, 125)
full_inlet[0] = full_inlet[0].meet(m.enclosure((p_min, Q(1, 16))))
product = m.add(g * (v - p) for g, v, p in zip(gradient, full_inlet, comparator, strict=True))
scaled_denominator = record["covector_denom"]
log_upper = Q(product.hi, scaled_denominator)
assert log_upper < 0
p_gradient = gradient[0]
assert p_gradient.hi < 0
lower, upper = map(Q, record["pure_inlet_minus_comparator_log_score"])
root_lower = lower * scaled_denominator / (-p_gradient.lo)
root_upper = upper * scaled_denominator / (-p_gradient.hi)
assert Q(11, 5000) < root_lower <= root_upper < Q(19, 2000)
print(json.dumps({
    "all_weak_hits_suffix_inlet_p_strict_upper": str(p_min),
    "excluded_region_matched_log_gain_upper": str(log_upper),
    "auxiliary_unique_zero_in_p_on_t_h_zero": ["11/5000", "19/2000"],
}, indent=2))
