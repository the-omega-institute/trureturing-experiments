from fractions import Fraction


max_root_deficit = Fraction(1, 4)
max_total_deficit = max_root_deficit - max_root_deficit**2
max_reference_defect = max_total_deficit / 3
max_symmetric_factor = max_reference_defect / (1 - max_reference_defect)
assert max_total_deficit == Fraction(3, 16)
assert max_reference_defect == Fraction(1, 16)
assert max_symmetric_factor == Fraction(1, 15)

max_covariance_defect = max_total_deficit - max_reference_defect + max_root_deficit
max_border_defect = max_covariance_defect / (1 - max_symmetric_factor)
polar_floor = Fraction(77, 100)
assert max_covariance_defect == Fraction(3, 8)
assert max_border_defect == Fraction(45, 112)
assert polar_floor**2 < 1 - max_border_defect

fifth_upper = 6 - (1 + polar_floor)**2 + max_symmetric_factor
assert fifth_upper < 3
assert sum((5, 4, 4, 4, 2)) == 19
print(f"middle-range challenger forces lambda_5 < {fifth_upper} < 3")
print("octonion witness top-five sum: 19")
