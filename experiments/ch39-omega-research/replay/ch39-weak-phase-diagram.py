"""Check the split variation, thresholds and energies with exact rationals."""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import json

MODEL_PIN = "4f26411ee64dd6cc647955e9f1d18a0c9eabb567"
MODEL_INPUTS = {
    "ch39-central-weak-vortex.md":"3821c4356c1647a8c0970d44a4162ddc24c66eab9e2df265cd249c10b9efa2aa",
    "ch39-weak-quartic-selection.md":"3aacecea5f29d5c2cf3da01d22cde0d667dbd8af5a4e374a12e17bdaf2dcfc50",
    "ch39-matched-neutral-yukawa.md":"c3fd71a1c9e69956b3eb1ee149ba915530fc741041381f2df9cc8f579c41778d",
}


def main():
    for name, digest in MODEL_INPUTS.items():
        if sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()!=digest:
            raise ValueError(name)
    # Normalize b and g^2 in independent examples. x=t^2|f|^2 is nonnegative.
    for b in [Q(1),Q(5,2)]:
        for g2 in [Q(1),Q(3,2)]:
            critical = g2/4
            upper = 2*b/g2
            split = 2*b*b/g2
            assert b*b/g2 + critical*upper**2 == split
            for lam in [critical,2*critical,5*critical]:
                lower=b/(2*lam)
                assert lower<=upper
                for v2 in [lower/2, lower, (lower+upper)/2, upper, 2*upper]:
                    for x in [Q(1,7),Q(2,3),Q(1)]:
                        direct=((2*b-2*x)**2+(2*x)**2)/(2*g2)+2*v2*x
                        assert direct - split == 2*(v2-upper)*x+4*x*x/g2
            small_slope = 2*critical*upper
            assert small_slope==b
    return {"source":MODEL_PIN, "b_in_pi_units":3, "boundary_variable":"w=v^2",
            "central_inclusive_upper":"b/(2 lambda_H)",
            "parallel_inclusive_lower":"2 b/g^2", "critical_quartic":"g^2/4",
            "central_energy":"b^2/g^2 + lambda_H w^2", "parallel_energy":"2 b^2/g^2",
            "split_trial_energy_change":"2(w-2b/g^2) t^2 integral|f|^2 + (4/g^2)t^4 integral|f|^4",
            "critical_one_sided_slopes_in_w":["b","0"]}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python with assertions enabled.")
    print(json.dumps(main(),indent=2))
