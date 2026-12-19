"""Exact latitude floors with an additional bottom-direction cofactor."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import isqrt, prod
from pathlib import Path
import json

TRIAL = F(7167, 500)
A = 3 - TRIAL / 5
S = F(5427, 20000)
H = 1 - A - S
B = F(50, 3) * A**2
GAMMA = F(25, 24)
D = F(1, 20)
R_MAX = F(13, 25)
SPREAD_MAX = F(19, 1600)
N_PLUS = 25 * F(99, 100) * S / 8
E4_EXTRA = (1 + (2-D)*S) / 5
C_PRE = S * (2 + 1 / (9 * (3 + F(9, 20))))
SCALE = 10**12
PARTS = 32
RESIDUAL = (F(61, 200), F(89, 250), F(0), F(9, 2500), F(13, 25), F(18, 25))
OLD_BOX = (F(333, 1000), F(353, 1000), F(0), F(1, 2500), F(23, 50), F(53, 100))
R256_POINT = (F(33, 100), F(1, 1000), F(3, 5))


def lo(value):
    assert value >= 0
    return F(isqrt(value.numerator * SCALE**2 // value.denominator), SCALE)


def hi(value):
    lower = lo(value)
    return lower if lower**2 == value else lower + F(1, SCALE)


def rho(y):
    return F(5, 9) / (3 + F(7, 40) + (B - GAMMA*y*y) / F(21, 20))


def lower_integer(value):
    return value * SCALE // 1


def upper_integer(value):
    return -lower_integer(-value)


def singleton(point):
    return tuple(endpoint for x in point for endpoint in (x, x))


def contains(cell, point):
    return all(cell[2*i] <= x <= cell[2*i+1] for i, x in enumerate(point))


def in_residual(point):
    y, f, q = point
    yl, yu, _, fu, ql, qu = RESIDUAL
    return yl < y < yu and 0 <= f < fu and ql < q < qu and not contains(OLD_BOX, point)


def norm_floor(cell, *, axis=True):
    yl, yu, fl, fu, ql, qu = cell
    assert contains(RESIDUAL, cell[::2]) and contains(RESIDUAL, cell[1::2])
    wl, wu = H - yu - fu, H - yl - fl
    m = min(S, wl)
    rho_l, rho_u = rho(yl), rho(yu)
    assert 0 < rho_l <= rho_u
    # A lower floor on the R256 scalar plus first-order surplus.
    t = F(1, 8) + S + H - yl + 5*fu/4
    retained = 25*F(99, 100)*max(S, wl)/8
    surplus = retained/t - 1
    assert F(1, 8) + 2*S + D + 9*fu/4 < N_PLUS
    assert m > S*D and surplus > 0
    assert 9*fu/4 < F(88237, 640000)
    vertex = min(yu, max(yl, S/GAMMA))
    scalar = GAMMA*vertex**2 - B + 2*S*(H-vertex) + 2*fl*wl
    scalar += rho_l * (S*(H-yu)/5 + E4_EXTRA*fl*wl + S*wl + m*(wl+S+surplus*ql)/2)
    r_hi = min(R_MAX, (B - GAMMA*yl**2)/C_PRE)
    young_loss = 99*9*S*fu/(32*(1-D))
    cd = 2*(1-r_hi+fl-D) - rho_u*(S/2 + young_loss
                                     + qu*(S*surplus+15*m*retained/(16*t*t))/2)
    cz = 2*(S+fl) + rho_l*(S/5+E4_EXTRA*fl) - rho_u*qu*m*retained/(2*t*t)
    cs = F(5, 6) - rho_u*S/(5*yl)
    assert min(cd, cz, cs) > 0

    # The same trace bound controls the kernel and bottom direction.
    x = 2-A-yu-fu
    spread_slope = F(2, 5)/yl
    assert 1 <= x-spread_slope*SPREAD_MAX <= x < 2
    k = hi(fu)
    inv = hi(1/m)
    linear_trace = hi((1-wl)/wl)/S
    top_trace = hi(F(2))*(1/S-1)
    z_trace = hi(5*yu/4)/S
    t_kernel = linear_trace*max(abs(S-wl), abs(S-wu))
    t_axis = t_kernel+k*hi(qu)/S
    sigma = hi(F(3, 5))
    theta = k*(inv+sigma*t_kernel)
    b_l, b_u = ql/(1-fl), qu/(1-fu)
    shift_l, shift_u = fl*b_l, fu*b_u
    assert 0 < b_l <= b_u < 1 and fu+qu < 1

    p_min = S*wl
    weight_k, weight_e = 3*rho_l*p_min, rho_l*p_min/2
    end = 2*(1-b_l)
    xs = x-spread_slope*SPREAD_MAX
    trace_complement = hi(((3-xs)**2+1+(2-xs)**2)/12)
    floors = []
    for i in range(PARTS):
        left, right = end*F(i, PARTS), end*F(i+1, PARTS)
        gain = min(1, left+2*shift_l)
        h3 = (x*x + (x-1)**2 + (2*x-1)*gain)/12
        c3 = ((3-x)**2 + (2-x)**2 + (2*x-5)*gain)/12
        assert 0 < h3 and 0 < c3 and theta <= 1 and theta**2*h3 <= c3
        kernel = max(0, lo(h3)-theta*hi(c3))
        # Convexity of the signal root gives its tangent at x. The complement
        # root has slope at most 5/12 throughout the interval.
        kernel_slope = (hi((4*x-2+2*gain)**2/(576*h3))+theta*F(5, 12))*spread_slope
        kernel_trace_factor = k*sigma*trace_complement

        # The disk keeps the denominator 1-q on the bottom monomial.
        s_axis = right
        signal = lo((1-b_u)*max(0, 1-b_u-s_axis))
        cancellation = hi(qu)*(s_axis/2+shift_u)
        disk = max(0, signal-cancellation)/(1-ql)
        complement = min(1, b_u+s_axis/2)
        bottom = max(0, disk-k*(inv*complement+t_axis)) if axis else F(0)
        tangent_k, tangent_e = 2*weight_k*kernel, 2*weight_e*bottom
        trace_loss = tangent_k*kernel_trace_factor + tangent_e*k
        d_credit = cd - trace_loss*linear_trace
        z_credit = cz - trace_loss*linear_trace
        spread_credit = cs - tangent_k*kernel_slope
        assert min(d_credit, z_credit, spread_credit) > 0
        floors.append(scalar + weight_k*kernel**2 + weight_e*bottom**2
                      - (trace_loss*top_trace)**2/(4*d_credit)
                      - (trace_loss*z_trace)**2/(4*z_credit))
    return min(floors)


def volume(cell):
    return prod(cell[i+1]-cell[i] for i in (0, 2, 4))


def closed_cover():
    pending = [(RESIDUAL, 0)]
    leaves = []
    while pending:
        cell, depth = pending.pop()
        floor = norm_floor(cell)
        if floor > F(1, SCALE):
            leaves.append((cell, floor, depth))
            continue
        assert depth < 18, (cell, str(floor))
        widths = (cell[1]-cell[0], hi(cell[3])-lo(cell[2]), (cell[5]-cell[4])/5)
        i = 2*max(range(3), key=widths.__getitem__)
        left, right = cell[i:i+2]
        mid = ((lo(left)+lo(right))/2)**2 if i == 2 else (left+right)/2
        assert left < mid < right
        children = cell[:i+1]+(mid,)+cell[i+2:], cell[:i]+(mid,)+cell[i+1:]
        assert sum(map(volume, children)) == volume(cell)
        pending.extend((child, depth+1) for child in reversed(children))
    assert sum(volume(cell) for cell, _, _ in leaves) == volume(RESIDUAL)
    return leaves


EVIDENCE = Path(__file__).resolve().parents[3]
R256 = "sshx-r256-sharp-model-checks.hp2FlOxq"
R255 = "sshx-r255-stronger-certificates.6bSEFjq2"
R253 = "sshx-r253-experiment-refinement.5WdyR1D9"
R252 = "sshx-r252-proof-and-admission.8lm92RUs"
INPUTS = {
    f"{R256}/raw14334-extend-crossover-certificate/scratch/proof.md":
        "84d6de2e8e96da9d7e78880c96cb4208968cea7d9d27322899a380be52942e49",
    f"{R256}/raw14334-extend-crossover-certificate/scratch/verify.py":
        "508fc873033b0f61e9b0b991e1f3cf6f2bed9c9054be6a862b343e036f83ec95",
    f"{R256}/raw14334-extend-crossover-certificate/scratch/exact.json":
        "45c10bb19fc10225e10faf6acba8872a96a1e68e66b0719cb7cd1f39fb2ffb09",
    f"{R256}/raw14334-rigor-independent/scratch/audit.md":
        "cb5d24b494c7d32b20bdbd0c7c265bf16b077f81dd0e004382c36fdc25611951",
    f"{R256}/raw14334-rigor-independent/scratch/exact.json":
        "a036990e0f399a56f894ec1a9e2fd8c238dfbbac568a0e6c818582788b82b037",
    f"{R255}/raw3441-exact-candidate-audit/scratch/residual-gram-crossing-14335.md":
        "190880598bacc2290415d648b2607e1ad28528884b44a5a59f0178a84313006c",
    f"{R255}/raw3441-exact-candidate-audit/scratch/verify_residual_gram_crossing_14335.py":
        "b867e1fd032063ad83f0944dd49fc6f049f36beedcf56a240f90fdfafe9a2fd1",
    f"{R255}/raw14334-coupled-frontier/scratch/verify.py":
        "b50982e817e9876764b83448fee803f302f110aa4fa52ac1b9f03866307d551f",
    f"{R253}/raw14335-global-coupled-cover/scratch/proof.md":
        "52913898cae77759dbd56238f4039c6438a578125d7d5f0d16d7bbef650a4177",
    f"{R253}/raw14335-global-coupled-cover/scratch/verify.py":
        "f4326d2849e8f31f1f04390fcbfe6303d593ec007039af03e552dca5204a1d84",
    f"{R252}/raw3437-exact-candidate-proof-audit/scratch/hosted-complementary-haar.md":
        "787feb9b6034e0c399fda8e7809966ffa6b81d7caf2a556e42b8532c2a343a39",
    f"{R252}/raw3437-exact-candidate-proof-audit/scratch/hosted-residual-cofactor-crossing.md":
        "d6528dea8bf1de6e381ca2171b8fe3ce7f5165fb88fbea7286fea236193823e4",
}


def main():
    assert __debug__
    for name, checksum in INPUTS.items():
        assert sha256((EVIDENCE / name).read_bytes()).hexdigest() == checksum
    prior = json.loads((EVIDENCE / R256 / "raw14334-extend-crossover-certificate/scratch/exact.json").read_bytes())
    audit = json.loads((EVIDENCE / R256 / "raw14334-rigor-independent/scratch/exact.json").read_bytes())
    assert all((F(data["trial"]), F(data["crossing"])) == (TRIAL, S) for data in (prior, audit))
    domain = prior["remaining_relative_domain"]
    assert tuple(map(F, domain["y_open"]+domain["f_left_closed_right_open"]+domain["q_open"])) == RESIDUAL
    assert tuple(map(F, domain["exclude_closed_box_y_f_q"])) == OLD_BOX
    slacks = domain["slack_condition"]
    assert tuple(map(F, slacks["coefficients"])) == (1, F(1, 2), F(4, 5))
    assert F(slacks["necessary_strict_upper"])/(F(4, 5)) == SPREAD_MAX
    old_point = prior["evaluator_witness"]
    assert in_residual(R256_POINT) and tuple(map(F, old_point["point_y_f_q"])) == R256_POINT
    assert all(F(value) < 0 for value in old_point["floors_rounded_up_1e12"].values())
    cell = singleton(R256_POINT)
    without = norm_floor(cell, axis=False)
    with_axis = norm_floor(cell)
    assert without < 0 < with_axis

    leaves = closed_cover()
    worst, floor, _ = min(leaves, key=lambda leaf: leaf[1])
    rows = [[*map(str, cell), lower_integer(bound), depth] for cell, bound, depth in leaves]
    assert len(rows) == len({tuple(row[:6]) for row in rows})
    print(json.dumps({
        "trial": TRIAL,
        "final_crossing": S,
        "A_B_h": [A, B, H],
        "source_commits": {
            "experiments_pr_3441_candidate_head": "0fde22d4a2ab229ecc474561b809d091e1ff2648",
            "experiments_pr_3437_candidate_head": "c9880d558fa71f884a93e18ffe636a86c3eb9856",
            "experiments_pr_3437_landed_reference": "5d026e0cd788388b4a101a2229cf5d1024ff18d8",
        },
        "evidence_root": str(EVIDENCE),
        "input_sha256": INPUTS,
        "r256_reference_guards": prior["reference_checks"],
        "inherited_slack_condition": slacks,
        "prior_independent_audit_scope": {
            "r255_closed_leaves": sum(row["closed_leaves"] for row in audit["independent_closed_covers"]),
            "point_exclusions": audit["scalar_points_outside_union"],
            "zero_f_all_slacks": audit["zero_f_point_all_slacks"],
        },
        "new_cover": {
            "closed_root_y_f_q": RESIDUAL,
            "upper_Delta_in_cover": SPREAD_MAX,
            "delta_and_z": "All inherited admissible values",
            "closed_leaves": len(leaves),
            "closed_deficit_slices_per_leaf": PARTS,
            "maximum_bisection_depth": max(depth for _, _, depth in leaves),
            "exact_volume": volume(RESIDUAL),
            "worst_closed_leaf_y_f_q": worst,
            "minimum_floor_down_1e12": lower_integer(floor),
            "leaf_table_sha256": sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest(),
        },
        "r256_witness": {
            **old_point,
            "kernel_only_floor_up_1e12": upper_integer(without),
            "new_floor_down_1e12": lower_integer(with_axis),
            "new_scope": "The full inherited slack range at this singleton is excluded.",
        },
        "remaining_admissible_crossing_region_with_r256": [],
        "remaining_witness": None,
    }, indent=2, default=str, allow_nan=False))


if __name__ == "__main__":
    main()
