from fractions import Fraction as Q
from math import isqrt
import json


def require(condition, message):
    if not condition:
        raise ValueError(message)


def atan_partial(inverse, terms):
    return sum((Q((-1)**j, (2*j+1)*inverse**(2*j+1))
                for j in range(terms)), Q())


pi_lo, pi_hi = (4 * (atan_partial(2, terms) + atan_partial(3, terms))
                for terms in (4, 5))
require(3 < pi_lo < pi_hi < Q(22, 7), "directed bounds on pi")
p = 50
require(pi_hi**2 < 45, "q1 energy cap")
e1_lo, e1_hi = p + Q(9, 1000), p + Q(1, 100)
e2_hi = p + Q(1, 25)
require(e1_lo**2 < p*p+1 < e1_hi**2 and p*p+4 < e2_hi**2,
        "auxiliary energy intervals")
require(isqrt(p*p+1)**2 != p*p+1, "irrational carrier")
sigma_lo, sigma_hi = p*(e1_lo-p), p*(e1_hi-p)
require(0 < sigma_lo < sigma_hi < 1, "admissible resonant detuning")

# The reflected j=1 amplitude is minus the transform of q1 squared at 2 E1.
omega_hi = 2*e1_hi
require(pi_hi*(e1_hi-p) < 1, "sine bound at the reflected detuning")
reflected_lo = 4*(e1_lo-p) / (omega_hi*(omega_hi**2-4))
reflected_hi = 8*(e1_hi-p) / (2*p*((2*p)**2-4))
aux1_reflected_lo = 3*reflected_lo**2
aux1_reflected_hi = 3*e1_hi/p*reflected_hi**2
require(aux1_reflected_lo > Q(1, 10**15)
        and aux1_reflected_hi < Q(1, 10**13), "nonzero reflected square")

aux2_resonant_hi = pi_hi/2 * Q(3, 2*p) + Q(4, p)
aux2_reflected_hi = (3 + Q(12, p)) / (2*p)
aux2_hi = 3*e2_hi/p * (aux2_resonant_hi**2 + aux2_reflected_hi**2)
require(aux2_hi < Q(53, 1000), "second auxiliary bound")

# The invariant vacuum sample has only its first channel open.
masses_squared = (1, 2, 3)
s = 5
require(tuple(a for a in masses_squared if 4*a < s) == (1,), "vacuum cut")
require((1-Q(s, 4))**4 * (1-Q(4, s)) == Q(1, 1280), "vacuum cut square")
require(Q(s-1, 2*p) == Q(1, 25) < 1, "nonzero vacuum Fourier weight at s=5")
vacuum_debit = Q(15, 4*p)

# This occupied mass-square-one point has two rational on-shell energies.
k, l = Q(3, 4), Q(9999, 200)
soft_energy, hard_energy = Q(5, 4), Q(10001, 200)
require(soft_energy**2 == k*k+1 and hard_energy**2 == l*l+1,
        "occupied on-shell energies")
require(abs(l-p) < k and 0 < k < 1 < l, "one occupied leg")
channels = {}
for label, eta in (("plus", 1), ("minus", -1)):
    omega = hard_energy + eta*soft_energy
    invariant = omega**2-p*p
    vertex = 1-invariant/4
    channels[label] = dict(omega=str(omega), s=str(invariant), vertex=str(vertex))
require(Q(channels["plus"]["vertex"]) < 0 < Q(channels["minus"]["vertex"]),
        "opposite vertex signs")
require(len({Q(channel["omega"])*sign for channel in channels.values()
             for sign in (1, -1)}) == 4, "four distinct Fourier tests")

# Lower bound for each unsigned occupation in a common integration rectangle.
k_lo, k_hi, d_max = Q(47, 64), Q(49, 64), Q(1, 64)
require(k_lo > Q(1, 2) and d_max < k_lo, "interior rectangle")
require(Q(6, 5)**2 < k_lo*k_lo+1 and k_hi*k_hi+3 < Q(39, 20)**2,
        "soft energy rectangle")
require(d_max+e1_hi-p < Q(1, 20)
        and d_max+Q(3, 2*(p-d_max)) < Q(1, 20),
        "hard energy relative to carrier")
require(8*(k_hi-Q(3, 4)) == Q(1, 8)
        and 1-Q(1, 63) > Q(1, 2), "occupation bump floor")
detuning_lo, detuning_hi = Q(6, 5)-Q(1, 20), Q(39, 20)+Q(1, 20)
require((detuning_lo, detuning_hi) == (Q(23, 20), 2), "sum channel detuning")
require(pi_hi*(detuning_lo-1)/2 < 1 and pi_lo*(detuning_lo-1)/4 > Q(9, 80),
        "cosine lower bound")
require(2/pi_hi*(2*Q(9, 80)/(detuning_hi**2-1))**2 > Q(1, 400),
        "Fourier intensity floor")
require((2*p*detuning_lo/4-3)/p > Q(1, 2), "sum channel vertex floor")
require(Q(39, 20) < 2 and (p-d_max)**2 > 1, "energy and measure floors")
occupation_floor = Q(1, 4)*Q(1, 1024)*Q(1, 8)*Q(1, 4)*Q(1, 400)*(k_hi-k_lo)*2*d_max
require(occupation_floor == Q(1, 53687091200), "occupied component floor")
occupation_cap = 4*16*Q(1, 512)*Q(2, 3)
require(occupation_cap == Q(1, 12), "occupied component cap")

fixture_floor = 3-vacuum_debit-2*occupation_cap
fixture_ceiling = Q(13, 4)
require(fixture_floor == Q(331, 120) > Q(61, 120), "fixture positivity")
require(3*e1_hi/p + aux1_reflected_hi + aux2_hi + 2*occupation_cap < fixture_ceiling,
        "fixture upper enclosure")
print(json.dumps({
    "auxiliary_1_opposite_over_pB_open": ["1/1000000000000000", "1/10000000000000"],
    "auxiliary_1_resonant_over_pB_exact": "3*sqrt(2501)/50",
    "auxiliary_2_over_pB_upper": "53/1000",
    "carrier_exact": "sqrt(2501)",
    "corrected_over_pB_open": [str(fixture_floor), str(fixture_ceiling)],
    "envelope": "q_1",
    "occupation_input": {"mass_squares": list(masses_squared),
                         "weights": [-1, 2, -1],
                         "bump_center": "3/4", "bump_half_width": "1/8",
                         "cap_each": "1/512",
                         "shape": "exp(1-1/(1-x*x)) for |x|<1, else 0"},
    "occupied_channels_at_probe": channels,
    "occupied_probe": {"mass_squared": 1, "k": str(k), "l": str(l)},
    "p": p,
    "sigma_exact": "50*(sqrt(2501)-50)",
    "sigma_open": [str(sigma_lo), str(sigma_hi)],
    "signed_vacuum_cut_at_s5_over_B": "-1/(16*sqrt(5))",
    "signed_vacuum_over_pB": {"lower": str(-vacuum_debit), "strict_upper": "0"},
    "unsigned_each_occupation_over_pB": {"strict_lower": str(occupation_floor),
                                        "upper": str(occupation_cap)},
}, indent=2, sort_keys=True))
