"""Compare certified real-read and cutoff-weighted costs in the direct log metric."""

from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ctx.prec = 160
root = Path(__file__).resolve().parent
geometry = run_path(str(root/'native-seam-hopf-log-axial-optimum.py'), run_name='__main__')
schedule_path = root/'native-seam-gaussian-carrier-schedule.py'
if not schedule_path.is_file():
    schedule_path = root.parent/'native-prime-tail-readout'/'native-seam-gaussian-carrier-schedule.py'
schedule = run_path(str(schedule_path))
chi, rho = geometry['chi'], geometry['exact_rho']
b = chi.acos()
T = ((1+chi)/(1-chi)).sqrt()
L = geometry['coefficient']
assert arb('.30662') < L < arb('.30663')
assert arb('.255') < L < arb('.329')
assert geometry['upper_coefficient'] < arb('.329')
# The first-slab adaptive construction is valid when the budget obeys
# delta <= .00033 and delta < eps*cot(b/2 + delta/.039).
lam = arb('.039')
assert arb('2.5') < T
assert arb('2.5')*arb('1e-5') < arb('.00033')
assert 1/(b/2+arb('2.5')*arb('1e-5')/lam).tan() > arb('2.5')
# The full-buffer four-read construction independently attains 1.3 eps.
# The direct three-read optimum is between .255 eps and .329 eps, while
# every four-read optimum is <= G(eps) <= T eps.
assert arb('1.3')/arb('.329') > arb('3.95')
assert T/arb('.255') < arb('10')
# The integer ceiling correction is negligible away from the shared floor.
z0 = arb(10**8)
ratio_lower = arb('1.3')/arb('.329')*(1-1/z0)
ratio_upper = T/arb('.255')+1/z0
assert ratio_upper < arb('63.4')
# A carrier ratio below 63.4 increases the hybrid schedule by at most
# one gap pair. Three acquisitions then use fewer real queries.
assert 3*(11+2) < 4*11
weighted_ratio = arb(3)/4*ratio_lower/(1+arb('.0634')/11)
assert weighted_ratio > arb('2.94')
limiting_ratio = arb(3)/4*T/L
assert arb('6.18') < limiting_ratio < arb('6.19')
print('Direct-log three-read collision coefficient:', L)
print('Four-read collision coefficient:', T)
print('Guarantee delta=2.5 epsilon for epsilon <= 0.00001.')
print('Cutoff-weighted three/four ratio lower bound away from floor:', weighted_ratio)
print('Limit of certified three/four cutoff-weighted and zero-count ratios:', limiting_ratio)
