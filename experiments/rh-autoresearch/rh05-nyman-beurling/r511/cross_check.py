"""Compare independently acquired full source and physical residual enclosures."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path
from flint import arb, ctx

sys.set_int_max_str_digits(100000)
ctx.prec = 20000
HERE = Path(__file__).resolve().parent
COUNT = 0


def check(value):
    global COUNT
    assert value
    COUNT += 1


def read(name):
    return json.loads((HERE/name).read_text())


owner,review = read('input.json'),read('review/input.json')
for key in ('A','S','a_num','a_den','y_num','y_den','chart_P',
            'chart_Pprev','chart_q','chart_r','chart_integer','s_num','s_den'):
    check(int(owner[key]) == int(review[key]))
smooth,parent = read('smooth.json'),read('review/parent.json')
check(smooth['smooth_floor_places'] == parent['smooth_floor_places'])
check(smooth['smooth_floor'] == parent['smooth_floor'])
check(arb(smooth['Csm']).overlaps(arb(parent['Csm'])))
for a,b in zip(smooth['Green_error_components'],parent['smooth_error_parts'],strict=True):
    check(arb(a).overlaps(arb(b)))
source,other = read('source448.json'),read('review/source448.json')
for s,name in ((source,'input.json'),(other,'review/input.json')):
    check(s['input_sha256'] == hashlib.sha256((HERE/name).read_bytes()).hexdigest())
check(source['K_bits'] == 239 and other['cut_bits'] == 240)
check(source['nodes'] == other['nodes'] == 9889)
check(source['levels'] == other['levels'] == 131)


def complete(data,finite_key,errors_key):
    parts = data[errors_key]
    check(len(parts) == 4)
    radius = max(arb(data['analytic_radius']).upper(),
        sum((arb(v).upper() for v in parts.values()),arb(0)).upper())
    finite = arb(data[finite_key])
    check(finite.rad() >= arb(data['arithmetic_radius']).upper())
    return finite+arb(0,radius)


J1 = complete(source,'approximation','error_components')
J2 = complete(other,'finite_approx','debits')
check(J1.overlaps(J2))
signed,rsigned = read('signed.json'),read('review/signed.json')
check(signed['source_sha256'] == hashlib.sha256((HERE/'source448.json').read_bytes()).hexdigest())
places,idx = smooth['smooth_floor_places'],int(smooth['smooth_floor'])
scaleC = arb(10)**places
certified_smooth = arb(2*idx+1)/(2*scaleC)+arb(0,(1/(2*scaleC)).upper())
physical_debit = max(arb(smooth['complete_Green_error']).upper(),
    sum((arb(v).upper() for v in smooth['Green_error_components']),arb(0)).upper())
F1,F2 = [certified_smooth-J+arb(0,physical_debit) for J in (J1,J2)]
check(arb(signed['F']).contains(F1))
check(arb(rsigned['conditional_F']).contains(F2))
check(F1.overlaps(F2))
check((F1 > 0 and F2 > 0) or (F1 < 0 and F2 < 0))
w = arb(signed['cubic_window'])
check(F1 > 0 or F1 < -w)
check(F2 > 0 or F2 < -w)
W = arb.pi()**2/24
anchor = Fraction(int(owner['s_num']),int(owner['s_den']))
qc = int(owner['chart_q'])+int(owner['chart_r'])*anchor
Qc = arb(qc.numerator)/qc.denominator
check(Fraction(int(owner['S'])) == anchor.denominator*qc)
E1,E2 = Qc**3*F1,Qc**3*F2
check(E1.overlaps(arb(signed['E'])))
check(E2.overlaps(arb(rsigned['conditional_E'])))
check(E1.overlaps(E2))
check(abs(E1) > W and abs(E2) > W)
check(signed['root_segment_strip_excludes_straddling'])
check(rsigned['root_segment_strip_excluded'])
for data in (signed,rsigned):
    check(not data['uniqueness_claimed'])
    check(not data['same_side_pairs_excluded'])
    check(not data['Lean_verification_claimed'])
# A short common outward decimal enclosure for the public mathematical note.
scale = arb(10)**140
low = int((min(F1.lower(),F2.lower())*scale).floor().unique_fmpz())
high = int((max(F1.upper(),F2.upper())*scale).ceil().unique_fmpz())
lo,hi = arb(low)/scale,arb(high)/scale
for residual in (F1,F2):
    check(lo < residual < hi)
    check(arb('9.42589562686172935e-102') < residual < arb('9.42589562686172936e-102'))
transport = read('../r510/transport_cell.json')
transport_debit = sum((arb(transport[key]).upper() for key in
    ('source_transport_debit','smooth_linearization_debit','green_majorant')),arb(0)).upper()
check(transport_debit < arb('2.653e-2628'))
displacements = [J-certified_smooth+arb(0,transport_debit) for J in (J1,J2)]
for displacement in displacements:
    check(displacement < 0)
    check(displacement > arb('-9.42589562686172936e-102'))
output = {'scope':'finite directed arithmetic; no Lean/kernel verification',
    'assertions':COUNT,'all_13_exact_inputs_agree':True,
    '4037_place_smooth_floor_sha256':hashlib.sha256(smooth['smooth_floor'].encode()).hexdigest(),
    'complete_source_intervals_overlap':True,'complete_residual_intervals_overlap':True,
    'common_outward_F':[lo.str(100),hi.str(100)],
    'common_F_integer_numerators':[str(low),str(high)],'common_F_decimal_denominator_power':140,
    'root_segment_strip_excludes_straddling':True,
    'full_original_transport_debit':transport_debit.str(60),
    'all_return_scaled_physical_displacement':[v.str(100) for v in displacements],
    'all_remaining_returns_left_of_new_mediant_given_original_suppliers':True,
    'uniqueness_claimed':False}
(HERE/'cross_check.json').write_text(json.dumps(output,indent=2)+'\n')
print(json.dumps(output),flush=True)
