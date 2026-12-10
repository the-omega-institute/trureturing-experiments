"""Independent symbolic and exact-rational controls for full physical K' modulus.

Supporting checks only. The all-point original Green/source reconstruction is
an uncompiled premise, and no original-root uniqueness is certified.
"""
import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path
import sympy as s

assert sys.version_info >= (3, 12)
OUT = Path(__file__).resolve().parent
COUNT = 0


def check(value):
    global COUNT
    assert value
    COUNT += 1


y, alpha, beta, Y, b, u, v, q, h, a, t = s.symbols(
    'y alpha beta Y b u v q h a t', positive=True)
R = s.Function('R')
U = y + beta
V = y + alpha
L = U * V
z = (alpha - beta) / V
zprime = -(z / V)
check(s.simplify(s.diff(z, y) - zprime) == 0)
check(s.simplify(s.diff(z, y, 2) - 2*z/V**2) == 0)
Rprime = s.diff(R(u), u).subs(u, z)
Rsecond = s.diff(R(u), u, 2).subs(u, z)
claimed = z**2/(b*V)*((1-z)*Rsecond-2*Rprime)
check(s.simplify(s.diff(U*R(z)/b, y, 2)-claimed) == 0)
check(s.simplify(s.diff(L*s.log(U/Y), y, 2)
                 -(2*s.log(U/Y)+2+V/U)) == 0)

# The theta mass is its exact divided-difference primitive.  This control
# needs alpha != beta, as holds for the actual fixed plus parent.
J3 = ((y+beta)**(-2)-(y+alpha)**(-2))/(2*(alpha-beta))
check(s.simplify(4*L*J3 - 2*(1/U+1/V)) == 0)
# Exact full-kernel y derivatives: A'=-2*Phi*J3+3*B, B'=-Phi*J4.
A = s.Function('A')(y)
B = s.Function('B')(y)
phi, j3, j4 = s.symbols('phi j3 j4')
VP = 2*s.diff(L,y)*A+6*L*B
actual = s.diff(VP,y).subs({s.diff(A,y):-2*phi*j3+3*B,
                           s.diff(B,y):-phi*j4})
claimed_VP = 4*A+12*s.diff(L,y)*B-(4*s.diff(L,y)*j3+6*L*j4)*phi
check(s.expand(actual-claimed_VP) == 0)

# Every retained denominator, full smooth function and fixed height remains.
g = (1+s.sqrt(1-u))**(-2)
w = s.sqrt(1-u)
check(s.simplify(s.diff(g,u)-1/(w*(1+w)**3)) == 0)
check(s.simplify(s.diff(g,u,2)
    -(1/(2*w**3*(1+w)**3)+3/(2*w**2*(1+w)**4))) == 0)
M, k = Q(7,25), Q(1001,1000)
check(M*(10+16*k+6*k*k)<9)
check(M*(10+16*k+6*k*k)<10)
check(Q(2,3)+Q(4,3)+2*2 <= 6)
check(2*Q(4,3)+Q(16,9)+2*10 < 25)
check(Q(1,1000*1999*63)<Q(1,4))
check(Q(4,64)+3+Q(1,63000)
      +Q(1,16*63000)*(Q(5,4)*25+12)<4)
check(Q(6,63)+Q(10,63**2)<1)
check(Q(4,63)<1)

# Both original root equations, their ordering and unchanged signed tail.
d0, J_s, J_t, P_s, P_t, ss, tt = s.symbols(
    'd0 J_s J_t P_s P_t ss tt')
f_s = d0-ss*s.log(ss)+J_s-ss**3*P_s
f_t = d0-tt*s.log(tt)+J_t-tt**3*P_t
d = tt-ss
Went = ss*tt/d*(s.log(tt)-s.log(ss))
Jsec = (ss*J_t-tt*J_s)/d
Rtail = ss*tt/d*(ss**2*P_s-tt**2*P_t)
check(s.simplify(tt*f_s-ss*f_t-d*(d0+Went-Jsec-Rtail)) == 0)
# Normalization h=t/q^2 retains the q prefactor exactly.
check(s.expand(q*(t/q**2)*(5+4/a*s.log(q**2/t)))
      == s.expand(t/q*(5+4/a*(-s.log(t)+2*s.log(q)))))
# The max of2logq/q is2/e<1; use exp series e>5/2 to certify this.
check(sum(Q(1, s.factorial(n)) for n in range(4))>Q(5,2))
check(Q(2,1)/Q(5,2)<1)
# Unified Omega=t*(550+521log(1/t)), t<=2^-16, log2<7/10.
omega_bound = (550+521*16*Q(7,10))/2**16
check(omega_bound == Q(31926,327680))
check(omega_bound<Q(99,1000))
check(1-Q(99,1000)-2*M/Q(2**32)-Q(3,2**17)>Q(9,10))
check(550+521*(16*Q(0,1))-521>0)  # monotone on0<t<=2^-16

inp = OUT.parents[1]/'r519/input.json'
source = Path(__file__)
result = {
    'status':'supporting_checks_passed',
    'assertions':COUNT,
    'program_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
    'original_input_sha256':hashlib.sha256(inp.read_bytes()).hexdigest(),
    'symbolic_backend':'sympy '+s.__version__,
    'conditional_claim':
      'Under exact full Green/source reconstruction, Kprime is log-Lipschitz '
      'on the unchanged physical box; qoscKprime has no denominator loss.',
    'threshold':{'t_max':'1/65536','Omega_upper_exact':str(omega_bound),
                 'Omega_upper':'99/1000','beta_lower':'9/10'},
    'boundaries':[
      'All-point original analytic reconstruction is uncompiled.',
      'No original responsible-center residual sign is acquired.',
      'No Lean/kernel, freeze, registration or uniqueness result.']}
(OUT/'physical_modulus_review.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'assertions':COUNT,'status':result['status'],
                  'Omega_upper_exact':str(omega_bound)}))
