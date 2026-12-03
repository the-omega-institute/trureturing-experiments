"""Exact elimination for seven consecutive absolute lags, using SymPy and Singular."""
from collections import Counter
from itertools import product
import subprocess
import sympy as sp

z, q, v = sp.symbols("z q v")

def lag_fractions():
    """Normalize odd h_n by p, where z=p^2, v=h_3/p and q=h_2."""
    denominator = 1 + q - 2*z
    trace_over_p = (1 + v - 2*q) / denominator
    middle = 2*(z*trace_over_p - q)
    lags = [sp.Integer(1), sp.Integer(1), q, v]
    for n in range(4, 9):
        scale = z if n % 2 == 0 else 1
        expression = scale*trace_over_p*(lags[n-1] + lags[n-3]) - middle*lags[n-2] - lags[n-4]
        lags.append(sp.cancel(expression))
    return [sp.fraction(term) for term in lags]

def serialize(expression):
    return str(sp.expand(expression)).replace("**", "^")

def run_signs(lags, q_sign, v_sign, later):
    substitute = {q:q_sign*q, v:v_sign*v}
    def difference(k, sign):
        num, den = lags[k]
        num2, den2 = num.xreplace(substitute), den.xreplace(substitute)
        # No factor is divided out, including factors of the original denominator.
        return num*den2 - sign*num2*den

    def tagged(k, sign):
        return serialize(difference(k, sign))

    d = 1 + q - 2*z
    # For a genuine two-plane signal, 0<z<1 and both scaled variances are positive.
    # Equal second readings or third readings of zero may be included.
    nonzero = z*(1-z)*d*d.xreplace(substitute)
    equations = ",".join(tagged(k,sign) for k,sign in zip(range(4,8),later))
    fifth_num, fifth_den = lags[5]
    invalid_fifth = 18*z*fifth_num**2 - 25*fifth_den**2
    script = f"""
LIB "elim.lib";
ring R=0,(q,v,z),dp;
option(redSB);
ideal I={equations};
poly H={serialize(nonzero)};
ideal G=std(sat(I,ideal(H)));
poly a=reduce({tagged(8,1)},G);
poly b=reduce({tagged(8,-1)},G);
poly residual=reduce(a*b,G);
if(residual==0) {{ print("contained"); }} else {{
  ideal exceptions=std(sat(G,ideal(residual)));
  if (reduce(1,exceptions)==0) {{ print("empty"); }} else {{
    if (reduce(28*q^2+1,exceptions)==0) {{ print("nonreal"); }} else {{
      if (reduce({serialize(invalid_fifth)},exceptions)==0) {{
        print("fifth norm");
      }} else {{ print("unresolved"); }}
    }}
  }}
}}
quit;
"""
    result = subprocess.run(["Singular","-q"],input=script,capture_output=True,text=True,check=True)
    answer = result.stdout.strip()
    if result.stderr or answer not in {"contained","empty","nonreal","fifth norm"}:
        raise RuntimeError((q_sign, v_sign, later, result.stderr, answer))
    return answer

if __name__ == "__main__":
    lags = lag_fractions()
    counts = Counter()
    for q_sign,v_sign in ((1,-1),(-1,1),(-1,-1)):
        for later in product((1,-1),repeat=4):
            answer = run_signs(lags,q_sign,v_sign,later)
            counts[answer] += 1
            if answer in {"nonreal","fifth norm"}:
                print("excluded", (q_sign,v_sign,*later), answer, flush=True)
    assert sum(counts.values()) == 48
    print("48 branches verified", sorted(counts.items()))
