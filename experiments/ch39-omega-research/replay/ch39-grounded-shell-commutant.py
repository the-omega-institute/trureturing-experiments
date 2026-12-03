"""Integer certificate of the singlet, doublet and triplet spectral multiplicities."""
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
GRAPH = "ch39-shell-clock-holonomy.py"
MODEL_INPUTS = {GRAPH: "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"}


def multiply(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] += x*y
    return out


def value(poly,t):
    result=0
    for c in reversed(poly):
        result=result*t+c
    return result


def main():
    p=Path(__file__).with_name(GRAPH)
    if sha256(p.read_bytes()).hexdigest()!=MODEL_INPUTS[GRAPH]:
        raise ValueError("graph input changed")
    sites, edges, _=run_path(str(p))["build"]()
    pole=sites.index((17,17,17))
    live=[i for i in range(19) if i!=pole]
    matrix=[[sum((i,k) in edges for k in range(19)) if i==j else -int((i,j) in edges)
             for j in live] for i in live]
    n=len(live)
    power=[[int(i==j) for j in range(n)] for i in range(n)]
    traces=[n]
    # Newton identities applied to the exact power traces.
    high_coeff=[1]
    for degree in range(1,n+1):
        power=[[sum(power[i][s]*matrix[s][j] for s in range(n)) for j in range(n)] for i in range(n)]
        traces.append(sum(power[i][i] for i in range(n)))
        c, rem=divmod(-sum(high_coeff[degree-j]*traces[j] for j in range(1,degree+1)),degree)
        assert rem==0
        high_coeff.append(c)
    quadratic=[191,-28,1]
    cubic=[-2201,537,-41,1]
    factors=[([-1,1],1),(quadratic,1),(cubic,2),([-11,1],3),([-17,1],3),([-19,1],3)]
    product=[1]
    for poly,multiplicity in factors:
        for _ in range(multiplicity):
            product=multiply(product,poly)
    assert product==high_coeff[::-1]
    # Distinct real simple roots. The rational brackets also separate all factors.
    for poly,brackets in [(quadratic,[(11,12),(16,17)]),(cubic,[(8,9),(15,16),(17,18)])]:
        assert all(value(poly,a)*value(poly,b)<0 for a,b in brackets)
    for r in (1,11,17,19):
        assert value(quadratic,r)*value(cubic,r)!=0
    assert all(value(cubic,r)!=0 for r in range(-2201,2202) if r and 2201%r==0)
    assert all(value(quadratic,r)!=0 for r in range(-191,192) if r and 191%r==0)
    return {"source":MODEL_PIN, "pole":pole,"dimension":n,
            "characteristic_polynomial_low_to_high":product,
            "factors_low_to_high_and_multiplicity":factors,
            "number_of_spectral_spaces_by_dimension":{"1":3,"2":3,"3":3},
            "complex_commutant_dimension":3*(1+4+9),"diagonal_local_lie_dimension":1,
            "triplet_eigenvalues":[11,17,19]}


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions must be enabled")
    print(json.dumps(main(),indent=2))
