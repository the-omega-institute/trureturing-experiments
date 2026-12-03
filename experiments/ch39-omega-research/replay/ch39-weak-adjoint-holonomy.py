"""Adjoint Pauli signs and associated flat magnetic mass coefficients."""
from pathlib import Path
from hashlib import sha256
import json

MODEL_PIN = "9a41f86532639d920249cb02f7defc802e7d4d64"
MODEL_INPUTS = {
    "ch39-central-weak-vortex.md":"3821c4356c1647a8c0970d44a4162ddc24c66eab9e2df265cd249c10b9efa2aa",
    "ch39-three-family-flux-proton-remnant-mass-obstruction.md":"9a666d3e1b655105b3edf1cdd48fd3d464634f2b8d84a7db5e70a56a8af74571",
}


def mul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def main():
    for name,digest in MODEL_INPUTS.items():
        if sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()!=digest:
            raise ValueError(name)
    pauli=[[[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]]
    entries=[]
    for s in pauli:
        signs=[]
        for u in (pauli[0],pauli[2]):
            conj=mul(mul(u,s),u)
            sign=1 if conj==s else -1
            assert conj==[[sign*x for x in row] for row in s]
            signs.append(sign)
        entries.append(signs)
    assert entries==[[1,-1],[-1,-1],[-1,1]]
    return {"source":MODEL_PIN,"adjoint_boundary_signs_cycle_1_and_3":entries,
            "squared_mass_minima_in_pi_squared_units":["A","A+1/A","1/A"],
            "square_values":[1,2,1],"flavor_line_degrees":[1,3],
            "zero_auxiliary_flux_positive_and_negative_per_weight":[3,0]}


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(json.dumps(main(), indent=2))
