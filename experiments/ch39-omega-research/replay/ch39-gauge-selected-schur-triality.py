"""Enclose coherent wall-face holonomies over every generation-selected clock square."""
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

root = Path(__file__).resolve().parent
shell = run_path(str(root/"ch39-shell-schur-flux.py"))
cut = run_path(str(root/"ch39-gauge-selected-triality.py"))
faces = shell["geometry"]["big"]


def candidate_cells():
    size = 32
    cells = [(i,j) for i in range(size) for j in range(size)]
    while True:
        cells = [(i,j) for i,j in cells if cut["possible"](size, i, j)]
        if size == 256:
            assert len(cells) == 948
            return cells
        cells = [(2*i+a, 2*j+b) for i,j in cells for a in range(2) for b in range(2)]
        size *= 2


@cache
def exponential(size, center, multiple):
    angle = arb((2*center+1)*arb.pi()/size, (arb.pi()/size).upper())
    return acb(0, multiple*angle).exp()


def verify():
    ctx.prec = 192
    coeff = shell["schur_data"](0)
    polynomials = {(i,j):shell["bond"](coeff, i, j) for face in faces
                   for i,j in zip(face,face[1:]+face[:1])}
    wall, interior = shell["wall"], shell["inside"]
    block = shell["block"]
    for x, y in ((0, 0), (0, arb.pi()), (arb.pi(), 0)):
        matrix = shell["shell"]["matrix"](0, {724:acb(0,x).exp(), 804:acb(0,y).exp()})
        effective = block(matrix,wall,wall) - block(matrix,wall,interior) * (
            block(matrix,interior,interior).solve(block(matrix,interior,wall)))
        for (a,b), poly in polynomials.items():
            direct = -effective[wall.index(a),wall.index(b)]
            assert (direct-shell["evaluate"](poly,x,y)).contains(0)
    todo = [(256,i,j) for i,j in candidate_cells()]
    leaves = 0
    while todo:
        size,i,j = todo.pop()
        phases = {key:exponential(size,i,key[0])*exponential(size,j,key[1]) for key in coeff}
        bonds = {edge:sum(z*phases[key] for key,z in poly.items())
                 for edge,poly in polynomials.items()}
        for face in faces:
            word = acb(1)
            for a,b in zip(face,face[1:]+face[:1]):
                word *= bonds[a,b]
            if not (abs(word) > arb(1)/2 and 8*abs(word.imag) < abs(word.real)):
                break
        else:
            leaves += 1
            continue
        assert size < 8192, (size, i, j, face, word)
        todo.extend((size*2,2*i+a,2*j+b) for a in (0,1) for b in (0,1))
    # Re(H^2) exceeds 63/65 and angle to the real axis is < atan(1/8).
    assert (arb.pi()/3-2*(arb(1)/8).atan())*180/arb.pi() > arb("45.74")
    print(leaves, "squares certify all", len(faces), "faces and the 1/8 sector")


if __name__ == "__main__":
    verify()
