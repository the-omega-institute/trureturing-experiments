"""Classify the leading thin-strip systems with two short initial segments at waist."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, QQ, Rational, eye, sqrt, symbols

source = run_path(str(Path(__file__).with_name("native-qian-strong-middle-last-replay.py")))
rotations = source["ROTATIONS"]
I = eye(3)
field = QQ.algebraic_field(sqrt(2))
D = (3-2*sqrt(2))/4
variables = symbols("e:3 m:3")
e, middle = Matrix(variables[:3]), Matrix(variables[3:])


def exact(number):
    return field.to_sympy(field.from_sympy(number))


def check(normal):
    G = D*I+(Rational(1,2)-D)*normal*normal.T/normal.dot(normal)
    counts = Counter()
    cases = Counter()
    failures = Counter()
    symmetry = Counter()
    viable = []
    for hi, ki in product(range(1,len(rotations)), repeat=2):
        H,K=rotations[hi],rotations[ki]
        v, = (H-I).nullspace()
        chord=(K-I)*v
        if not any(chord):
            continue
        native=(H-I)*e
        norm=exact(chord.dot(G*chord))
        longitudinal=native.dot(G*chord)
        axis_part=chord*(longitudinal/norm)
        for ji,J in enumerate(rotations):
            if J*v != v:
                continue
            comparisons={"strong native": K*((H-J)*e+middle)}
            if ji:
                comparisons["weak native"]=K*(I-J.T)*(H*e+middle)
            for slot,compare in comparisons.items():
                area=compare+native+middle-axis_part
                clock=chord.dot(2*(native+middle)-axis_part)
                leading=Matrix([e.dot(v), middle.dot(G*chord), clock, *area])
                equations=leading.jacobian(variables).applyfunc(exact)
                kernel=equations.nullspace()
                counts[slot,len(kernel)]+=1
                if not kernel:
                    continue
                native_only=equations.col_join(Matrix.hstack(Matrix.zeros(3),I)).nullspace()
                middle_only=equations.col_join(Matrix.hstack(I,Matrix.zeros(3))).nullspace()
                assert len(native_only)<=1 and len(middle_only)<=1, (hi,ki,ji,slot)
                for mode, pure_kernel in (("native dominates", native_only),("middle dominates",middle_only)):
                    for vector in pure_kernel:
                        substitution=dict(zip(variables,vector))
                        if exact(longitudinal.subs(substitution))!=0:
                            cases[slot,"pure fails longitudinal right limit"]+=1
                            continue
                        cases[slot,mode]+=1
                        if chord.dot(normal)==0:
                            cases[slot,mode,"angular strong"]+=1
                        elif not any(chord.cross(normal)):
                            cases[slot,mode,"meridional strong"]+=1
                        else:
                            cases[slot,mode,"oblique strong"]+=1
                        total=native+middle
                        rows=Matrix([e.dot(v), middle.dot(G*chord),
                                     compare.dot(G*chord),chord.dot(total-compare),
                                     *(total+compare).cross(chord),native.dot(G*middle)])
                        # At an exact pure leading solution the comparison is -total.
                        assert rows.subs(substitution).applyfunc(exact).is_zero_matrix
                        derivative=rows.jacobian(variables).subs(substitution).applyfunc(exact)
                        correction=(K-I)*(H*e+middle)
                        source_vector=Matrix([0,middle.dot(G*correction),compare.dot(G*(correction+2*total)),
                                              2*(correction.dot(total)+total.dot(total)),0,0,0,0])
                        source_vector=source_vector.subs(substitution).applyfunc(exact)
                        rank=derivative.rank()
                        extended=derivative.row_join(source_vector).rank()
                        failures[slot,mode,rank,extended]+=1
                        dominant=total.subs(substitution).applyfunc(exact)
                        assert any(dominant)
                        if rank==4:
                            assert H**2==I and K**2==I and K*v==-v
                            assert (J==I or J==H) and not any(K*dominant+dominant)
                            assert not v.dot(normal) or not any(v.cross(normal))
                            assert not dominant.dot(v)
                            # On the radial baseline, the long-right rows are
                            # multiples of the v components of m and p.
                            if slot=="strong native":
                                assert exact(v.dot(middle+compare))==0
                                assert exact(source_vector[1]+source_vector[2])!=0
                            else:
                                assert exact(v.dot(compare))==0
                                assert source_vector[2]!=0
                            symmetry["radial right"]+=1
                        else:
                            assert rank==5
                            if K*v==-v:
                                assert not dominant.dot(v)
                                if v.dot(normal) and any(v.cross(normal)):
                                    assert not dominant.dot(normal)
                                symmetry["antipodal inversion"]+=1
                            else:
                                assert not dominant.dot(v) and not dominant.dot(K*v)
                                assert not dominant.dot(normal) or not any(dominant.cross(normal))
                                assert not chord.dot(normal) or not any(chord.cross(normal))
                                symmetry["two reflections"]+=1
                if len(kernel)==1 and not native_only and not middle_only:
                    substitution=dict(zip(variables,kernel[0]))
                    dot=exact(native.dot(G*middle).subs(substitution))
                    length=exact((longitudinal**2-norm*middle.dot(G*middle)).subs(substitution))
                    if dot==0 and length==0:
                        viable.append((hi,ki,ji,slot,"mixed line"))
                    else:
                        cases[slot,"excluded mixed line"]+=1
                if len(kernel)==2 and len(native_only)==len(middle_only)==1:
                    u=native.subs(dict(zip(variables,native_only[0])))
                    m=middle.subs(dict(zip(variables,middle_only[0])))
                    if exact(u.dot(G*m))==0:
                        viable.append((hi,ki,ji,slot,"mixed plane"))
                    else:
                        cases[slot,"excluded mixed plane"]+=1
                elif len(kernel)>1:
                    if all(exact(longitudinal.subs(dict(zip(variables, vector)))) == 0
                           for vector in kernel):
                        cases[slot,"excluded higher kernel with s=0"] += 1
                    else:
                        viable.append((hi,ki,ji,slot,len(kernel),len(native_only),len(middle_only)))
    print(tuple(normal), "ranks", counts, flush=True)
    print(tuple(normal), "limits", cases, flush=True)
    print(tuple(normal), "next-order ranks", failures, flush=True)
    assert not viable, viable
    assert all(rank+1==extended for _, _, rank, extended in failures)
    assert symmetry==({"radial right":24,"two reflections":40}
                      if normal[1]==0 else
                      {"radial right":4,"antipodal inversion":12,"two reflections":40})
    print(tuple(normal), "all comparable weak fractions excluded", flush=True)
    print(tuple(normal), "exact baseline symmetry cases", symmetry, flush=True)


if __name__=="__main__":
    check(Matrix([1,0,0]))
    check(Matrix([1,1,0]))
