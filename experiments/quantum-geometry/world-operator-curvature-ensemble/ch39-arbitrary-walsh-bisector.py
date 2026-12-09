"""Replay refined SLD records along arbitrary Walsh contrast directions."""

from math import atan2, cos, fsum, hypot, isclose, pi, sin, sqrt


HALF_PINCH = 3/5
RHO = (9/16,) + (1/16,)*7


def dot(x, y):
    return fsum(a*b for a,b in zip(x,y))


def walsh(label, index):
    return (-1)**bin(label & index).count("1")


def model(v, w):
    states = [tuple((3 if i == 0 else walsh(j,i))/4 for i in range(8)) for j in range(8)]
    contrast_v = [v[0]*walsh(j,1)+v[1]*walsh(j,2) for j in range(8)]
    contrast_w = [w[0]*walsh(j,1)+w[1]*walsh(j,2) for j in range(8)]

    def contrast_state(contrast):
        return [[fsum(contrast[k]*states[k][i]*states[k][j] for k in range(8))/8
                 for j in range(8)] for i in range(8)]

    delta = contrast_state(contrast_v)
    sld = [[2*delta[i][j]/(RHO[i]+RHO[j]) for j in range(8)] for i in range(8)]
    return states,(contrast_v,contrast_w),sld,contrast_state(contrast_w)


def eigenpairs(sld):
    even, odd = (0,3), (1,2)
    cross = [[sld[i][j] for j in odd] for i in even]
    a,d = [dot(row,row) for row in cross]
    b = dot(*cross)
    angle = atan2(2*b,a-d)/2
    left = [(cos(angle),sin(angle)), (-sin(angle),cos(angle))]
    right_plus = [dot(tuple(row[j] for row in cross),left[0]) for j in range(2)]
    sigma_plus = hypot(*right_plus)
    right_plus = tuple(x/sigma_plus for x in right_plus)
    right_minus = (-right_plus[1],right_plus[0])
    right = [right_plus,right_minus]
    sigma_minus = dot(left[1],[dot(row,right_minus) for row in cross])
    pairs = []
    for u,r,sigma in zip(left,right,(sigma_plus,sigma_minus)):
        for sign in (1,-1):
            vec = [0.0]*8
            for i,x in zip(even,u):
                vec[i] = x/sqrt(2)
            for i,x in zip(odd,r):
                vec[i] = sign*x/sqrt(2)
            pairs.append((sign*sigma, tuple(vec)))
    for mask in range(4):
        vec = (0.0,)*4 + tuple(walsh(j,mask)/2 for j in range(4))
        pairs.append((dot(vec,[dot(row,vec) for row in sld]),vec))
    assert all(abs(dot(a,b)-(i == j)) < 5e-14
               for i,(_,a) in enumerate(pairs) for j,(_,b) in enumerate(pairs))
    assert max(abs(dot(row,vec)-eigenvalue*entry)
               for eigenvalue,vec in pairs for row,entry in zip(sld,vec)) < 5e-14
    return pairs


def record_covariance(outcomes, contrasts):
    entries = [[0.0]*2 for _ in range(2)]
    for joint in outcomes:
        probability = fsum(joint)
        numerators = [dot(joint,contrast) for contrast in contrasts]
        for i in range(2):
            for j in range(2):
                entries[i][j] += numerators[i]*numerators[j]/probability
    return entries


def coarse_outcomes(outcomes, pairs):
    groups = []
    for (eigenvalue,_),joint in zip(pairs,outcomes):
        for value,aggregate in groups:
            if abs(eigenvalue-value) < 1e-13:
                for j in range(8):
                    aggregate[j] += joint[j]
                break
        else:
            groups.append((eigenvalue,list(joint)))
    return [aggregate for _,aggregate in groups]


def replay(angle):
    v = (cos(angle),sin(angle))
    w = (-v[1],v[0])
    states,contrasts,sld,perp_delta = model(v,w)
    pairs = eigenpairs(sld)
    outcomes = [[dot(vec,state)**2/8 for state in states] for _,vec in pairs]
    assert all(abs(fsum(outcome[j] for outcome in outcomes)-1/8) < 2e-15 for j in range(8))
    refined = record_covariance(outcomes,contrasts)
    coarse = record_covariance(coarse_outcomes(outcomes,pairs),contrasts)

    eta = 4*v[0]**2*v[1]**2
    q = 1/4+567*eta/(256+1620*eta)
    assert all(abs(matrix[0][0]-HALF_PINCH) < 2e-14 and abs(matrix[0][1]) < 2e-14
               for matrix in (refined,coarse))
    assert abs(refined[1][1]-q) < 2e-14

    # For a degenerate eigenspace, solve the compressed SLD directly, in
    # its inherited rho. This checks that its chosen refinement is optimal.
    for i,(eigenvalue,vec) in enumerate(pairs):
        for j,(other_eigenvalue,other) in enumerate(pairs):
            if abs(eigenvalue-other_eigenvalue) > 1e-13:
                continue
            slope_i = dot(outcomes[i],contrasts[1])/fsum(outcomes[i])
            slope_j = dot(outcomes[j],contrasts[1])/fsum(outcomes[j])
            compressed_rho = dot(vec,[value*x for value,x in zip(RHO,other)])
            compressed_delta = dot(vec,[dot(row,other) for row in perp_delta])
            assert abs((slope_i+slope_j)*compressed_rho/2-compressed_delta) < 2e-14
    return q,coarse[1][1]


def main():
    print("angle/pi       refined Q          coarse Q           near-parallel coefficient")
    for angle in (0, 1e-6, pi/12, pi/8, pi/4-1e-6, pi/4, pi/4+1e-6,
                  3*pi/8, pi/2, 0.721*pi, 0.95*pi):
        q,coarse = replay(angle)
        print(f"{angle/pi:<14.10g} {q:<19.12g} {coarse:<19.12g} {HALF_PINCH-q:.12g}")
    assert isclose(replay(0)[0],1/4) and abs(replay(0)[1]) < 1e-14
    assert isclose(replay(pi/4)[0],37/67) and abs(replay(pi/4)[1]) < 1e-14
    for i in range(101):
        replay(i*pi/50)
    print("112 direction checks and compressed SLD checks passed.")


if __name__ == "__main__":
    main()
