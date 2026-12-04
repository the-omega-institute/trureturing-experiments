from itertools import combinations, product

# Exact arithmetic in Z[sqrt(2)]. Quaternion coordinates are scaled by two.
ZERO = (0, 0)

def neg(x):
    return -x[0], -x[1]

def add(x, y):
    return x[0] + y[0], x[1] + y[1]

def sub(x, y):
    return add(x, neg(y))

def mul(x, y):
    return x[0]*y[0] + 2*x[1]*y[1], x[0]*y[1] + x[1]*y[0]

def dot(x, y):
    result = ZERO
    for u, v in zip(x, y):
        result = add(result, mul(u, v))
    return result

def octahedral_spinors():
    for arity, magnitude in ((1, (2, 0)), (2, (0, 1)), (4, (1, 0))):
        for indices in combinations(range(4), arity):
            for signs in product((1, -1), repeat=arity):
                coords = [ZERO]*4
                for index, sign in zip(indices, signs):
                    coords[index] = magnitude if sign == 1 else neg(magnitude)
                yield tuple(coords)

def transpose_rank_one_crossings():
    units = list(octahedral_spinors())
    for (u,s,t,v), (w,x,y,z) in product(units, repeat=2):
        fixed_i = (sub(s,x), sub(y,u), neg(add(u,w)), sub(z,s))
        fixed_k = (sub(v,z), sub(t,w), sub(y,t), add(v,x))
        if any(mul(fixed_i[i], fixed_k[j]) != mul(fixed_i[j], fixed_k[i])
               for i,j in combinations(range(4), 2)):
            continue
        nonzero = fixed_i if any(e != ZERO for e in fixed_i) else fixed_k
        if mul(nonzero[0], nonzero[3]) != mul(nonzero[1], nonzero[2]):
            continue
        assert any(e != ZERO for e in nonzero)
        f,g,h,j = nonzero
        col = (f,h) if (f,h) != (ZERO,ZERO) else (g,j)
        row = (f,g) if (f,g) != (ZERO,ZERO) else (h,j)
        cosine_a, sine_a = neg(col[1]), col[0]
        cosine_c, sine_c = neg(row[1]), row[0]
        at_crossing = (mul(cosine_a,cosine_c), mul(cosine_a,sine_c),
                       mul(sine_a,cosine_c), mul(sine_a,sine_c))
        v_real = dot((w,neg(z),neg(x),y), at_crossing)
        v_imag = dot((y,x,z,w), at_crossing)
        l_real = dot((u,s,s,neg(u)), at_crossing)
        l_imag = dot((t,neg(v),v,t), at_crossing)
        rho_v2_scaled = dot((v_real,v_imag), (v_real,v_imag))
        rho_l2_scaled = dot((l_real,l_imag), (l_real,l_imag))
        assert rho_v2_scaled == rho_l2_scaled

        yield rho_v2_scaled


if __name__ == '__main__':
    radii = list(transpose_rank_one_crossings())
    assert len(radii) == 128, len(radii)
    assert all(radius == ZERO for radius in radii)
    print('128 signed rank-one crossings checked. All moving radii vanish.')
