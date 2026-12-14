"""Recompute the finite exclusions selected from the R582 certificate."""

from collections import Counter
from functools import reduce
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def flat(matrix):
    return tuple(entry for row in matrix for entry in row)


def transpose(matrix):
    return tuple(matrix[4*j+i] for i in range(4) for j in range(4))


def mul(left, right):
    return tuple(sum(left[4*i+k] * right[4*k+j] for k in range(4))
                 for i in range(4) for j in range(4))


def conjugate(gate, matrix):
    return mul(mul(gate, matrix), transpose(gate))


def diag(matrix):
    return tuple(x if i % 5 == 0 else 0 for i, x in enumerate(matrix))


def pair(left, right):
    return sum(a*b for a, b in zip(left, right))


def coords(matrix):
    result = tuple(matrix[i] for i in (0, 1, 2, 3, 5, 6))
    assert expand(result) == matrix
    return result


def expand(vector):
    a, b, c, d, e, f = vector
    return (a, b, c, d, b, e, f, -c, c, f, e, -b, d, -c, -b, a)


def square(vector):
    a, b, c, d, e, f = vector
    common = b*b+c*c
    return (a*a+d*d+common, (a+e)*b+(f-d)*c, (a+e)*c+(f-d)*b,
            2*(a*d-b*c), e*e+f*f+common, 2*(e*f+b*c))


def primitive(vector):
    content = reduce(gcd, vector)
    return tuple(x//content for x in vector) if content else None


def pattern(matrix):
    rows = (matrix[i:i+4] for i in (0, 4, 8, 12))
    return frozenset(min(row, tuple(-x for x in row)) for row in rows)


def first_table(seed, projections):
    states = [coords(seed)]
    paths = [()]
    ids = {states[0]: 0}
    edges = []
    for idx, state in enumerate(states):
        row = []
        for frame, projection in enumerate(projections):
            projected = projection(state)
            out = primitive(square(tuple(16*x-y for x, y in zip(state, projected))))
            if out is None:
                row.append(None)
                continue
            if out not in ids:
                ids[out] = len(states)
                states.append(out)
                paths.append((*paths[idx], frame))
            row.append(ids[out])
        edges.append(row)
    return states, edges, paths


def endpoint_table(products, children, frame_of, terminal_products):
    product_ids = {product: i for i, product in enumerate(products)}
    adjacency = []
    for product in products:
        masks = [0, 0, 0]
        for child in children[product]:
            masks[frame_of(child)] |= 1 << product_ids[child]
        adjacency.append(masks)
    terminal = sum(1 << product_ids[product] for product in terminal_products)
    subsets = [1]
    ids = {1: 0}
    edges = []
    for subset in subsets:
        masks = [0, 0, 0]
        remaining = subset
        while remaining:
            bit = remaining & -remaining
            remaining ^= bit
            for frame, mask in enumerate(adjacency[bit.bit_length()-1]):
                masks[frame] |= mask
        assert all(masks)
        for mask in masks:
            if mask not in ids:
                ids[mask] = len(subsets)
                subsets.append(mask)
        edges.append(tuple(ids[mask] for mask in masks))
    matches = tuple(bool(subset & terminal) for subset in subsets)
    assert len(subsets) == 24
    return subsets, edges, matches


def eval_poly(coefficients, x):
    value = 0
    for coefficient in coefficients:
        value = value*x + coefficient
    return value


def check_arithmetic(receipt):
    certificates = {int(k): v for k, v in receipt["prime_certificates"].items()}
    proven = set()

    def verify_prime(p):
        if p in proven:
            return
        if p < 10000:
            if p in certificates:
                assert certificates[p] == {"trial_division": isqrt(p)}
            assert p >= 2 and all(p % q for q in range(2, isqrt(p)+1))
        else:
            cert = certificates[p]
            factors = {int(k): v for k, v in cert["p_minus_one"].items()}
            assert all(q < p and e >= 1 for q, e in factors.items())
            assert prod(q**e for q,e in factors.items()) == p-1
            for q in factors:
                verify_prime(q)
                a = cert["witnesses"][str(q)]
                assert pow(a, p-1, p) == 1 and gcd(pow(a, (p-1)//q, p)-1, p) == 1
        proven.add(p)

    def squaring_orbit(base, target, p):
        forbidden = {target, pow(target, -1, p)}
        seen = set()
        while base not in seen:
            assert base not in forbidden
            seen.add(base)
            base = base*base % p
        return len(seen)

    for p in set(receipt["excluded"].values()):
        verify_prime(p)
        assert p not in (2, 3, 5, 7)
        record = receipt["results"][str(p)]
        order = record["order_of_4"]
        factors = {int(k): v for k, v in record["order_factorization"].items()}
        assert (p-1) % order == 0 and prod(q**e for q,e in factors.items()) == order
        for q in factors:
            verify_prime(q)
            assert pow(4, order//q, p) != 1
        assert pow(4, order, p) == 1
        assert order % 2 != 0 or order != 1 << (order.bit_length()-1)
        target = -6 % p
        reason = record["reason"]
        if reason == "minus six outside group":
            assert pow(target, order, p) != 1
        elif reason == "minus six missing an odd order factor":
            q = record["factor"]
            assert q != 2 and q in factors and pow(target, order//q, p) == 1
        elif reason == "projected squaring orbit":
            q = record["projected_order"]
            assert order % q == 0
            power = order//q
            assert (squaring_orbit(pow(4, power, p), pow(target, power, p), p)
                    == record["projected_orbit_size"])
        elif reason == "closed squaring orbit":
            assert squaring_orbit(4, target, p) == record["orbit_size"]
        else:
            raise ValueError(reason)
    return len(proven)


def nonmatching_endpoint_obstruction(products, reader, w, polynomials):
    def strip_2_5(n):
        n = abs(n)
        assert n
        for p in (2, 5):
            while n % p == 0:
                n //= p
        return n

    nonmatching = set()
    for current in products:
        twice_ray = tuple(pair(current[i:i+4],w) for i in range(0,16,4))
        assert all(x % 2 == 0 for x in twice_ray)
        ray = tuple(x//2 for x in twice_ray)
        score_numerator = pair(reader,tuple(a*b for a,b in product(ray,repeat=2)))
        for sign in (-1,1):
            delta = score_numerator-28*sign
            if delta:
                nonmatching.add(strip_2_5(delta))
            else:
                pulled = conjugate(transpose(current),reader)
                assert pulled == tuple(4*sign*x for x in reader)
    assert nonmatching == {1,3,7,11,13,21,23}
    for coefficients in polynomials:
        candidate = strip_2_5(eval_poly(coefficients,1))
        assert all(value % candidate for value in nonmatching)
    return sorted(nonmatching)


def negative_one_identities(frames, reader, seed):
    def block(vector):
        a,b,c,d,e,f = vector
        assert b == c
        return (a-d,e+f,b+c,a+d,e-f)

    def from_block(vector):
        u,v,z,h,k = vector
        return (u+h,z,z,h-u,v+k,v-k)

    axes = [tuple(int(j == i) for j in range(5)) for i in range(5)]
    for x,y in product(axes, repeat=2):
        raw = from_block(tuple(a+b for a,b in zip(x,y)))
        u,v,z,h,k = block(raw)
        assert pair(reader,expand(raw)) == 2*(u-v+2*z)
        assert sum(expand(raw)[0::5]) == u+v+h+k
        assert block(square(raw)) == (u*u+z*z,v*v+z*z,z*(u+v),h*h,k*k)
        actions = ((h,k,-z,u,v),(k,h,-z,v,u),(v,u,z,k,h))
        assert len(frames) == len(actions)
        for frame, expected in zip(frames, actions):
            rotated = conjugate(transpose(frame),expand(raw))
            pinched = tuple(entry if i%5 == 0 else -entry for i,entry in enumerate(rotated))
            lifted = conjugate(frame,pinched)
            assert block(coords(lifted)) == tuple(16*a for a in expected)
    assert block(coords(seed)) == (8,2,4,0,0)


def plain_mod9(frames, reader, seed, first_drop, value):
    # Full matrices reduced entrywise. Terminal side frames are allowed as
    # a superset of the matching endpoints, with either sign read in its frame.
    initial = (tuple(x % 9 for x in seed), 0)
    states = [initial]
    seen = {initial}
    table = first_drop["edges"]
    for matrix, leading in states:
        for side, frame in enumerate(frames):
            rotated = conjugate(transpose(frame), matrix)
            pinched = tuple((x if i%5 == 0 else value*x) % 9 for i,x in enumerate(rotated))
            pullback = conjugate(frame, pinched)
            child = tuple(x % 9 for x in mul(pullback, pullback))
            state_id = None if leading is None else table[leading][side]
            new_state = (child,state_id)
            if side < 2 and state_id is None:
                assert (5*pair(reader,child) - 14*sum(child[0::5])) % 9 != 0
            if new_state not in seen:
                seen.add(new_state)
                states.append(new_state)
    return len(states)


def direct_collision(gates, seed, reader):
    def full_polynomial(word):
        current = [seed]
        for index in word:
            gate = gates[index]
            moved = [conjugate(gate,x) for x in current]
            zero = (0,)*16
            pinched = [tuple((moved[i] if i < len(moved) else zero)[j] if j%5 == 0
                             else (moved[i-1] if i > 0 else zero)[j] for j in range(16))
                       for i in range(len(moved)+1)]
            new = [[0]*16 for _ in range(2*len(pinched)-1)]
            for i,j in product(range(len(pinched)),repeat=2):
                for k,value in enumerate(mul(pinched[i],pinched[j])):
                    new[i+j][k] += value
            while not any(new[-1]):
                new.pop()
            current = list(map(tuple,new))
        return current

    first = full_polynomial((8,))
    second = full_polynomial((11,))
    assert len(first) == len(second) == 3
    assert first[-1] == second[-1] == tuple(144 if i in (0,15) else 0 for i in range(16))
    readouts = []
    for word in ((8,0),(11,0)):
        after = full_polynomial(word)
        assert len(after) == 5
        top = primitive(after[-1])
        readouts.append(5*pair(reader,top)-14*sum(top[0::5]))
    assert readouts == [-3652,-2452]
    return readouts


def product_lifts(gates, frames, reader, states, edges, raw_quotient):
    frame_by_pattern = {pattern(transpose(frame)): i for i, frame in enumerate(frames)}
    products = [frames[0]]
    seen = {products[0]}
    children, terminal_products = {}, {}
    for current in products:
        transformed = conjugate(transpose(current), reader)
        for sign in (-1, 1):
            if transformed == tuple(4 * sign * x for x in reader):
                terminal_products[current] = sign
        destinations = []
        for gate in gates:
            raw = mul(gate, current)
            assert all(x % 2 == 0 for x in raw)
            child = tuple(x // 2 for x in raw)
            assert pattern(child) in frame_by_pattern
            destinations.append(child)
            if child not in seen:
                seen.add(child)
                products.append(child)
        children[current] = destinations

    def frame_of(current):
        return frame_by_pattern[pattern(current)]

    assert (len(products), len(terminal_products)) == (576, 16)
    assert all(frame_of(current) < 2 for current in terminal_products)
    assert frame_of(products[0]) == 0
    contexts = [(0, products[0], 0)]
    reached = set(contexts)
    for raw_index, current, leading in contexts:
        record = raw_quotient[raw_index]
        assert primitive(conjugate(current, expand(states[leading]))) == tuple(record["primitive_matrix"])
        for child, raw_edge in zip(children[current], record["transitions_by_gate"]):
            next_leading = edges[leading][frame_of(child)]
            assert (next_leading is None) == (raw_edge is None)
            if next_leading is not None:
                context = (raw_edge[0], child, next_leading)
                if context not in reached:
                    reached.add(context)
                    contexts.append(context)
    assert len(contexts) == 848
    subsets, transitions, matches = endpoint_table(products, children, frame_of, terminal_products)
    return products, [bin(mask).count("1") for mask in subsets], transitions, matches


def closed_graph(modulus, residue, seed, edges, columns, endpoint_edges, matches,
                 prime_power=None):
    prime, exponent = (modulus, 1) if prime_power is None else prime_power
    assert prime >= 3 and prime % 2 and all(prime % q for q in range(2, isqrt(prime) + 1))
    assert exponent >= 1 and modulus == prime**exponent

    def unit_representative(vector):
        if exponent == 1:
            pivot = next((x for x in vector if x), 0)
            if pivot == 0:
                return vector
            inverse = pow(pivot, -1, modulus)
        else:
            # Retain the common p-adic content, including the zero state.
            content = reduce(gcd, vector, modulus)
            if content == modulus:
                return vector
            reduced_modulus = modulus // content
            pivot = next(x // content for x in vector if (x // content) % prime)
            inverse = pow(pivot, -1, reduced_modulus)
        return tuple(x * inverse % modulus for x in vector)

    operators = [
        tuple(tuple(((16 * residue if i == j else 0) + (1 - residue) * frame_columns[j][i])
                    % modulus for j in range(6)) for i in range(6))
        for frame_columns in columns
    ]
    initial = (unit_representative(tuple(x % modulus for x in coords(seed))), 0, 0)
    states = [initial]
    seen = {initial}
    for vector, leading, endpoint in states:
        for frame, operator in enumerate(operators):
            pinched = tuple(pair(row, vector) % modulus for row in operator)
            child = unit_representative(tuple(x % modulus for x in square(pinched)))
            next_leading = None if leading is None else edges[leading][frame]
            next_endpoint = endpoint_edges[endpoint][frame]
            if next_leading is None and matches[next_endpoint]:
                a, b, c, d, e, f = child
                assert (10 * (a + 2*b + 2*c - d - e - f) - 28 * (a + e)) % modulus
            state = (child, next_leading, next_endpoint)
            if state not in seen:
                seen.add(state)
                states.append(state)
    return len(states)


def check_capped_exclusion(model, degree_drop, raw_quotient, expected_inputs_sha256, *,
                           include_context=False):
    directory = Path(__file__).resolve().parent
    raw = (directory / "capped-exclusion-inputs.json").read_bytes()
    assert sha256(raw).hexdigest() == expected_inputs_sha256
    inputs = json.loads(raw)
    raw = (directory / "capped-exclusion-certificate.json").read_bytes()
    assert sha256(raw).hexdigest() == inputs["certificate"]["sha256"]
    certificate = json.loads(raw)
    assert degree_drop["retention_closed"] == inputs["retention_closed"]

    gates = tuple(map(flat, model["gates_twice"]))
    frames = tuple(map(flat, model["frames_twice"]))
    reader = flat(model["bell"])
    w = model["seed_vector"]
    seed = tuple(x*y for x, y in product(w, repeat=2))
    basis = tuple(tuple(int(i == j) for i in range(6)) for j in range(6))
    for vector in basis + tuple(tuple(a+b for a, b in zip(left, right))
                                for left, right in combinations(basis, 2)):
        assert square(vector) == coords(mul(expand(vector), expand(vector)))
        a, b, c, d, e, f = vector
        assert pair(reader, expand(vector)) == 2 * (a + 2*b + 2*c - d - e - f)

    def projection(frame, vector):
        return coords(conjugate(frame, diag(conjugate(transpose(frame), expand(vector)))))

    projections = tuple(lambda vector, frame=frame: projection(frame, vector) for frame in frames)
    columns = [[list(project(vector)) for vector in basis] for project in projections]
    # These columns span the invariant linear subspace b=c after combining axes 1 and 2.
    for frame_columns in columns:
        assert all(frame_columns[j][1] == frame_columns[j][2] for j in (0, 3, 4, 5))
        assert sum(frame_columns[j][1] - frame_columns[j][2] for j in (1, 2)) == 0
    states, edges, paths = first_table(seed, projections)
    first_drop = certificate["first_drop"]
    assert len(states) == 9
    assert columns == first_drop["frame_projection_columns_scaled_by_16"]
    assert [list(state) for state in states] == first_drop["states"]
    assert edges == first_drop["edges"]
    assert [list(path) for path in paths] == first_drop["shortest_frame_words"]
    products, cardinalities, endpoint_edges, matches = product_lifts(
        gates, frames, reader, states, edges, raw_quotient["states"]
    )
    assert cardinalities == first_drop["product_subset_cardinalities"]
    assert [list(row) for row in endpoint_edges] == first_drop["product_subset_automaton"]
    assert list(matches) == first_drop["product_subset_matches"]

    rational = [[row["candidate"][1], -row["candidate"][0]]
                for row in degree_drop["records"]["rational"]["rows"]]
    quadratic = [row["candidate"] for row in degree_drop["records"]["quadratic"]["rows"]]
    assert (len(rational), len(quadratic)) == (29, 37)
    polynomials = rational + quadratic
    assert nonmatching_endpoint_obstruction(products, reader, w, polynomials) == (
        certificate["nonmatching_endpoint_values_stripped_of_2_and_5"]
    )
    assert direct_collision(gates, seed, reader) == certificate["direct_collision_readouts"]
    negative_one_identities(frames, reader, seed)
    arithmetic = certificate["arithmetic"]
    assert check_arithmetic(arithmetic) == certificate["verified_prime_certificates"]
    mod9 = {int(h): count for h, count in certificate["independent_mod9_state_counts"].items()}
    assert set(mod9) == {0, 3, 6}
    assert all(plain_mod9(frames, reader, seed, first_drop, h) == count for h, count in mod9.items())

    graph_counts = {(p, h): count for p, h, count in certificate["prime_graphs"]}
    assert len(graph_counts) == len(certificate["prime_graphs"])
    witnesses = certificate["witnesses"]
    assert len(witnesses) == len(polynomials)
    used_graphs = set()
    methods = Counter()
    for index, (coefficients, (modulus, residue, method)) in enumerate(zip(polynomials, witnesses)):
        assert modulus > 1 and eval_poly(coefficients, residue) % modulus == 0
        if method == "closed residue graph":
            assert 0 <= residue < modulus
            assert (modulus, residue) in graph_counts
            used_graphs.add((modulus, residue))
        elif method == "minus-one squaring orbit":
            assert residue == -1 and modulus == arithmetic["excluded"][str(index)]
        else:
            assert method == "closed modulo-nine graph" and modulus == 9 and residue in mod9
        methods[method] += 1
    assert methods == {"closed residue graph": 45, "minus-one squaring orbit": 18,
                       "closed modulo-nine graph": 3}
    assert used_graphs == set(graph_counts)
    for (modulus, residue), count in graph_counts.items():
        assert closed_graph(modulus, residue, seed, edges, columns, endpoint_edges, matches) == count
    summary = len(polynomials), len(graph_counts), sum(graph_counts.values())
    if include_context:
        context = (products, reader, w, seed, edges, columns, endpoint_edges, matches)
        return (*summary, context)
    return summary
