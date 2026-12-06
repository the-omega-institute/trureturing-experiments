"""Exact parity reduction and certified spectra of finite Cayley quartets."""

from flint import acb, arb, arb_mat, fmpq

from compare import critical_zeros, maximum, rounds_to, run


DELTAS = ("0.001", "0.10", "0.25", "0.40")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cayley(gamma, delta, out=None, key=None):
    half = arb(fmpq(1, 2))
    s_plus, s_minus = acb(half + delta, gamma), acb(half - delta, gamma)
    # The manuscript labels the outer image u_plus, at Re(s)=1/2-delta.
    u_plus, u_minus = 1 - 1 / s_minus, 1 - 1 / s_plus
    gamma_delta_sq = gamma ** 2 + delta ** 2
    theta = acb(gamma_delta_sq - half ** 2, gamma).arg()
    alpha = (delta / (gamma_delta_sq + half ** 2)).atanh()
    r = alpha.exp()
    rotation = acb(0, theta).exp()
    assert 0 < theta < arb.pi()
    if out is not None:
        for label, u, target in (("plus", u_plus, r), ("minus", u_minus, 1 / r)):
            polar_residual = u - target * rotation
            out.zero(f"{key}/{label}_polar_re", polar_residual.real)
            out.zero(f"{key}/{label}_polar_im", polar_residual.imag)
            out.zero(f"{key}/{label}_arg", u.arg() - theta)
            out.zero(f"{key}/{label}_norm_check", abs(u) - target)
            out.ball(f"{key}/norm_{label}", target)
        out.zero(f"{key}/alpha_check", abs(u_plus).log() - alpha)
        out.ball(f"{key}/theta", theta)
        out.ball(f"{key}/alpha", alpha)
        if alpha > 0:
            out.ball(f"{key}/inverse_alpha", 1 / alpha)
    return (u_plus, u_minus), alpha, theta


def sectors(n, alpha, theta):
    length = n + 1
    shift = acb(alpha, theta)
    pair_sum = (length * shift).sinh() / shift.sinh()
    circular_sum = (length * theta).sin() / theta.sin()
    hyperbolic_sum = arb(length) if alpha.is_zero() else (length * alpha).sinh() / alpha.sinh()
    result = {}
    for sigma in (1, -1):
        trace_half = length + sigma * pair_sum.real
        radicand = (hyperbolic_sum + sigma * circular_sum) ** 2 - pair_sum.imag ** 2
        assert radicand > 0
        radius = radicand.sqrt()
        result[sigma] = (trace_half + radius, trace_half - radius)
    return result


def vectors(n, alpha, theta, sigma):
    centered = [arb(fmpq(2 * j - n, 2)) for j in range(n + 1)]
    angles = [(theta * m).sin_cos() for m in centered]
    hyperbolics = [((alpha * m).cosh(), (alpha * m).sinh()) for m in centered]
    if sigma == 1:
        return ([ch * c for (s, c), (ch, sh) in zip(angles, hyperbolics)],
                [sh * s for (s, c), (ch, sh) in zip(angles, hyperbolics)])
    return ([ch * s for (s, c), (ch, sh) in zip(angles, hyperbolics)],
            [sh * c for (s, c), (ch, sh) in zip(angles, hyperbolics)])


def exact_rank(n, alpha):
    return min(n + 1, 2 if alpha.is_zero() else 4)


def block_eigenvalues(n, alpha, theta):
    """Use exact forced zeros when the parity block has rank one."""
    result = sectors(n, alpha, theta)
    for sigma, eigs in result.items():
        parity_dimension = (n + 2) // 2 if sigma == 1 else (n + 1) // 2
        assert eigs[0] > 0
        if alpha.is_zero() or parity_dimension == 1:
            assert eigs[1].contains(0)
            result[sigma] = (eigs[0], arb(0))
        else:
            assert eigs[1] < 0
    return result


def ldlt_deflation(matrix, n, rank, out, key):
    """Independently certify nonzero pivots and the full Schur complement."""
    size = n + 1
    schur = arb_mat(matrix)
    signs = []
    for k in range(rank):
        pivot = schur[k, k]
        assert pivot > 0 or pivot < 0, (key, k, pivot)
        signs.append(int(pivot > 0))
        out.ball(f"{key}/pivot/{k}", pivot)
        factors = [schur[i, k] / pivot for i in range(k + 1, size)]
        for i in range(k + 1, size):
            for j in range(i, size):
                schur[i, j] = schur[i, j] - factors[i - k - 1] * schur[k, j]
                if i != j:
                    schur[j, i] = schur[i, j]
    remainder = [abs(schur[i, j]) for i in range(rank, size) for j in range(i, size)]
    out.zero(f"{key}/deflated_max_entry", maximum(remainder) if remainder else arb(0))
    return sum(signs), len(signs) - sum(signs), size - rank


def direct_check(n, roots, alpha, theta, eigs, out, key):
    size = n + 1
    u_plus, u_minus = roots
    power_sums = [2 * ((u_plus ** d).real + (u_minus ** d).real) for d in range(size)]
    matrix = arb_mat([[power_sums[abs(i - j)] for j in range(size)] for i in range(size)])
    reconstructed = arb_mat(size, size)
    for sigma, (lam_plus, lam_minus) in eigs.items():
        u, w = vectors(n, alpha, theta, sigma)
        for j in range(size):
            assert (u[n - j] - sigma * u[j]).contains(0)
            assert (w[n - j] - sigma * w[j]).contains(0)
        for i in range(size):
            for j in range(size):
                reconstructed[i, j] = reconstructed[i, j] + 4 * (u[i] * u[j] - w[i] * w[j])
        a, b, d = dot(u, u), dot(w, w), dot(u, w)
        gram_gap = (a * b - d ** 2)
        out.zero(f"{key}/parity{sigma}/trace_check", lam_plus + lam_minus - 4 * (a - b))
        out.zero(f"{key}/parity{sigma}/determinant_check", lam_plus * lam_minus + 16 * gram_gap)
        if lam_minus.is_zero():
            candidates = [("+", lam_plus, u if alpha.is_zero() else
                           [(lam_plus + 4 * b) * x - 4 * d * y for x, y in zip(u, w)])]
        else:
            candidates = [
                ("+", lam_plus, [(lam_plus + 4 * b) * x - 4 * d * y for x, y in zip(u, w)]),
                ("-", lam_minus, [4 * d * x + (lam_minus - 4 * a) * y for x, y in zip(u, w)]),
            ]
        for tag, eigenvalue, v in candidates:
            scale = maximum(abs(x) for x in v)
            assert scale > 0
            column = arb_mat([[x / scale] for x in v])
            residual = matrix * column - column * eigenvalue
            out.zero(f"{key}/parity{sigma}/eigenvector_{tag}_residual",
                     maximum(abs(residual[i, 0]) for i in range(size)))

    residual = matrix - reconstructed
    out.zero(f"{key}/matrix_inf_residual",
             maximum(sum(abs(residual[i, j]) for j in range(size)) for i in range(size)))

    # Distinct roots give the rank bound analytically. A second full-matrix
    # check annihilates all columns of the exact shift-of-polynomial kernel.
    if alpha.is_zero():
        coefficients = [arb(1), -2 * u_plus.real, arb(1)]
    else:
        p, q = u_plus.real, u_minus.real
        p2, q2 = abs(u_plus) ** 2, abs(u_minus) ** 2
        coefficients = [p2 * q2, -2 * (p * q2 + q * p2), p2 + q2 + 4 * p * q,
                        -2 * (p + q), arb(1)]
    rank = exact_rank(n, alpha)
    if size > rank:
        assert len(coefficients) == rank + 1
        out.zero(f"{key}/kernel_residual", maximum(
            abs(sum(matrix[i, j + d] * coefficient for d, coefficient in enumerate(coefficients)))
            for i in range(size) for j in range(size - rank)))
    else:
        out.zero(f"{key}/kernel_residual", arb(0))
    inertia = ldlt_deflation(matrix, n, rank, out, key)
    assert inertia == (2, rank - 2, size - rank), (key, inertia)
    out.fact(f"{key}/inertia", inertia)
    if n <= 2 and key.startswith("g1/d0.25/"):
        t1 = power_sums[1]
        assert t1 > 0 and power_sums[0] == 4
        if n == 1:
            smallest = 4 - t1
        else:
            t2 = power_sums[2]
            odd = 4 - t2
            even = 4 + (t2 - (t2 ** 2 + 8 * t1 ** 2).sqrt()) / 2
            assert even < odd
            smallest = even
        assert (smallest > 0 if n == 1 else smallest < 0)
        assert smallest.overlaps(min(v for plus_minus in eigs.values() for v in plus_minus if not v.is_zero()))
        out.ball(f"{key}/lambda_min", smallest)


def leading_small_shift(n, theta, sigma):
    u, _ = vectors(n, arb(0), theta, sigma)
    centered = [arb(fmpq(2 * j - n, 2)) for j in range(n + 1)]
    if sigma == 1:
        z = [m * (m * theta).sin() for m in centered]
    else:
        z = [m * (m * theta).cos() for m in centered]
    return 4 * (dot(z, z) - dot(u, z) ** 2 / dot(u, u))


def stable_negative(n, alpha, theta, sigma):
    u, w = vectors(n, alpha, theta, sigma)
    a, b, d = dot(u, u), dot(w, w), dot(u, w)
    trace_half = 2 * (a - b)
    return -16 * (a * b - d ** 2) / (trace_half + (trace_half ** 2 + 16 * (a * b - d ** 2)).sqrt())


def asymptotic_small(gamma, out):
    _, _, theta0 = cayley(gamma, arb(0))
    for n in (3, 16, 48, 95):
        for sigma in (1, -1):
            closed = leading_small_shift(n, theta0, sigma)
            assert closed > 0
            key = f"small_shift/N{n}/parity{sigma}"
            out.ball(f"{key}/c", closed)
            for exponent in (20, 40, 64):
                _, alpha, theta = cayley(gamma, arb(2) ** (-exponent))
                # The Schur determinant formula avoids subtracting near-equal eigenvalues.
                ratio_error = -stable_negative(n, alpha, theta, sigma) / (alpha ** 2 * closed) - 1
                assert abs(ratio_error) < arb(2) ** (10 - 2 * exponent)
                out.ball(f"{key}/relative_error_delta_2^-{exponent}", ratio_error)

    _, alpha, theta = cayley(gamma, arb("0.001"))
    for n in (200, 500, 1000, 2000):
        eigs = block_eigenvalues(n, alpha, theta)
        sigma = min(eigs, key=lambda parity: eigs[parity][1].mid())
        assert eigs[sigma][1] < eigs[-sigma][1]
        ratio = -eigs[sigma][1] / (alpha ** 2 * n ** 3 / 6)
        out.fact(f"intermediate/N{n}/min_parity", sigma)
        out.ball(f"intermediate/N{n}/ratio", ratio)
        out.ball(f"intermediate/N{n}/N_alpha", n * alpha)
        out.ball(f"intermediate/N{n}/N_theta", n * theta)
        for parity in (1, -1):
            out.ball(f"intermediate/N{n}/parity{parity}/c_over_N_cubed_by_6",
                     leading_small_shift(n, theta0, parity) / (arb(n) ** 3 / 6))


def asymptotic_exponential(gamma, out):
    _, alpha, theta = cayley(gamma, arb("0.25"))
    shift = acb(alpha, theta).sinh()
    kappa = alpha.sinh() / abs(shift)
    assert 0 < kappa < 1
    out.ball("exponential/kappa", kappa)
    out.ball("exponential/phi", shift.arg())
    for n in (1024, 2048, 4096):
        length = n + 1
        decay = (-2 * length * alpha).exp()
        scale = (length * alpha).exp() / (2 * alpha.sinh())
        phase = length * theta - shift.arg()
        s, c = phase.sin_cos()
        sc = (length * theta).sin() / theta.sin()
        eigs = block_eigenvalues(n, alpha, theta)
        dx = decay + abs(sc) / scale
        dy = kappa * decay
        error_bound = (length / scale + dy
                       + ((2 + dx) * dx + (2 * kappa + dy) * dy) / (1 - kappa ** 2).sqrt())
        out.ball(f"exponential/N{n}/N_alpha", n * alpha)
        out.ball(f"exponential/N{n}/scale", scale)
        for sigma in (1, -1):
            amplitude = (1 - (kappa * s) ** 2).sqrt() - sigma * kappa * c
            assert amplitude > 0
            normalized = -eigs[sigma][1] / scale
            assert abs(normalized - amplitude) < error_bound
            key = f"exponential/N{n}/parity{sigma}"
            out.ball(f"{key}/leading_amplitude", amplitude)
            out.ball(f"{key}/normalized_exact", normalized)
            out.ball(f"{key}/exact_to_leading_ratio", normalized / amplitude)
            out.ball(f"{key}/relative_error_bound", error_bound / amplitude)


def sharp_general_threshold(out):
    # A real power sum from {2, 1/2, i, -i}, with one off-circle pair.
    # At N=2, the odd eigenvalue is 7/4 and the even eigenvalues
    # are (41 +/- sqrt(881))/8. All are positive since 41^2>881.
    assert 41 ** 2 > 881
    entries = [arb(4), arb(fmpq(5, 2)), arb(fmpq(9, 4))]
    matrix = arb_mat([[entries[abs(i - j)] for j in range(3)] for i in range(3)])
    assert ldlt_deflation(matrix, 2, 3, out, "sharp_general/N2") == (3, 0, 0)
    eig_min = (41 - arb(881).sqrt()) / 8
    assert 0 < eig_min < arb(fmpq(7, 4))
    out.ball("sharp_general/N2/lambda_min", eig_min)
    out.fact("sharp_general", {
        "roots": ["2", "1/2", "i", "-i"],
        "N2_eigenvalues": ["(41-sqrt(881))/8", "7/4", "(41+sqrt(881))/8"],
    })

def calculate(out):
    zeros = critical_zeros(24, out)
    out.fact("exact_inertia_proof", {
        "factorization": "V J V* with V_jz=z^j over distinct quartet roots; J pairs z with 1/conjugate(z)",
        "rank": "Distinct roots give full column rank via the first four Vandermonde rows when N>=3. Each reciprocal-conjugate transposition has eigenvalues +1 and -1.",
        "on_axis": "Two distinct unit roots each have diagonal weight two, so rank two and signature (2,0) for N>=1.",
        "kernel": "Shifts of the real monic root polynomial are independent and give all N+1-rank zero modes by exact annihilation.",
    })
    for index in (1, 2, 10):
        gamma = zeros[index - 1]
        for delta_str in ("0", *DELTAS) if index == 1 else DELTAS:
            key = f"g{index}/d{delta_str}"
            roots, alpha, theta = cayley(gamma, arb(delta_str), out, key)
            direct = index == 1 or delta_str == "0.25"
            sizes = (1, 2, 3, 4, 16, 48, 95) if direct else ()
            if delta_str != "0":
                sizes += (256, 512, 1024, 2048, 4096)
            for n in sizes:
                eigs = block_eigenvalues(n, alpha, theta)
                case = f"{key}/N{n}"
                for sigma, (plus, minus) in eigs.items():
                    out.ball(f"{case}/parity{sigma}/lambda_plus", plus)
                    out.ball(f"{case}/parity{sigma}/lambda_minus", minus)
                if direct and n <= 95:
                    direct_check(n, roots, alpha, theta, eigs, out, case)
                if n == 95 and index == 1 and delta_str in ("0", "0.25", "0.40"):
                    even, odd = eigs[1][1], eigs[-1][1]
                    if delta_str == "0":
                        assert even.is_zero() and odd.is_zero()
                        out.fact(f"{case}/benchmark_min_parity", "both")
                        smallest = arb(0)
                    else:
                        assert even < odd or odd < even
                        sigma = 1 if even < odd else -1
                        smallest = eigs[sigma][1]
                        out.fact(f"{case}/benchmark_min_parity", sigma)
                    out.ball(f"{case}/benchmark_min", smallest)
                    rounded = {"0": "0.0000", "0.25": "-0.2932", "0.40": "-0.7502"}[delta_str]
                    assert rounds_to(smallest, rounded)
    sharp_general_threshold(out)
    asymptotic_small(zeros[0], out)
    asymptotic_exponential(zeros[0], out)


if __name__ == "__main__":
    run("suite2", calculate)
