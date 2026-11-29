"""被动共振模态在站内各支路的场值跳跃，包括任意强度与范数限制。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def phase_and_blocks(modes, t):
    shifted = t + arb(".5")
    turns = shifted.floor().unique_fmpz()
    assert turns is not None
    beta = arb.pi() * (shifted - turns)
    _, sigmas = modes(t)
    return beta.cos(), beta.sin(), sigmas


def block_forms(lam, cosine, sine, k):
    r = (1-lam**2).sqrt()
    jump = ((1-lam**2)/4, (1-2*lam*cosine+lam**2)/4,
            r*acb(cosine-lam, -sine)/4)
    diagonal = (lam*sine-k*(1-lam*cosine))/2
    budget = (diagonal, diagonal, acb(0, r*(k*sine-cosine)/2))
    return jump, budget


def certify_window(modes, h, mass, cap, bound, mu_lo, mu_hi, pieces):
    eps = arb(".005")
    for i in range(pieces):
        t = (h-eps+2*eps*i/pieces).union(h-eps+2*eps*(i+1)/pieces)
        mu = mu_lo + (mu_hi-mu_lo)*(2*i+1)/(2*pieces)
        k = 2*(t-mass)/cap**2 if cap is not None else arb(0)
        c, s, sigmas = phase_and_blocks(modes, t)
        for lam in [arb(0), *sigmas, *[-x for x in sigmas]]:
            j, b = block_forms(lam, c, s, k)
            first, second = j[0]-mu*b[0]-bound, j[1]-mu*b[1]-bound
            cross = j[2]-mu*b[2]
            assert first > 0 and first*second - abs(cross)**2 > 0
        for sign in (1, -1):
            jump = (1-sign*c)/2
            assert jump - mu*(sign*s/2-k*jump) > bound


def certify_witness(modes, t, mass, cap, x, y, d, upper):
    k = 2*(t-mass)/cap**2 if cap is not None else arb(0)
    c, s, sigmas = phase_and_blocks(modes, t)
    jump, budget = block_forms(sigmas[1], c, s, k)
    z = acb(x,y)
    norm_sq = 1 + abs(z)**2 + d*d

    def expectation(form, dark):
        return (form[0] + form[1]*abs(z)**2 + 2*(form[2]*z).real + dark*d*d)/norm_sq

    dark = (1-c)/2
    assert expectation(budget, s/2-k*dark) > 0
    result = expectation(jump, dark)
    assert result < upper
    return result


def verify():
    root = Path(__file__).resolve().parent
    shell = run_path(str(root/"ch39-three-spoke-visible-spectrum.py"))
    mass = run_path(str(root/"ch39-finite-pole-clock-scattering.py"))["mass_bound"](shell)
    modes = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    # 末四个数固定复向量 (1,x+iy,d) 及其跳跃比例上界。
    rows = [
        (11430,None,".00799",".1157",".1285",1024,"-1.91530628","-1.01760985",".00755247",".008005"),
        (11431,None,".0039",".3561",".3871",256,"-.13466419","-1.11978709",".21868141",".003954"),
        (11430,100,".0229",".07522",".09279",256,"-1.05803686","-1.38803808","3.41680493",".022981"),
        (11431,100,".027","1.499","2.4679",256,"-.00335958","-1.00338226",".70996678",".027557"),
    ]
    for n, cap, lower, first, last, pieces, x, y, d, upper in rows:
        h = acb.zeta_zero(n).imag
        certify_window(modes, h, mass, cap, arb(lower), arb(first), arb(last), pieces)
        t = h + (arb("-.005") if n == 11430 else arb(".005"))
        out = certify_witness(modes, t, mass, cap, arb(x), arb(y), arb(d), arb(upper))
        print(n, "范数上限", cap, "整窗下界", lower, "构造的跳跃比例", out.str(12))


if __name__ == "__main__":
    verify()
