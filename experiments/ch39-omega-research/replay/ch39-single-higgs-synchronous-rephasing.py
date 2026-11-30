"""同一希格斯标架重定相与一条独立原始输运在五链手征谱中的区别。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

prior = run_path(str(Path(__file__).with_name("ch39-five-link-third-phase-yukawa.py")))
kernel = prior["model"]
eye, adj, kron = (prior[key] for key in ("eye", "adj", "kron"))


def phi(h):
    a,b = h[0,0],h[1,0]
    return acb_mat([[b.conjugate(),a],[-a.conjugate(),b]])


def cayley(x):
    scalar = (x.trace()/2).real
    anti = (x-adj(x))/(2*(1+scalar.max(arb(0))))
    length2 = (-(anti*anti).trace()/2).real
    return ((1-length2)*eye(2)+2*anti)/(1+length2)


def close(a, b):
    assert kernel["norm"](a-b) < arb("1e-35")


def words(u, v):
    return (u,v,adj(u),adj(v),v*u*adj(v)*adj(u))


def replace_links(matrices, old, new):
    constant, coefficients = matrices
    return constant, [m*kron(eye(4),adj(a)*b) for m,a,b in zip(coefficients,old,new)]


def verify():
    ctx.prec = 224
    index = 39
    t = acb.zeta_zero(index).imag
    alpha = 6*t*(1-arb(12)/1734).acos()
    phase = acb(0,alpha).exp()
    # H -> exp(-iα)H 因而 G=(H̃,H) -> GJ。
    j = acb_mat([[phase,0],[0,phase.conjugate()]])
    x = acb_mat([[0,1],[1,0]])
    y = acb_mat([[0,-1j],[1j,0]])
    c = (arb(8741547)/12563572).sqrt()
    a,b = [t*((1-arb(d)/1734).acos()-(1-arb(244)/1734).acos()) for d in (724,804)]
    u = a.cos()*eye(2)+acb(0,a.sin())*x
    v = b.cos()*eye(2)+acb(0,b.sin())*(c*x+(1-c*c).sqrt()*y)
    old = words(u,v)
    for h1,h2 in (([0,1],[0,1]),([0,1],[0,-1]),([1+1j,2],[0,0]),([1,acb(1,2)],[acb(0,1),2])):
        h1,h2 = [acb_mat([[w] for w in h]) for h in (h1,h2)]
        g1,g2 = phi(h1),phi(h2)
        close(phi(phase.conjugate()*h1),g1*j)
        close(phi(phase.conjugate()*h2),g2*j)
        link = adj(g1)*u*g2
        close(cayley(adj(j)*link*j),adj(j)*cayley(link)*j)
    kinetic = acb_mat([[0],[1]])
    yukawa = phase.conjugate()*kinetic
    close(adj(phi(kinetic))*phi(yukawa),j)
    assert abs((adj(kinetic)*yukawa)[0,0]-phase.conjugate()) < arb("1e-50")
    for link in old:
        assert link.trace().real > 0
        close(cayley(link),link)
    # 不同站的左右重相位一般不保持非线性 Cayley 规则。
    close(cayley(-eye(2)),eye(2))
    matrices = kernel["transport"](index)
    pnt = [arb(k)/16 for k in (1,2,3,4)]
    def projector(links):
        modified = replace_links(matrices,old,links)
        return kernel["evaluate"](pnt,modified,axes=(),newton_steps=6,spectral_projection=True)[0]
    p = projector(old)
    jj = kron(eye(4),j)
    sync = projector([adj(j)*l*j for l in old])
    close(sync,adj(jj)*p*jj)
    close(p*jj*(eye(8)-sync)*adj(jj),acb_mat(8,8))

    cases = (
        ("只独立指定 U", words(j*u*adj(j),v), "1.72245075", "1.72245077"),
        ("两个希格斯标架", [j*l*adj(j) for l in old], "1.60032769", "1.60032771"),
    )
    for name,links,lo,hi in cases:
        right = projector(links)
        cross = p*(eye(8)-right)
        overlap = prior["maximum_eigenvalue"](cross*adj(cross)).sqrt()
        minimum = 2*(1-overlap).sqrt()
        mixed = (u*adj(links[0])).trace()/2
        expected = 1-2*a.sin()**2*alpha.sin()**2
        assert abs(mixed-expected)<arb("1e-40")
        print(name, "含桥环半迹、最大投影夹角的正弦、最小奇异值",
              expected.str(14),overlap.str(14),minimum.str(14))
        assert arb(lo) < minimum < arb(hi)


if __name__ == "__main__":
    verify()
