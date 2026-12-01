"""Exclude a centered orthogonal rotation reading and verify a native tilted reading."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


def certify(replay_dir):
    native = run_path(str(replay_dir / "ch39-native-three-face-flavor.py"))
    angular = native["angular"]
    ref = angular["reference"]
    ctx.prec = 160
    # The first three rows are bounded cubic cosine reconstructions. The CP
    # function uses the branch of the original spectral discriminant.
    rows = []
    for row in (ref["U"], ref["B"]):
        rows.append([arb(v)*(1 if k==0 else 2) for k,v in enumerate(row[:4])])
    rows.append([arb(v)/10**17 for v in native["cubic"]])

    def reading(k,x):
        if k==3:
            return ref["cp"](ref["C"]*x)
        a,b,c,d = rows[k]
        return ((4*d*x+2*c)*x+b-3*d)*x+a-c

    mult,ceiling = arb("1.2"),arb(".00002950")
    up_error,u_max = angular["up_error"],angular["up_ceiling"]
    a,b,c,d = rows[0]
    assert b<0
    # For h>=0.3 the conditional expectation of x=cos(b-a) is 1-h.
    assert arb(".00029")-mult*(a+b*arb(".7")-abs(c)-abs(d)-up_error-u_max)<ceiling
    divisions = 128
    angles = [(arb.pi()/2*(arb(i)/divisions).union(arb(i+1)/divisions)).cos()**2
              for i in range(divisions)]

    def centered_box(left,right,depth):
        h = left.union(right)
        total = arb(0)
        for t in angles:
            r = h*t
            x = 1-2*r
            density = 1/((1-r)*(1-h*(1-t))).sqrt()
            total += density*(reading(3,x)-mult*(reading(0,x)-up_error-u_max)-ceiling)
        if total<0:
            return
        assert depth<19
        mid = (left+right)/2
        centered_box(left,mid,depth+1)
        centered_box(mid,right,depth+1)

    centered_box(arb(0),arb(".3"),0)
    print("centered reading: conditional affine bound",ceiling)

    # Any mounting angle up to two native face offsets, including arbitrary
    # mixtures of such mountings, satisfies one common affine exclusion.
    angle_cells = [(arb.pi()/2*(arb(i)/128).union(arb(i+1)/128)).cos() for i in range(128)]
    cosine_domain = arb(-1).union(arb(1))
    uniform_ceiling = arb(".0000305")

    def surplus(x):
        x = x.intersection(cosine_domain)
        return reading(3,x)-mult*(reading(0,x)-up_error-u_max)-uniform_ceiling

    def tilted_box(left,right,depth,cosine,sine):
        h = left.union(right)
        root_h = left.sqrt().union(right.sqrt())
        total = arb(0)
        for t in angle_cells:
            r = h*t**2
            center = cosine*(1-2*r)
            shift = 2*sine*root_h*t*(1-r).sqrt()
            density = 1/((1-r)*(1-h+r)).sqrt()
            total += density*(surplus(center+shift)+surplus(center-shift))
        if total < 0:
            return
        assert depth<16
        mid = (left+right)/2
        tilted_box(left,mid,depth+1,cosine,sine)
        tilted_box(mid,right,depth+1,cosine,sine)

    for i in range(32):
        delta_box = (2*native["alpha"]*i/32).union(2*native["alpha"]*(i+1)/32)
        tilted_box(arb(0),arb(".3"),0,delta_box.cos(),delta_box.sin())
    print("up to two face offsets: affine bound",uniform_ceiling)

    delta = 3*native["alpha"]
    bands = [arb(".00000010").union(arb(".0000001001")),
             arb(".013635").union(arb(".013635001"))]
    weight = arb(".03611")
    pieces = []
    divisions = 8192
    for h in bands:
        numerator = [arb(0)]*4
        denominator = arb(0)
        for i in range(divisions):
            eta = (arb.pi()/2*i/divisions).union(arb.pi()/2*(i+1)/divisions)
            t = eta.cos()
            r = h*t**2
            center = delta.cos()*(1-2*r)
            shift = 2*delta.sin()*h.sqrt()*t*(1-r).sqrt()
            density = 1/((1-r)*(1-h+r)).sqrt()
            denominator += density
            for k in range(4):
                numerator[k] += density*(reading(k,center+shift)+reading(k,center-shift))/2
        pieces.append([v/denominator for v in numerator])

    for k,(name,err,lo,hi,rms) in enumerate((
        ("ub",up_error,".003731",".003733",True),
        ("cb",angular["charm_error"],".04182",".04184",True),
        ("us",arb("3.936e-8"),".22500",".22502",True),
        ("CP",arb(0),".00003079",".00003081",False))):
        value = (1-weight)*pieces[0][k]+weight*pieces[1][k]+arb(0,err)
        if rms:
            value = value.sqrt()
        assert arb(lo)<value<arb(hi)
        print("tilted reading",name,value.lower().str(15),value.upper().str(15))


if __name__ == "__main__":
    certify(Path(__file__).parent)
