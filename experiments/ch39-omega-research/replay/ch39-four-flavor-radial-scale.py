"""Sharp scale infima for one and two xi clock targets under the four CKM windows."""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, arb_series, ctx


def certify(replay_dir):
    angular = run_path(str(replay_dir/"ch39-six-face-angular-action.py"))
    flavor = angular["reference"]["invariant"]["flavor"]
    ctx.prec,ctx.cap = 176,3
    freq = flavor["geom"]["b"]-flavor["geom"]["a"]
    u_max,j_min = angular["up_ceiling"],angular["cp_floor"]
    h_u = (u_max-arb(".003731")**2)/2
    h_j = (arb(".00003081")-j_min)/2
    s = arb_series([arb(1)/2,1],prec=3)

    def xi(t):
        return t*(t-1)/2*(-t*arb.pi().log()/2).exp()*(t/2).gamma()*t.zeta()

    z = xi(s)
    s2 = z[2]/z[0]
    targets = []
    for j in (1,2):
        z = xi(s+j)
        targets.append(1-z[1]/(2*j*z[0]*s2))
    t1,t2 = targets
    variance_target = 4*t1-t2
    eval_matrix = flavor["reference_readout"]()
    zeros = acb.zeta_zeros(1,257)
    assert len(zeros)==257
    heights = [z.imag for z in zeros]
    assert all(x<y for x,y in zip(heights,heights[1:]))
    rows = []
    for h in heights[:256]:
        x = (freq*h).cos()
        phase = acb(0,(angular["reference"]["C"]*x).acos()/3).exp()
        s12,s23,s13,j = eval_matrix(phase)
        rows.append((s13**2,s23**2*(1-s13**2),s12**2*(1-s13**2),j))

    def radial(a,h):
        d = a**2/(h**2+a**2)
        return d,12*d**2/(1+3*d)

    def enclose_root(fun,left,right):
        assert fun(left)<0<fun(right)
        for _ in range(70):
            mid = (left+right)/2
            value = fun(mid)
            if value<0:
                left=mid
            elif value>0:
                right=mid
            else:
                break
        return left.union(right)

    def coefficients(a,indices):
        matrix,data = [],[]
        for i in indices:
            u,_,_,j = rows[i-1]
            d,v = radial(a,heights[i-1])
            row = [1,u-u_max,j_min-j]
            if len(indices)==4:
                row.append(-v)
            matrix.append(row)
            data.append([d])
        out = arb_mat(matrix).solve(arb_mat(data)).entries()
        if len(indices)==3:
            out.append(arb(0))
        return out

    def check_dual(a,indices):
        c0,cu,cj,beta = coefficients(a,indices)
        assert cu>0 and cj>0
        if len(indices)==4:
            assert beta>0
        for i,(u,_,_,j) in enumerate(rows,1):
            if i in indices:
                continue
            d,v = radial(a,heights[i-1])
            assert d+beta*v < c0+cu*(u-u_max)+cj*(j_min-j)
        def phase_bound(t):
            return c0+cu*(angular["up"](t)-angular["up_error"]-u_max)+cj*(j_min-angular["cp"](t))
        d,v = radial(a,heights[-1])
        cells = 16384
        radius = arb.pi()/(2*cells)
        for k in range(cells):
            mid = (2*k+1)*radius
            cell = arb_series([mid+arb(0,radius),1],prec=2)
            assert phase_bound(mid)-radius*phase_bound(cell)[1].abs_upper()>d+beta*v
        return c0

    first = (34,37,164)
    columns = [[1,rows[i-1][0]-u_max,j_min-rows[i-1][3]] for i in first]
    matrix = arb_mat(columns).transpose()
    weights = matrix.solve(arb_mat([[1],[0],[0]])).entries()
    strict = matrix.solve(arb_mat([[1],[-h_u/10],[-h_j/10]])).entries()
    def check_other(indices,probabilities):
        assert all(w>0 for w in probabilities)
        for k,lo,hi in ((1,".04182",".04184"),(2,".22500",".22502")):
            reading = sum(w*rows[i-1][k] for i,w in zip(indices,probabilities,strict=True))
            assert arb(lo)**2<reading<arb(hi)**2
    check_other(first,weights)
    check_other(first,strict)
    at_one = check_dual(arb(1),first)
    assert arb(".0000322004222147")<at_one<arb(".0000322004222149")
    def first_gap(a):
        return sum(w*radial(a,heights[i-1])[0] for w,i in zip(weights,first,strict=True))-t1
    one = enclose_root(first_gap,arb(7),arb(8))
    assert arb("7.06595010208786")<one<arb("7.06595010208788")
    check_dual(one,first)
    print("first target, unit-scale supremum, scale infimum",t1.str(16),at_one.str(16),one.str(18))

    second = (1,34,37,164)
    def second_gap(a):
        c0,_,_,beta=coefficients(a,second)
        return c0-t1-beta*variance_target
    two = enclose_root(second_gap,arb("7.1"),arb("7.2"))
    assert arb("7.12277073975702")<two<arb("7.12277073975705")
    check_dual(two,second)

    def local_witness(a):
        matrix,derivative = [],[]
        for i in second:
            u,_,_,j=rows[i-1]
            d,v = radial(a,heights[i-1])
            dp = 2*d*(1-d)/a
            vp = 12*d*(2+3*d)*dp/(1+3*d)**2
            matrix.append([1,d,v,(u-u_max)/h_u,(j-j_min)/h_j])
            derivative.append([0,dp,vp,0,0])
        matrix.append([0,0,0,1,-1])
        derivative.append([0]*5)
        system = arb_mat(matrix).transpose()
        result = system.solve(arb_mat([[1],[t1],[variance_target],[0],[0]]))
        slope = system.solve(-arb_mat(derivative).transpose()*result)
        check_other(second,result.entries()[:4])
        return result,slope[4,0]
    limit,slope = local_witness(two)
    assert limit[4,0].contains(0) and slope>7
    witness,_ = local_witness(arb("7.13"))
    assert 0<witness[4,0]<1
    print("second scale infimum, derivative of normalized margin",two.str(18),slope.str(15))
    print("strict weights at 7.13",*[v.str(15) for v in witness.entries()[:4]])


if __name__ == "__main__":
    certify(Path(__file__).parent)
