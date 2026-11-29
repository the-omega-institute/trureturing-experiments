"""十九站两味的粒子—空穴频带分离，含全部独立复轮廓、零点窗和汤川误差。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx


BANDS = ((300,520),(522,591),(595,649),(652,713),(717,760),(764,787),
         (1044,1182),(1192,1204),(1218,1260),(1680,1703),(1748,1760),(1765,1775))


def adjoint(matrix):
    return matrix.conjugate().transpose()


def positive(matrix):
    size = matrix.nrows()
    factor = acb_mat(size,size)
    for i in range(size):
        for j in range(i):
            inner = sum(factor[i,k]*factor[j,k].conjugate() for k in range(j))
            factor[i,j] = (matrix[i,j]-inner)/factor[j,j]
        pivot = matrix[i,i].real-sum(abs(factor[i,k])**2 for k in range(i))
        assert pivot>0
        factor[i,i] = pivot.sqrt()


def verify():
    root = Path(__file__).resolve().parent
    src = run_path(str(root/"ch39-three-ray-chiral-boundary.py"))
    physical = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    ctx.prec = 160
    keep = [i for i in range(19) if i not in src["boundary_sites"]()]
    size = len(keep)
    geo = src["geo"]
    rows,columns = {i:arb(0) for i in keep},[arb(0) for _ in range(19)]
    for i,j,d,_ in geo["edges"]:
        if d in (724,804):
            speed = 4*(geo["theta"](d)-geo["theta"](244))
            for row,col in ((i,j),(j,i)):
                if row in rows:
                    rows[row] += speed
                    columns[col] += speed
    assert src["soft"]["point"]["study"]["offset"]>=0
    assert max(rows.values())<arb("3.52") and max(columns)<arb("7.04")
    assert (arb("3.52")*arb("7.04")).sqrt()+36*arb(2)**(-19)<5
    bands = [(arb(a)/100,arb(b)/100) for a,b in BANDS]
    eps_t,eps_c = arb(".00743"),arb(".00045")
    yc,yt = map(arb,physical["CENTERS"][1:3])
    dyc,dyt = map(arb,physical["WIDTHS"][1:3])
    assert 5*arb(".005")/8+dyt<eps_t and 5*arb(".005")/64+dyc<eps_c
    margin = arb(".0019")
    max_frequency = max(b for _,b in bands)
    assert 4*margin**2/max_frequency>arb("8e-7")
    assert 4*arb(".032")/21*((yt-dyt)/(yc+dyc))**2>448

    def block(height,y):
        matrix = src["laplacian"](4,height)
        return acb_mat([[matrix[i,j]+(y if i==j else 0) for j in range(19)] for i in keep])

    def top_test(height):
        d = block(height,yt)
        square = d*adjoint(d)
        squares = square.eig(multiple=True)
        image = adjoint(d)*square.inv()*d
        for i in keep:
            diagonal = 1-image[i,i].real
            assert diagonal.sqrt()-eps_t/4>arb(".032").sqrt()
        sigma = [v.real.sqrt() for v in squares]
        assert all(v.imag.contains(0) for v in squares)
        assert all(4+eps_t<v<21-eps_t for v in sigma)
        for i,v in enumerate(sigma):
            for center,radius in [(v,eps_t)]+[(v+w,2*eps_t) for w in sigma[:i+1]]:
                assert all(center+radius<a or center-radius>b for a,b in bands)

    def charm_test(height):
        d = block(height,yc)
        roots,vectors = (d*adjoint(d)).eig(right=True,algorithm="rump")
        order = sorted(range(size),key=lambda k:float(roots[k].real.mid()))
        squares = [roots[k].real for k in order]
        assert all(v.imag.contains(0) for v in roots)
        assert all(a<b for a,b in zip(squares[:-1],squares[1:],strict=True))
        sigma = [v.sqrt() for v in squares]
        assert 4+eps_c<sigma[0] and sigma[-1]<21-eps_c
        inside = [i for i,t in enumerate(sigma) if any(a+eps_c<t<b-eps_c for a,b in bands)]
        outside = [i for i in range(size) if i not in inside]
        assert inside and outside
        gap = min(abs(squares[i]-squares[j]).lower() for i in inside for j in outside)
        eta = 42*eps_c
        assert gap>eta
        shift = arb(min(len(inside),len(outside))).sqrt()*eta/(gap-eta)
        required = (margin+shift+eps_c/4)**2
        for k in order:
            norm = sum(abs(vectors[i,k])**2 for i in range(size)).sqrt()
            for i in range(size):
                vectors[i,k] /= norm
        product = adjoint(d)*vectors
        right = acb_mat([[product[i,k]/sigma[j] for j,k in enumerate(order)] for i in keep])
        identity = acb_mat([[int(i==j) for j in range(size)] for i in range(size)])
        kernel = identity-right*adjoint(right)
        chosen = acb_mat([[vectors[i,order[k]] for k in inside] for i in range(size)])
        projection = chosen*adjoint(chosen)
        positive(acb_mat([[projection[i,j]*kernel[j,i]-(required if i==j else 0)
                           for j in range(size)] for i in range(size)]))

    for n in (11429,11430,11431,11432,11433,2346312):
        center = acb.zeta_zero(n).imag
        assert center-arb(".005")>1
        for count,check in ((8,top_test),(64,charm_test)):
            for i in range(count):
                check(center+arb(2*i+1-count)/(200*count))
        print(n,"闭窗与汤川全盒检验通过",flush=True)


if __name__=="__main__":
    verify()
