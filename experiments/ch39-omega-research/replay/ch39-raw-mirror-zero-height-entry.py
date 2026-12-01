"""Raw mirror transmission along the fixed smooth-to-actual height direction."""

from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import os

for name in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
             "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

from flint import acb, acb_mat, arb, ctx
import numpy as np

ROOT = Path(__file__).resolve().parent
RAW_SHA = "eca61b7fc3a3ceb039d2fd76663dd72567e14bdb3d1ce7d4ebd852d2a9293db4"
NUMBER = 99596
CHORDS = (724, 804)


def hull(a, b):
    return arb(a).union(arb(b))


def pad(x):
    return arb(0, x.upper())


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


SPAN, STEPS = 8, 512
FAMILIES = range(3)
WEIGHTS = (3, 3, 1)


def adjoint_row(g, row, w, profile, rates):
    """Full feedback adjoint from all-strength-gauge-root-continuation, with mass tangent."""
    grid,events,samples,start_a,start_tr,yrows = profile
    pi = arb.pi()
    loop = 16*pi**2
    sm = g.flow["sm"]
    lam, r = list(row), [arb(0)]*3
    history = []
    for pos,(tail,dt,counts,inv,h,common) in enumerate(reversed(samples),1):
        # The gauge adjoint is signed; the three matrix adjoints use operator norms.
        def speed(lam, radii):
            gauge_rate = []
            for j in FAMILIES:
                gauge = dot(lam,[g.m0[i][j] for i in FAMILIES])
                gauge += sum(n*dot(lam,[m[i][j] for i in FAMILIES])
                             for n,m in zip(counts,g.m,strict=True))
                cross = sum(abs(sm["C"][f][j])*radii[f]*h[f] for f in FAMILIES)/(2*pi)
                gauge_rate.append((gauge+arb(0,cross.upper()))*inv[j]**2)
            trace_source = dot(h,radii)
            matrix_rate = []
            for f in FAMILIES:
                other = 1-f if f<2 else None
                bound = (6*h[f]+abs(common[f]))*radii[f]+2*WEIGHTS[f]*trace_source
                if other is not None:
                    bound += 3*h[other]*(radii[f]+radii[other])
                # The strength multiplier is at most one.
                matrix_rate.append(abs(dot(lam,[yrows[i][f] for i in FAMILIES]))+bound/loop)
            return gauge_rate, matrix_rate

        trial = [v+arb(0,(16*dt).upper()) for v in lam]
        trial_r = [(v+dt/8).upper() for v in r]
        v0, h0 = speed(trial,trial_r)
        assert all(abs(v)<16 for v in v0) and all(v<arb(1)/8 for v in h0)
        tube = [v+dt*arb(0).union(d) for v,d in zip(lam,v0,strict=True)]
        tube_r = [(v+dt*d).upper() for v,d in zip(r,h0,strict=True)]
        v1,h1 = speed(tube,tube_r)
        if tail:
            history.append((tube,inv))
        lam = [v+dt*d for v,d in zip(lam,v1,strict=True)]
        r = [(v+dt*d).upper() for v,d in zip(r,h1,strict=True)]
        if pos==STEPS:
            assert tail
            tail_lam, tail_r = lam[:], r[:]
    history.reverse()
    def response(q,event):
        lo = bisect_left(grid,event.lower())-1
        hi = bisect_right(grid,event.upper())-1
        assert 0<=lo<=hi<len(history)
        values = [dot(vector,[b+dot(m,inv) for b,m in zip(g.b[q],g.m[q],strict=True)])
                  for vector,inv in history[lo:hi+1]]
        return min(v.lower() for v in values).union(max(v.upper() for v in values))

    gradient = (0,5/(1+5*w),-5/(1-5*w),-1/(1-w)-4/(1+4*w),0)
    dw = sum(gradient[q]*sum(n*response(q,event) for event,n in events[q]) for q in (1,2,3))
    inv0 = [1/a for a in start_a]
    total = dot(WEIGHTS,start_tr)
    full_velocity = [-g.b0[i]-dot(g.m0[i],inv0)+arb(0).union(1)*dot(yrows[i],start_tr)
                     for i in FAMILIES]
    h_velocity = []
    for f in FAMILIES:
        other = start_tr[1-f] if f<2 else 0
        common = 2*(total-4*pi*dot(sm["C"][f],inv0))
        h_velocity.append(start_tr[f]*(3*(start_tr[f]+other)+abs(common))/loop)
    dl = dot(tail_lam,full_velocity)+arb(0,dot(tail_r,h_velocity).upper())
    ds = sum(12*rate*response(q,event) for q in range(5)
             for rate, (event, n) in zip(rates[q], events[q][9:18], strict=True))
    return dw, dl, ds



class Experiment:
    def __init__(self):
        path = ROOT / "ch39-raw-mirror-amplitude-gauge-meetings.py"
        assert sha256(path.read_bytes()).hexdigest() == RAW_SHA
        self.raw = raw = run_path(str(path))
        control = raw["load"]("uniform-square-three-meeting-energies")
        reps = raw["load"]("squared-tower-five-representations")
        self.refined = control["checked"]("refined-340-gauge")
        self.feedback = control["checked"]("light-yukawa-full-magnetic-rectangles")
        self.point = control["checked"]("light-yukawa-magnetic-targets")
        free = control["checked"]("free-reference-chiral-gauge")
        replica = control["checked"]("one-doubled-replica-full-feedback")
        self.gauge = replica["fixed_table_flow"](self.refined, free)
        ckm = control["checked"]("flavour-symmetry-gap")["ckm"]
        self.feedback["check_inputs"](self.gauge, self.point, ckm)
        self.model = free["same"]["load_model"]()
        native = self.gauge.charged["equal"]["native"]
        inertia = native["six"]["spectrum"].__globals__["finite"]["negative_inertia"]
        self.arcs = raw["ArcSpectrum"](self.model, inertia)
        angles = tuple(map(arb, self.feedback["CKM"]))
        mixing = ckm(*(a.sin() for a in angles[:3]), angles[3])
        self.mixing = np.array([[complex(x) for x in row] for row in mixing])
        self.mixing_ball = acb_mat(mixing)
        smooth_path = ROOT / "ch39-smooth-count-gauge-control.py"
        assert sha256(smooth_path.read_bytes()).hexdigest() == (
            "e53ccabf58bc339bce544cdce878c4e31757e6f1793950d8fb121b79dc2ba9b0")
        self.smooth = run_path(str(smooth_path))["smooth"](NUMBER)
        hardy_z = control["checked"]("four-high-magnetic-targets")["hardy_z"]
        self.height, zero = reps["height_certificate"](NUMBER, hardy_z)
        self.ref_height, ref_zero = reps["height_certificate"](35, hardy_z)
        self.drift = self.height-self.smooth
        self.frequency = {d: self.model["theta"](d)-self.model["theta"](244) for d in CHORDS}
        self.emit({"stage": "input", "smooth": raw["bounds"]([self.smooth]),
                   "actual": raw["bounds"]([self.height]), "drift": raw["bounds"]([self.drift]),
                   "zero": zero, "reference": ref_zero})
        self.ref_float = self.float_levels(self.ref_height)
        self.ref = self.point_levels(self.ref_height)
        self.cache = {}
        self.centers = {}
        self.residual_cache = {}
        self.continuation = raw["load"]("all-strength-gauge-root-continuation")
        self.ref_logs = [[e.log()/2-arb(32).log() for e in row] for row in self.ref]
        self.outer = (hull("-.45", "-.38"), hull("27.62", "29.94"))
        self.speed = {}
        self.curvature = {}
        for q in raw["CHARGES"]:
            row_speed = [arb(0) for _ in range(19)]
            row_curve = row_speed[:]
            for i, j, d, g in self.arcs.edges:
                if d in CHORDS:
                    angle = (16*self.arcs.weights[d]).sqrt()
                    rate = 2*q*self.frequency[d]*self.drift
                    gain = angle/angle.sin()*abs(g**q)*self.arcs.coefficients[d][q]
                    for k in (i, j):
                        row_speed[k] += gain*abs(rate)
                        row_curve[k] += gain*rate**2
            self.speed[q] = max(a.upper() for a in row_speed)
            self.curvature[q] = max(a.upper() for a in row_curve)

    def emit(self, record):
        self.raw["emit"](record)

    def float_levels(self, height):
        return [self.arcs.float_levels(self.arcs.links(height, q, raw=True))
                for q in self.raw["CHARGES"]]

    def point_levels(self, height):
        return [self.arcs.certify_levels(self.arcs.links(height, q, raw=True),
                                         self.arcs.float_levels(self.arcs.links(height, q, raw=True)))
                for q in self.raw["CHARGES"]]

    def at(self, s):
        return self.smooth+s*self.drift

    def cached_levels(self, s):
        key = s.str(60, more=True)
        if key not in self.cache:
            self.cache[key] = self.point_levels(self.at(s))
        return self.cache[key]

    def pencil(self, s, q, energy):
        links = self.arcs.links(self.at(s), q, raw=True)
        matrix = acb_mat(19, 19)
        for i, v in enumerate(self.arcs.potential):
            matrix[i, i] = v-energy
        coeff = {}
        for (i, j, d, _), link in zip(self.arcs.edges, links, strict=True):
            if d not in coeff:
                angle = (self.arcs.weights[d]*energy).sqrt()
                off = angle/angle.sin()
                coeff[d] = off*angle.cos(), off
            on, off = coeff[d]
            matrix[i, i] += on
            matrix[j, j] += on
            matrix[i, j] = -off*link
            matrix[j, i] = matrix[i, j].conjugate()
        return matrix

    def bands(self, lo, hi):
        if lo.str(60,more=True) == hi.str(60,more=True):
            return self.cached_levels(lo)
        center = (lo+hi)/2
        levels = []
        for j, q in enumerate(self.raw["CHARGES"]):
            a = self.cached_levels(lo)[j]
            b = self.cached_levels(hi)[j]
            c = self.cached_levels(center)[j]
            curvature = self.curvature[q]*(hi-lo)**2/8
            fallback = self.speed[q]*(hi-lo)/2
            bands = []
            for k, (left, right, mid) in enumerate(zip(a, b, c, strict=True)):
                limits = []
                for sign, tip, limit, rank in (
                    (1, min(left.lower(), right.lower()), (mid-fallback).lower(), 19-k),
                    (-1, max(left.upper(), right.upper()), (mid+fallback).upper(), k+1),
                ):
                    radius = max(2*curvature.upper(), abs(left.mid()-right.mid()).upper()/20,
                                 arb("1e-9"))
                    for _ in range(20):
                        energy = tip-sign*radius
                        if sign*(energy-limit) <= 0:
                            limits.append(limit)
                            break
                        matrix = self.pencil(center, q, energy)
                        _, columns = np.linalg.eigh(sign*np.array(matrix.tolist(), dtype=complex))
                        basis = acb_mat(columns[:, ::-1][:, :rank].tolist())
                        adjoint = basis.conjugate().transpose()
                        correction = adjoint*basis*curvature
                        projected = [adjoint*self.pencil(s, q, energy)*basis*sign-correction
                                     for s in (lo, hi)]
                        if all(self.arcs.inertia(p, [1]*rank, arb(0)) == 0 for p in projected):
                            limits.append(energy)
                            break
                        radius *= 2
                    else:
                        raise AssertionError("spectral radius search")
                bands.append(hull(*limits))
            assert all(0 < e < 16 for e in bands), (lo, hi, q, bands)
            levels.append(bands)
        return levels

    def mass_slopes(self, lo, hi, levels):
        center = (lo+hi)/2
        interval = hull(lo, hi)
        slopes = []
        for q, energies in zip(self.raw["CHARGES"], levels, strict=True):
            assert all(a < b for a, b in zip(energies, energies[1:]))
            links = self.arcs.links(self.at(interval), q, raw=True)
            rates = []
            for energy in energies:
                matrix = self.pencil(center, q, energy.mid())
                numeric = np.array(matrix.tolist(), dtype=complex)
                values, vectors = np.linalg.eigh(numeric)
                col = vectors[:, np.argmin(abs(values))]
                pivot = int(np.argmax(abs(col)))
                others = [i for i in range(19) if i != pivot]
                matrix = self.pencil(interval, q, energy)
                block = acb_mat([[matrix[i,j] for j in others] for i in others])
                guess = acb_mat([[complex(col[i]/col[pivot])] for i in others])
                precond = acb_mat(np.linalg.inv(numeric[np.ix_(others, others)]).tolist())
                error = acb_mat([[int(i == j) for j in range(18)]
                                  for i in range(18)]) - precond*block
                norm = max(sum(abs(error[i,j]).upper() for j in range(18)).upper()
                           for i in range(18))
                if not norm < 1:
                    rates.append(pad(self.speed[q])/(2*energy))
                    continue
                correction = precond*(acb_mat([[-matrix[i,pivot]] for i in others])-block*guess)
                radius = max(abs(correction[i,0]).upper() for i in range(18))/(1-norm)
                vector = [acb(1) for _ in range(19)]
                for k, i in enumerate(others):
                    err = pad(norm*radius)
                    vector[i] = guess[k,0]+correction[k,0]+acb(err, err)
                numerator = arb(0)
                denom = -sum(abs(z)**2 for z in vector)
                for (i,j,d,_), link in zip(self.arcs.edges, links, strict=True):
                    x = (self.arcs.weights[d]*energy).sqrt()
                    off = x/x.sin()
                    cosine = x.cos()
                    off_e = off*(1-off*cosine)/(2*energy)
                    on_e = (off*cosine-off**2)/(2*energy)
                    product = link*vector[i].conjugate()*vector[j]
                    denom += on_e*(abs(vector[i])**2+abs(vector[j])**2)-2*off_e*product.real
                    if d in CHORDS:
                        numerator += 4*off*q*self.frequency[d]*self.drift*product.imag
                if not denom < 0:
                    rates.append(pad(self.speed[q])/(2*energy))
                    continue
                rates.append(-numerator/denom/(2*energy))
            slopes.append(rates)
        return slopes

    def table(self, levels):
        logs = [[e.log()/2-arb(32).log() for e in row] for row in levels]
        return [r+12*v for r, v in zip(self.ref_logs, logs, strict=True)]

    def image(self, table, box):
        return self.feedback["parameter_image"](
            self.gauge, self.refined, self.point, table, None, None, box, arb(1))[0]

    def coefficients(self, a, h, beta, matrix, order):
        pi = arb.pi()
        c = self.gauge.flow["sm"]["C"]
        d = [[v/(32*pi**3) for v in row] for row in self.gauge.flow["sm"]["D"]]
        A, H, V, G = [a], [h], [], []
        id3 = acb_mat([[int(i == j) for j in range(3)] for i in range(3)])
        for k in range(order):
            inv = [1/a[i] if k == 0 else
                   -sum(A[j][i]*V[k-j][i] for j in range(1, k+1))/a[i]
                   for i in range(3)]
            V.append(inv)
            tr = [sum(H[k][f][i,i].real for i in range(3)) for f in range(3)]
            common = 3*(tr[0]+tr[1])+tr[2]
            G.append([arb(3)/2*(H[k][f]-H[k][1-f] if f<2 else H[k][f])
                      +id3*(common-4*pi*dot(c[f], inv)) for f in range(3)])
            A.append([(-int(k == 0)*beta[i]-dot(matrix[i], inv)+dot(d[i], tr))/(k+1)
                      for i in range(3)])
            H.append([sum((G[j][f]*H[k-j][f]+H[k-j][f]*G[j][f]
                           for j in range(k+1)), acb_mat(3,3))/(16*pi**2*(k+1))
                      for f in range(3)])
        return A, H

    def full_endpoint(self, table, w, length, order=13):
        # Events are ordered with certified disjoint time balls, with twelve
        # copies of each target event represented by its multiplicity.
        shifts = self.gauge.flow["mass_shifts"](w)
        events = sorted((length+mass+shifts[q],q,copies)
                        for q,row in enumerate(table)
                        for masses,copies in ((row[:9],1),(row[9:18],12))
                        for mass in masses)
        assert all(a[0] < b[0] for a,b in zip(events, events[1:])), "event ordering"
        a = list(self.gauge.source)
        h = [acb_mat([[arb(self.point["YUKAWA"][3*f+i])**2 if i==j else 0
                       for j in range(3)] for i in range(3)]) for f in range(3)]
        h[1] = self.mixing_ball*h[1]*self.mixing_ball.conjugate().transpose()
        beta = list(self.gauge.b0)
        matrix = [list(row) for row in self.gauge.m0]
        time = arb(0)
        for end,q,copies in [*events,(length,0,0)]:
            total = end-time
            assert total > 0
            steps = max(1, int((total.upper()*8).ceil().unique_fmpz()))
            dt = total/steps
            for _ in range(steps):
                # A closed tube for the entire step; strict Picard inclusion
                # ensures the Taylor remainder is evaluated on the true path.
                aw = [v+pad(40*dt) for v in a]
                hw = [acb_mat([[v[i,j]+acb(pad(dt),pad(dt)) for j in range(3)]
                               for i in range(3)]) for v in h]
                assert all(v>0 for v in aw)
                U,K = self.coefficients(aw, hw, beta, matrix, 1)
                assert all(abs(v)<40 for v in U[1])
                assert all(abs(v[i,j].real)<1 and abs(v[i,j].imag)<1
                           for v in K[1] for i in range(3) for j in range(3))
                aw = [v+dt*hull(0,d) for v,d in zip(a,U[1])]
                hw = [acb_mat([[v[i,j]+dt*acb(hull(0,d[i,j].real),
                                               hull(0,d[i,j].imag))
                               for j in range(3)] for i in range(3)])
                      for v,d in zip(h,K[1])]
                U,K = self.coefficients(aw, hw, beta, matrix, order+1)
                A,H = self.coefficients(a, h, beta, matrix, order)
                a = [sum(A[k][i]*dt**k for k in range(order+1))+U[-1][i]*dt**(order+1)
                     for i in range(3)]
                h = [sum((H[k][f]*dt**k for k in range(order+1)), acb_mat(3,3))
                     +K[-1][f]*dt**(order+1) for f in range(3)]
            beta = [v+copies*b for v,b in zip(beta,self.gauge.b[q],strict=True)]
            matrix = [[v+copies*b for v,b in zip(row,add,strict=True)]
                      for row,add in zip(matrix,self.gauge.m[q],strict=True)]
            time=end
        return a

    def variation(self, lo, hi, box, rows):
        levels = self.bands(lo, hi)
        table = self.table(levels)
        rates = self.mass_slopes(lo, hi, levels)
        profile = self.continuation["make_profile"](self.gauge, self.point, table, None, *box)
        return [adjoint_row(self.gauge, row, box[0], profile, rates) for row in rows]

    def global_jac(self, table, box):
        profile = self.continuation["make_profile"](self.gauge,self.point,table,None,*box)
        row0,row1 = self.gauge.rows
        jac = [self.continuation["adjoint_row"](self.gauge,row,box[0],profile)[0]
               for row in (row0,row1)]
        (a,b),(c,d) = jac
        return a<0 and d>0 and a*d-b*c<0, jac

    def gap(self):
        for q in self.raw["CHARGES"]:
            for energy, expected in ((arb(20000), 9),):
                diag = [v-energy for v in self.arcs.potential]
                radius = [arb(0) for _ in diag]
                for i,j,d,g in self.arcs.edges:
                    if energy == 0:
                        on = off = arb(1)
                    else:
                        x = (energy*self.arcs.weights[d]).sqrt()
                        assert 0 < x < arb.pi()
                        off = x/x.sin()
                        on = off*x.cos()
                    r = off*abs(g**q)*self.arcs.coefficients.get(d,{}).get(q,1)
                    diag[i] += on
                    diag[j] += on
                    radius[i] += r
                    radius[j] += r
                assert all(abs(v)>r for v,r in zip(diag,radius))
                assert sum(v<0 for v in diag)==expected
        self.emit({"stage":"uniform_heavy_gap","inertia_at_20000":9})

    def global_test(self):
        self.gap()
        all_bands = [self.bands(arb(k)/16,arb(k+1)/16) for k in range(16)]
        levels = [[hull(min(b[q][j].lower() for b in all_bands),
                        max(b[q][j].upper() for b in all_bands))
                   for j in range(9)] for q in range(5)]
        table = self.table(levels)
        count=0
        def visit(wlo,whi,llo,lhi,depth):
            nonlocal count
            count+=1
            box=(hull(wlo,whi),hull(llo,lhi))
            ok,jac=self.global_jac(table,box)
            if ok:
                return
            if depth>=9:
                raise AssertionError((box,jac))
            if 30*(whi-wlo)>lhi-llo:
                mid=(wlo+whi)/2
                visit(wlo,mid,llo,lhi,depth+1)
                visit(mid,whi,llo,lhi,depth+1)
            else:
                mid=(llo+lhi)/2
                visit(wlo,whi,llo,mid,depth+1)
                visit(wlo,whi,mid,lhi,depth+1)
        visit(*map(arb,("-.451","-.379","27.62","29.94")),0)
        self.emit({"stage":"global_p_matrix","cells":count})

    def test_variation(self, lo, hi):
        box = (hull("-.402", "-.398"), hull("28.22", "28.30"))
        jac = self.variation(lo, hi, box, self.gauge.rows)
        self.emit({"stage": "variation", "s": self.raw["bounds"]([lo, hi]),
                   "box": self.raw["bounds"](box), "jac": [self.raw["bounds"](row) for row in jac]})
        (a,b,e),(c,d,f) = jac
        slope = (b*f-d*e)/(a*d-b*c)
        self.emit({"stage": "w_slope", "slope": self.raw["bounds"]([slope])})

    def test_cell(self, lo, hi):
        table = self.table(self.bands(lo, hi))
        box = self.outer
        for _ in range(3):
            image = self.image(table, box)
            self.emit({"stage": "cell_test", "s": self.raw["bounds"]([lo, hi]),
                       "box": self.raw["bounds"](box), "image": self.raw["bounds"](image)})
            if not all(a.overlaps(b) for a,b in zip(box,image,strict=True)):
                return
            box = tuple(a.intersection(b) for a,b in zip(box,image,strict=True))
        profile = self.continuation["make_profile"](self.gauge, self.point, table, None, *box)
        jac = [self.continuation["adjoint_row"](self.gauge, row, box[0], profile)[0]
               for row in self.gauge.rows]
        self.emit({"stage": "cell_jac", "s": self.raw["bounds"]([lo, hi]),
                   "jac": [self.raw["bounds"](row) for row in jac]})

    def center(self, s):
        key = s.str(60,more=True)
        if key not in self.centers:
            response = self.raw["float_root"](self.gauge,self.point,self.mixing,
                                              self.ref_float,self.float_levels(self.at(s)),1)
            self.centers[key] = tuple(arb(float(x)) for x in response["parameters"])
        return self.centers[key]

    def exact_residual(self,s,center,table):
        key = s.str(60,more=True)
        if key not in self.residual_cache:
            self.residual_cache[key] = self.full_endpoint(table,*center)
        return self.residual_cache[key]

    def tube(self,lo,hi,*,widths=None,point_exact=False):
        mid = (lo+hi)/2
        center = self.center(mid)
        bands = self.bands(lo,hi)
        table = self.table(bands)
        midtable = self.table(self.cached_levels(mid))
        # Midpoint residual at fixed mass and parameters. Precondition using
        # a point matrix chosen from the pure-gauge Jacobian.
        jac = self.gauge.enclosure(midtable,None,*center,64)
        inverse = self.refined["preconditioner"](jac)
        assert inverse is not None
        rows = [tuple(dot(row,col) for col in zip(*self.gauge.rows,strict=True))
                for row in inverse]
        if point_exact:
            a = self.exact_residual(mid,center,midtable)
            residual = [dot(row,a) for row in rows]
        else:
            pure = self.gauge.taylor(midtable,None,*center)
            _, correction, _ = self.feedback["normalized_feedback"](
                self.gauge,self.point,midtable,None,center,rows,arb(1))
            residual = [dot(row,pure)+v for row,v in zip(rows,correction)]
        # Vary the mass table on a straight segment from the point table.
        changes = [[b-a for a,b in zip(c[9:18],v[9:18],strict=True)]
                   for c,v in zip(midtable,table,strict=True)]
        profile = self.continuation["make_profile"](self.gauge,self.point,table,None,*center)
        costs = [adjoint_row(self.gauge,row,center[0],profile,changes)[2] for row in rows]
        offsets = [a-b-c for a,b,c in zip(center,residual,costs,strict=True)]
        # The mass-variation costs cover the target; reference is identical
        # for every s. Fixed reference enclosure is already in the residual.
        for radius in widths or (".0001",".0003",".0008",".0015",".003",".005",".008"):
            radii = (arb(radius),16*arb(radius))
            box = tuple(v+pad(r) for v,r in zip(center,radii,strict=True))
            if not all(b.contains_interior(v) for b,v in zip(self.outer,box)):
                continue
            profile = self.continuation["make_profile"](self.gauge,self.point,table,None,*box)
            jacobian = [self.continuation["adjoint_row"](self.gauge,row,box[0],profile)[0]
                        for row in rows]
            defect = [[int(i==j)-v for j,v in enumerate(row)]
                      for i,row in enumerate(jacobian)]
            norm = max(sum(abs(v)*r for v,r in zip(row,radii,strict=True)).upper()/radii[i]
                       for i,row in enumerate(defect))
            if not norm < 1:
                continue
            image = [v+sum(d*pad(r) for d,r in zip(row,radii,strict=True))
                     for v,row in zip(offsets,defect,strict=True)]
            if not all(b.contains_interior(v) for b,v in zip(box,image,strict=True)):
                continue
            result = box
            for _ in range(5):
                im = [v+dot(row,[z-c for z,c in zip(result,center,strict=True)])
                      for v,row in zip(offsets,defect,strict=True)]
                result = tuple(a.intersection(b) for a,b in zip(result,im,strict=True))
            return result, norm
        return None

    def certify(self):
        self.global_test()
        transition = (arb(1)/2, arb(33)/64)
        crossing = (arb(520)/1024, arb(521)/1024)
        boundary = -arb(2)/5
        def valid(box):
            return -arb(9)/20 < box[0] and 12*self.gauge.log10 < box[1] < 13*self.gauge.log10
        accepted = []
        def cover(lo,hi,sign,depth=0):
            # Large cells are handled first. The subdivision limit bounds
            # the work while retaining both endpoints of every child.
            precise = (arb(".35")<hi and lo<arb(".7"))
            tube = self.tube(lo,hi,point_exact=precise,
                             widths=(".0002",".0007",".0015",".003",".006",".009"))
            if tube is not None:
                box,norm=tube
                if valid(box) and (sign==0 or sign*(box[0]-boundary)>0):
                    accepted.append((lo,hi,box))
                    self.emit({"stage":"closed_cell","s":self.raw["bounds"]([lo,hi]),
                               "w_side":sign,"root":self.raw["bounds"](box),
                               "contraction_upper":self.raw["bounds"]([norm])[0][1]})
                    return
            assert depth<12,(lo,hi,tube)
            mid=(lo+hi)/2
            cover(lo,mid,sign,depth+1)
            cover(mid,hi,sign,depth+1)
        starts=[arb(k)/16 for k in range(9)]
        for a,b in zip(starts,starts[1:]):
            cover(a,b,1)
        cover(*transition,0)
        starts=[transition[1]]+[arb(k)/16 for k in range(9,17)]
        for a,b in zip(starts,starts[1:]):
            cover(a,b,-1)
        local=[box for lo,hi,box in accepted if not (hi<transition[0] or lo>transition[1])]
        slope_box=tuple(hull(min(box[j].lower() for box in local),
                             max(box[j].upper() for box in local)) for j in range(2))
        slopes=[]
        def monotone(lo,hi,depth=0):
            jac=self.variation(lo,hi,slope_box,self.gauge.rows)
            (a,b,e),(c,d,f)=jac
            det=a*d-b*c
            if not det.contains(0):
                slope=(b*f-d*e)/det
                if slope<0:
                    slopes.append(slope)
                    return
            assert depth<8,(lo,hi,jac)
            mid=(lo+hi)/2
            monotone(lo,mid,depth+1)
            monotone(mid,hi,depth+1)
        # Closed cover, all Jacobians are full-feedback variations.
        for k in range(512,528):
            monotone(arb(k)/1024,arb(k+1)/1024)
        self.emit({"stage":"transition_monotone","s":self.raw["bounds"](transition),
                   "cells":len(slopes),"w_slope":self.raw["bounds"]([
                       hull(min(s.lower() for s in slopes),max(s.upper() for s in slopes))])})
        for s,sign in zip(crossing,(1,-1)):
            box,norm=self.tube(s,s,point_exact=True)
            assert sign*(box[0]-boundary)>0 and valid(box)
            self.emit({"stage":"crossing_end","s":self.raw["bounds"]([s]),
                       "root":self.raw["bounds"](box)})
        box,norm=self.tube(*crossing,point_exact=True)
        assert box[0].contains(boundary) and valid(box)
        height=hull(*(self.at(s) for s in crossing))
        angles=[]
        for d in CHORDS:
            raw_angle=height*self.frequency[d]
            turn=int((raw_angle.mid()/(2*arb.pi())).floor().unique_fmpz())
            angle=raw_angle-2*arb.pi()*turn
            assert 0<angle<2*arb.pi()
            angles.append(angle)
        self.emit({"stage":"entry","s_ticks_over_1024":[520,521],
                   "height_e12":self.raw["bounds"]([height])[0],
                   "original_clock_radians_e12":self.raw["bounds"](angles),
                   "original_clock_turns_e12":self.raw["bounds"]([a/(2*arb.pi()) for a in angles]),
                   "w":"-2/5","L_e12":self.raw["bounds"]([box[1]])[0],
                   "energy_GeV":self.raw["bounds"]([1000*box[1].exp()],1)[0],
                   "closed_cells":len(accepted),
                   "root_count":"0 for s<s*, 1 for s>=s*"})

    def magnetic(self):
        reps = self.raw["load"]("squared-tower-five-representations")
        scanner = reps["load"]("free-reference-candidate-magnetic-index")
        with ctx.workprec(128):
            data = scanner["prepare"]()
            from collections import Counter
            degree = Counter()
            for i,j,_,p,q in data[3]:
                degree[i] += abs(p)+abs(q)
                degree[j] += abs(p)+abs(q)
            degree = max(degree.values())
            assert degree==18
            base,error,coeff,links = data
            float_base = np.array(base.tolist(),dtype=complex)
            float_coeff = [np.array(v.tolist(),dtype=complex) for v in coeff]
            def angles(s):
                return tuple(self.at(s)*self.frequency[d] for d in CHORDS)
            def estimate(s):
                aa,bb = map(float,angles(s))
                mat=float_base.copy()
                for i,j,k,p,q in links:
                    hop=float_coeff[k]*(np.exp(1j*(p*aa+q*bb))-1)
                    mat[i:i+4,j:j+4]+=hop
                    mat[j:j+4,i:i+4]+=hop.conj().T
                eig=np.linalg.eigvalsh(mat)
                return int(np.sum(eig<0))-518,float(np.min(abs(eig)))
            for k in range(17):
                s=arb(k)/16
                index,gap=estimate(s)
                self.emit({"stage":"magnetic_float","s":str(k)+"/16","index":index,"gap":gap})
            def certified(lo,hi,depth=0):
                mid=(lo+hi)/2
                result=scanner["certify"](data,angles(mid))
                motion=degree*max(abs(self.frequency[d]*self.drift).upper() for d in CHORDS)*(hi-lo)/2
                if result["status"]=="invertible":
                    gap=arb(result["schur_ticks"])/10**12-motion
                    if gap>0:
                        full=1/(10+100*(20+400/gap))
                        self.emit({"stage":"magnetic_closed_cell",
                                   "s_e12":self.raw["bounds"]([lo,hi]),
                                   "index":result["I"],"center":result,
                                   "gap_schur_lower_e12":self.raw["bounds"]([gap])[0][0],
                                   "gap_wilson_lower_e12":self.raw["bounds"]([full])[0][0]})
                        return [result["I"]]
                assert lo<hi and depth<5,(lo,hi,result)
                return certified(lo,mid,depth+1)+certified(mid,hi,depth+1)
            certified(arb(0),arb(0))
            crossing=(arb(520)/1024,arb(521)/1024)
            indices=certified(*crossing)
            self.emit({"stage":"magnetic_at_gauge_entry","indices":sorted(set(indices))})
            certified(arb(1),arb(1))

    def screen(self, s):
        response = self.raw["float_root"](self.gauge, self.point, self.mixing, self.ref_float,
                                         self.float_levels(self.at(arb(s))), 1)
        self.emit({"stage": "float", "s": s, **response})
        return response["parameters"]


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--screen", action="store_true")
    parser.add_argument("--probe", nargs=2)
    parser.add_argument("--variation", nargs=2)
    parser.add_argument("--endpoint", nargs=3)
    parser.add_argument("--global-test", action="store_true")
    parser.add_argument("--tube", nargs=2)
    parser.add_argument("--certify", action="store_true")
    parser.add_argument("--magnetic", action="store_true")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    exp = Experiment()
    if args.magnetic:
        exp.magnetic()
    if args.certify:
        exp.certify()
    if args.tube:
        lo,hi = map(arb,args.tube)
        tube = exp.tube(lo,hi,point_exact=True)
        assert tube is not None
        box,norm=tube
        exp.emit({"stage":"tube","s":args.tube,"box":exp.raw["bounds"](box),
                  "contraction":exp.raw["bounds"]([norm])})
    if args.global_test:
        exp.global_test()
    if args.endpoint:
        s,w,l = map(arb,args.endpoint)
        table = exp.table(exp.cached_levels(s))
        v = exp.full_endpoint(table,w,l)
        exp.emit({"stage":"full_endpoint","s":args.endpoint[0],"A":exp.raw["bounds"](v),
                  "F":exp.raw["bounds"]([dot(row,v) for row in exp.gauge.rows])})
    if args.variation:
        exp.test_variation(*map(arb, args.variation))
    if args.probe:
        exp.test_cell(*map(arb, args.probe))
    if args.screen:
        for k in range(9):
            exp.screen(str(k/8))


if __name__ == "__main__":
    main()
