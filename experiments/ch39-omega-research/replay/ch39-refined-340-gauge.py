"""Refine the 340 free-reference gauge candidates with outward certificates."""

from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from collections import defaultdict
from functools import cache
from hashlib import sha256
from itertools import accumulate
import json
import os
from pathlib import Path
from runpy import run_path

for name in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
             "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

from flint import acb, acb_mat, arb, ctx
import numpy as np


ROOT = Path(__file__).resolve().parent
FILTER_SHA = "081db743b02a8d751a445476aea1433549e8c2ad3bb76eff5da98540f1981c9a"
CATALOGUE_SHA = "8e0a85050a1bd2e49fc8a5491ae745d93d535dbf89a18a508c5f00a5c76e2773"
INDICES = (
    94,801,1442,1546,1702,1809,1968,2077,2349,2461,2627,2740,3023,3077,3309,3364,3481,3947,
    4187,4786,4966,5118,5147,5271,5519,5578,5702,6012,6138,6168,6510,6638,6825,7141,7270,7399,
    7589,7780,8101,8231,8363,8424,8555,8718,9207,9864,9998,10060,10329,10392,10661,10859,10995,
    11058,11193,11529,11866,12002,12340,12404,12542,12679,13907,14390,14595,14735,14875,14941,
    15288,15428,16124,16332,16474,16681,16682,17670,18023,18090,18233,18377,18444,18942,19298,
    19442,19510,19655,19799,20012,20156,20190,20369,20728,20874,21087,21233,21593,22100,22135,
    22169,22315,22531,22824,23040,23551,23585,23984,24132,24314,24349,24497,24714,25011,25046,
    25081,25229,25596,25745,25963,26112,26331,26481,27069,27809,27959,28109,28330,28550,29144,
    29446,30192,30344,30566,30940,31315,31467,31691,31914,32219,32290,32443,32595,32596,33008,
    33044,33196,33350,33574,33728,33953,34178,34484,34710,35090,35243,35315,35777,36076,36230,
    36539,36611,36993,37302,37375,37757,37912,38678,39290,39446,39638,39831,40216,40371,40408,
    40600,40986,41143,41179,41216,41758,41952,42145,42302,42376,42533,42689,42726,42920,43150,
    43308,43464,43696,43853,44084,44242,44473,44705,44862,45057,45178,45799,46032,46190,46581,
    46971,47205,47521,47755,48146,48147,48540,48698,48773,48932,49091,49324,49559,49718,49878,
    50112,50346,50665,50740,50900,51059,51135,51295,51529,51887,52244,52715,53036,53432,53668,
    53829,53989,54263,54462,54622,54784,54859,55020,55095,55257,55417,55418,55815,55891,56052,
    56214,56451,56849,57172,57210,57248,57809,58047,58209,58447,58770,59171,59810,59972,60211,
    60373,60374,60411,60612,61013,61415,61779,61817,61980,62219,62382,62622,62623,62785,63188,
    63264,63265,63591,63831,63995,64562,64638,64802,65004,65206,65207,65447,65611,65851,66015,
    66420,66825,66990,67066,67231,67472,67636,67800,68283,68612,69019,69261,69426,69503,69910,
    70074,70075,70240,70482,70647,70686,70725,71054,71462,71706,72036,72114,72279,72356,72687,
    72852,73096,73339,73992,74158,74323,74567,74977,75309,75348,75553,75797,75963,76129,76168,
    76784,76951,
)
ROWS = ((115, -333, 218), (0, -1, 1))
REF_GRID = 128
SPAN = 8
LOWER_W = -arb(9)/20
UPPER_W = -arb(2)/5


def compact(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode("ascii")


def digest(value):
    return sha256(compact(value)).hexdigest()


def datasets(extension_path):
    filter_path = ROOT / "ch39-catalog-free-reference-gauge-filter.py"
    if filter_path.exists():
        assert sha256(filter_path.read_bytes()).hexdigest() == FILTER_SHA
    assert len(INDICES) == 340 and tuple(sorted(set(INDICES))) == INDICES
    assert digest(INDICES) == CATALOGUE_SHA
    zeros = run_path(str(ROOT / "ch39-free-reference-real-zero-candidates.py"))
    frozen = zeros["frozen_codes"]()
    if extension_path is None:
        extension, counts = zeros["extension_codes"]()
        assert counts == [72152, 77152]
        raw = b"".join(n.to_bytes(12, "big") for n in extension)
    else:
        raw = extension_path.read_bytes()
        extension = [int.from_bytes(raw[i:i+12], "big") for i in range(0, len(raw), 12)]
    assert len(raw) == 12*5000
    assert sha256(raw).hexdigest() == "845ab8056696d8f11d5fdd8d7128e34f872135925b8698263e564eb612ccf15b"
    return zeros["height_ball"], frozen + extension


def dot(x, y):
    return sum(a*b for a,b in zip(x, y, strict=True))


def ball_bounds(values):
    return [[v.lower().str(20), v.upper().str(20)] for v in values]


def approximate_spectra(model, tower, charges, turns):
    spectra = []
    for charge in charges:
        fixed, moving = tower["fixed_and_moving"](model, charge)
        base = np.array([[complex(fixed[i,j]) for j in range(9)] for i in range(9)])
        matrix = np.broadcast_to(base, (len(turns), 9, 9)).copy()
        phase = np.exp(2j*np.pi*charge*turns)
        for a, b, clock, weight in moving:
            matrix[:, a, a] += 1
            matrix[:, b, b] += 1
            matrix[:, a, b] = complex(weight)*phase[:,clock]
            matrix[:, b, a] = matrix[:, a, b].conj()
        spectra.append(np.log(np.linalg.eigvalsh(matrix))/2-np.log(32))
    return np.stack(spectra, axis=1)


class GaugeFlow:
    def __init__(self, free):
        self.free = free
        self.flow = free["flow"]
        self.charged = free["square"]["charged"]
        self.advance = free["square"]["equal"]["taylor"]["advance"]
        self.source = self.flow["source"]
        pi = self.flow["pi"]
        self.b0 = tuple(b/(2*pi) for b in self.flow["sm"]["BETA"])
        self.m0 = tuple(tuple(v/(8*pi**2) for v in row) for row in self.flow["sm"]["B"])
        self.b = tuple(tuple(v/(2*pi) for v in b) for b,_ in self.flow["species"])
        self.m = tuple(tuple(tuple(v/(8*pi**2) for v in row) for row in matrix)
                       for _,matrix in self.flow["species"])
        self.rows = tuple(tuple(arb(v)/divisor for v in row)
                          for row,divisor in zip(ROWS,(128,1),strict=True))
        self.probe = tuple(arb(v)/1000 for v in (36,28,33))
        self.weights = tuple(tuple(sum(row[i]*(b[i]+dot(m[i],self.probe)) for i in range(3))
                                   for b,m in zip(self.b,self.m,strict=True)) for row in self.rows)
        self.log10 = arb(10).log()
        self.window = ((-arb(9)/20).union(-arb(2)/5), (12*self.log10).union(13*self.log10))
        self.prefix_anchors = []
        previous = arb(0)
        value = list(self.source)
        self.negative_b0 = [-v for v in self.b0]
        self.negative_m0 = [[-v for v in row] for row in self.m0]
        for k in range(18):
            length = 12*self.log10-arb(1)/8+k*self.log10/16
            value = self.advance(value[:], length-SPAN-previous, self.negative_b0,
                                 self.negative_m0, 16)
            self.prefix_anchors.append((length, value))
            previous = length-SPAN
        assert all(b0+sum(min(arb(0),v) for v in row)/3 > 0 if i == 0 else
                   b0+sum(max(arb(0),v) for v in row)/3 < 0
                   for i,(b0,row) in enumerate(zip(self.b0,self.m0,strict=True)))

    def prefix(self, length):
        time, initial = next((t,v) for t,v in reversed(self.prefix_anchors) if t <= length)
        result = self.advance(initial[:],length-time,self.negative_b0,self.negative_m0,16)
        assert all(v > 3 for v in result)
        return result

    def approximate(self, target, ref, w, length):
        b0, m0, b, m = map(lambda v: np.array(v, dtype=float),(self.b0,self.m0,self.b,self.m))
        s = np.stack((np.zeros_like(w), np.log(abs(1+5*w)), np.log(abs(1-5*w)),
                      np.log(abs((1-w)/(1+4*w))), np.zeros_like(w)),axis=-1)[:,:,None]
        ta, ra = target+s, ref+s
        elapsed = ((length-SPAN)/32)[:,None]
        state = np.broadcast_to(np.array(self.source,dtype=float),(len(w),3)).copy()
        def sm(x):
            return -b0-(1/x)@m0.T
        for _ in range(32):
            k1 = sm(state)
            k2 = sm(state+elapsed*k1/2)
            k3 = sm(state+elapsed*k2/2)
            k4 = sm(state+elapsed*k3)
            state += elapsed*(k1+2*k2+2*k3+k4)/6
        obs = np.zeros((len(w),5))
        correction = np.zeros((len(w),3))
        steps = 64
        dt = SPAN/steps
        def exposure(z):
            return 12*np.maximum(z-ta,0).sum(axis=2)+np.maximum(z-ra,0).sum(axis=2)
        for k in range(steps):
            z = -SPAN+k*dt
            middle, right = exposure(z+dt/2), exposure(z+dt)
            left_inverse = 1/(state-(z+SPAN)*b0-obs@b+correction)
            first = (dt/2)*(left_inverse@m0.T)
            first += np.einsum("nq,qij,nj->ni", middle-obs,m,left_inverse)
            middle_inverse = 1/(state-(z+SPAN+dt/2)*b0-middle@b+correction-first)
            correction -= dt*(middle_inverse@m0.T)
            correction -= np.einsum("nq,qij,nj->ni",right-obs,m,middle_inverse)
            obs = right
        endpoint = state-SPAN*b0-obs@b+correction
        return endpoint@np.array(self.rows,dtype=float).T

    def guesses(self, model, tower, charges, samples, targets, refs):
        ref_spectra = approximate_spectra(model,tower,charges,samples)
        rscore = ref_spectra.sum(axis=2)
        projections = rscore@np.array(self.weights,dtype=float).T
        trial_refs = {35}
        for r in (projections[:,0],projections[:,1],projections[:,0]+.1*projections[:,1],
                  projections[:,0]-.1*projections[:,1]):
            order = np.argsort(r)
            trial_refs.update(refs[i] for i in (*order[:2],*order[-2:]))
        trial_refs = tuple(sorted(trial_refs))
        target_values = np.repeat(approximate_spectra(model,tower,charges,targets),
                                  len(trial_refs),axis=0)
        ref_values = np.tile(ref_spectra[np.array(trial_refs)-1],(len(targets),1,1))
        w = np.full(len(target_values),-.428)
        length = np.full(len(target_values),28.65)
        for k in range(5):
            f = self.approximate(target_values,ref_values,w,length)
            if k == 0:
                h = 1e-4
                jw = (self.approximate(target_values,ref_values,w+h,length)-f)/h
                jl = (self.approximate(target_values,ref_values,w,length+h)-f)/h
                det = jw[:,0]*jl[:,1]-jw[:,1]*jl[:,0]
            w = np.clip(w-(jl[:,1]*f[:,0]-jl[:,0]*f[:,1])/det, -.485,-.32)
            length = np.clip(length-(-jw[:,1]*f[:,0]+jw[:,0]*f[:,1])/det, 25,33)
        margins = np.minimum.reduce(((w+.45)*50,(-.4-w)*50,
                                     length-12*np.log(10),13*np.log(10)-length))
        arrays = [x.reshape(len(targets),len(trial_refs)) for x in (w,length,margins)]
        result = []
        for ws,ls,ms in zip(*arrays,strict=True):
            order = np.argsort(-ms)
            result.append([(trial_refs[i],float(ws[i]),float(ls[i]),float(ms[i]))
                           for i in order])
        return trial_refs,result

    def taylor(self, target, reference, w, length, resolution=16):
        """Strict component enclosure using early and late rounded schedules."""
        grid = 2**56
        initial = self.prefix(length)
        shifts = self.flow["mass_shifts"](w)
        bracket = []
        for endpoint, rounding in ((arb.lower,arb.floor),(arb.upper,arb.ceil)):
            schedule = defaultdict(list)
            for q,(tar,ref,shift) in enumerate(zip(target,reference,shifts,strict=True)):
                assert self.charged["high"]+shift > 0
                for masses,copies in ((tar,12),(ref,1)):
                    for mass in masses:
                        z = mass+shift
                        assert -SPAN < z < 0
                        tick = int(rounding(endpoint(z*grid)).unique_fmpz())
                        schedule[tick].append((q,copies))
            beta = self.negative_b0[:]
            matrix = [row[:] for row in self.negative_m0]
            previous = arb(-SPAN)
            state = initial[:]
            for tick, events in sorted(schedule.items()):
                time = arb(tick)/grid
                state = self.advance(state,time-previous,beta,matrix,resolution)
                for q,copies in events:
                    for i in range(3):
                        beta[i] -= copies*self.b[q][i]
                        for j in range(3):
                            matrix[i][j] -= copies*self.m[q][i][j]
                previous = time
            bracket.append(self.advance(state,-previous,beta,matrix,resolution))
        return tuple(a.union(b) for a,b in zip(*bracket,strict=True))

    def exposure(self, target, reference, w, steps):
        """Accumulated active times, bracketed before subtracting a step."""
        grid = [arb(k*SPAN)/steps-SPAN for k in range(steps+1)]
        shifts = self.flow["mass_shifts"](w)
        events = []
        bounds = []
        for tar,ref,shift in zip(target,reference,shifts,strict=True):
            assert self.charged["high"]+shift > 0
            ts = [(mass+shift,copies) for row,copies in ((tar,12),(ref,1)) for mass in row]
            assert len(ts) == 18 and all(-SPAN < t < 0 for t,_ in ts)
            events.append(ts)
            kernels = []
            for endpoint in (arb.upper,arb.lower):
                pairs = sorted((endpoint(t),copies) for t,copies in ts)
                times = [t for t,_ in pairs]
                counts = tuple(accumulate((n for _,n in pairs),initial=0))
                moments = tuple(accumulate((t*n for t,n in pairs),initial=arb(0)))
                curve = []
                for z in grid:
                    n = bisect_right(times,z)
                    curve.append((counts[n],counts[n]*z-moments[n]))
                kernels.append(curve)
            bounds.append(kernels)
        return grid,events,bounds

    def enclosure(self, target, reference, w, length, steps, *, reference_derivatives=False):
        left, right = self.prefix(length.lower()), self.prefix(length.upper())
        initial = [a.union(b) for a,b in zip(left,right,strict=True)]
        grid,events,bounds = self.exposure(target,reference,w,steps)
        dt = arb(SPAN)/steps
        correction = [arb(0) for _ in range(3)]
        samples = []
        for k in range(steps):
            counts = [arb(late[k][0]).union(early[k+1][0]) for late,early in bounds]
            total = [late[k][1].union(early[k+1][1]) for late,early in bounds]
            duration = [(late[k+1][1]-late[k][1]).union(early[k+1][1]-early[k][1])
                        for late,early in bounds]
            z = grid[k].union(grid[k+1])+SPAN
            center = [initial[i]-self.b0[i]*z-dot([b[i] for b in self.b],total)+correction[i]
                      for i in range(3)]
            wide = [v+arb(0,10*dt) for v in center]
            assert all(v > 3 for v in wide)
            inverse = [1/v for v in wide]
            rate = [abs(dot(self.m0[i],inverse)+dot(counts,[dot(m[i],inverse) for m in self.m]))
                    for i in range(3)]
            assert all(v < 10 for v in rate)
            gauge = [1/(v+arb(0,r.upper()*dt)) for v,r in zip(center,rate,strict=True)]
            for i in range(3):
                correction[i] -= dt*dot(self.m0[i],gauge)+dot(duration,[dot(m[i],gauge) for m in self.m])
            samples.append((counts,gauge))
        return self.sensitivity(w, initial, dt, grid, events, samples, reference_derivatives)

    def sensitivity(self, w, initial, dt, grid, events, samples, reference_derivatives):
        """Project derivatives before propagating them backwards through the tail."""
        gradient = (0,5/(1+5*w),-5/(1-5*w),-1/(1-w)-4/(1+4*w),0)
        prefix_velocity = [-b-dot(row,[1/v for v in initial])
                           for b,row in zip(self.b0,self.m0,strict=True)]
        result = []
        for row in self.rows:
            adjoint = list(row)
            history = []
            for counts,gauge in reversed(samples):
                all_matrices = (self.m0,*self.m)
                active = (arb(1),*counts)
                # Project each species first to retain cancellations in signed rows.
                def speed(vector):
                    return [dot(active,[dot(vector,[m[i][j] for i in range(3)])
                                       for m in all_matrices])*gauge[j]**2 for j in range(3)]
                padded = [v+arb(0,8*dt) for v in adjoint]
                rates = speed(padded)
                assert all(abs(v)<8 for v in rates)
                tube = [v+dt*arb(0).union(r) for v,r in zip(adjoint,rates,strict=True)]
                history.append((tube,gauge))
                adjoint = [v+dt*r for v,r in zip(adjoint,speed(tube),strict=True)]
            history.reverse()
            def mass_derivative(q,event):
                lo = bisect_left(grid,event.lower())-1
                hi = bisect_right(grid,event.upper())-1
                assert 0 <= lo <= hi < len(samples)
                response = [dot(lam,[b+dot(r,gauge) for b,r in zip(self.b[q],self.m[q],strict=True)])
                            for lam,gauge in history[lo:hi+1]]
                return hull(response)

            if reference_derivatives:
                result.append([[mass_derivative(q,event) for event,copies in species if copies == 1]
                               for q,species in enumerate(events)])
            else:
                w_slope = sum(gradient[q]*sum(copies*mass_derivative(q,event)
                                               for event,copies in events[q]) for q in (1,2,3))
                result.append((w_slope,dot(adjoint,prefix_velocity)))
        return tuple(result)

    def reference_taylor(self, target, reference, w, length, projection, baseline=None):
        """Enclose the effect of a whole reference torus around one fixed table."""
        if baseline is None:
            baseline = [[v.mid() for v in row] for row in reference]
        endpoint = self.taylor(target,baseline,w,length)
        slopes = self.enclosure(target,reference,w,length,128,reference_derivatives=True)
        logs = [sum(row) for row in baseline]
        displacement = [[a-b for a,b in zip(r,c,strict=True)]
                        for r,c in zip(reference,baseline,strict=True)]
        return tuple(dot(row,endpoint)+support-dot(weight,logs)
                     +sum(dot([d-f for d in ds],delta)
                          for f,ds,delta in zip(weight,derivative,displacement,strict=True))
                     for row,support,weight,derivative in zip(
                         self.rows,projection,self.weights,slopes,strict=True))

    def reference_support(self, model, bands):
        spectral = self.free["SpectralProjection"](model,bands,REF_GRID,self.weights)
        extent = [None,None]
        log32 = arb(32).log()
        for i in range(REF_GRID//2):
            for j in range(REF_GRID):
                result = spectral.cell(i,j,1)
                for k,value in enumerate(result):
                    if extent[k] is None:
                        extent[k] = [value.lower(),value.upper()]
                    else:
                        extent[k][0] = min(extent[k][0],value.lower())
                        extent[k][1] = max(extent[k][1],value.upper())
        return tuple(a.union(b)-9*log32*sum(weight)
                     for (a,b),weight in zip(extent,self.weights,strict=True))


def hull(values):
    values = tuple(values)
    return min(v.lower() for v in values).union(max(v.upper() for v in values))


def preconditioner(jac):
    a,b = (v.mid() for v in jac[0])
    c,d = (v.mid() for v in jac[1])
    det = a*d-b*c
    if det.contains(0):
        return None
    inverse = tuple(tuple(v.mid() for v in row) for row in ((d/det,-b/det),(-c/det,a/det)))
    u,v = inverse
    assert not (u[0]*v[1]-u[1]*v[0]).contains(0)
    return inverse


def newton(box, point, values, jac, inverse):
    matrix = tuple(tuple(int(i==j)-dot(row,[jac[0][j],jac[1][j]]) for j in range(2))
                   for i,row in enumerate(inverse))
    image = tuple(mid-dot(row,values)+dot(rem,[v-m for v,m in zip(box,point,strict=True)])
                  for mid,row,rem in zip(point,inverse,matrix,strict=True))
    return image,matrix


def witness(flow, target, reference, w, length):
    point = [arb(w),arb(length)]
    for _ in range(3):
        if not (LOWER_W < point[0] < UPPER_W and
                12*flow.log10 < point[1] < 13*flow.log10):
            return None
        end = flow.taylor(target,reference,*point)
        values = [dot(row,end) for row in flow.rows]
        radius = (arb("0.000015"),arb("0.00065"))
        box = tuple(mid+arb(0,r) for mid,r in zip(point,radius,strict=True))
        jac = flow.enclosure(target,reference,*box,128)
        inverse = preconditioner(jac)
        if inverse is None:
            return None
        image,matrix = newton(box,point,values,jac,inverse)
        if (LOWER_W < box[0] < UPPER_W and 12*flow.log10 < box[1] < 13*flow.log10 and
                all(b.contains_interior(v) for b,v in zip(box,image,strict=True))):
            actual_radii = [v.rad() for v in box]
            ratios = [sum(abs(m)*r for m,r in zip(row,actual_radii,strict=True))/scale
                      for row,scale in zip(matrix,actual_radii,strict=True)]
            return {"box":ball_bounds(box),"image":ball_bounds(image),
                    "contraction_upper":max(v.upper() for v in ratios).str(15)}
        point = [(mid-dot(row,values)).mid() for mid,row in zip(point,inverse,strict=True)]
    return None


def exclude(flow, target, reference, projection):
    pending = [(flow.window,0)]
    tested = 0
    certified = []
    while pending:
        box,depth = pending.pop()
        axis = None
        for _ in range(3):
            point = [v.mid() for v in box]
            jac = flow.enclosure(target,reference,*box,64)
            inverse = preconditioner(jac)
            if inverse is None:
                break
            values = flow.reference_taylor(target,reference,*point,projection)
            image,_ = newton(box,point,values,jac,inverse)
            tested += 1
            axis = next((k for k,(v,m) in enumerate(zip(box,image,strict=True))
                         if not v.overlaps(m)), None)
            if axis is not None:
                v,m = box[axis],image[axis]
                gap = max((v.lower()-m.upper()).lower(),(m.lower()-v.upper()).lower())
                assert gap > 0
                certified.append((axis,gap))
                break
            reduced = tuple(v.intersection(m) for v,m in zip(box,image,strict=True))
            stalled = all(v.rad() > u.rad()*arb(".9") for v,u in zip(reduced,box,strict=True))
            box = reduced
            if stalled:
                break
        if axis is not None:
            continue
        if depth >= 5 or tested >= 36:
            return None
        dimension = int(box[1].rad() > 32*box[0].rad())
        value = box[dimension]
        for half in (value.lower().union(value.mid()),value.mid().union(value.upper())):
            child = list(box)
            child[dimension] = half
            pending.append((tuple(child),depth+1))
    axis,gap = min(certified,key=lambda item:item[1])
    return {"boxes":tested,"eliminating_leaves":len(certified),"axis":("w","L")[axis],
            "minimum_gap_floor_e12":int((gap.lower()*10**12).floor().unique_fmpz())}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--extension-codes",type=Path,help="Reuse 5000 height codes with the pinned SHA-256")
    args = parser.parse_args()
    ctx.prec = 160
    ctx.threads = 1
    height_ball,codes = datasets(args.extension_codes)
    free = run_path(str(ROOT/"ch39-free-reference-chiral-gauge.py"))
    model = free["same"]["load_model"]()
    flow = GaugeFlow(free)
    tower,charges = free["tower"],free["CHARGES"]
    with ctx.workprec(192):
        slopes = [float(x/(2*arb.pi())) for x in
                  (model["theta"](724)-model["theta"](244),
                   model["theta"](804)-model["theta"](244))]
    refs = tuple(range(1,4097))
    turns = np.array([float(height_ball(codes[i-1]).mid()) for i in refs])[:,None]*slopes
    targets = np.array([float(height_ball(codes[i-1]).mid()) for i in INDICES])[:,None]*slopes
    trial,guesses = flow.guesses(model,tower,charges,turns,targets,refs)
    print("floating probe references",trial,"interior guesses",sum(g[0][3]>0 for g in guesses),flush=True)
    @cache
    def exact_spectra(index):
        height = height_ball(codes[index-1])
        if index in trial or index == 48067:
            zeta = acb.zeta_zero(index)
            assert zeta.real == arb(1)/2 and height.contains(zeta.imag)
        return flow.charged["phase_spectra"](model,model["phases"](height))

    # Positive control from the published fixed-reference model, outside the 340.
    control = witness(flow,exact_spectra(48067),exact_spectra(35),-.43761,28.70821)
    assert control is not None
    print("positive control 48067 / 35",compact(control).decode(),flush=True)

    roots = {}
    for n,g in zip(INDICES,guesses,strict=True):
        for ref,w,length,margin in g[:3]:
            if margin < 0.001:
                break
            result = witness(flow,exact_spectra(n),exact_spectra(ref),w,length)
            if result is not None:
                roots[n] = {"reference":ref,**result}
                print("root",n,compact(roots[n]).decode(),flush=True)
                break

    excluded = {}
    bands = tower["rank_bounds"](model)
    reference = [[a.union(b).log()/2-arb(32).log() for a,b in bands[q]] for q in charges]
    projection = flow.reference_support(model,bands)
    print("reference support",ball_bounds(projection),flush=True)
    for n in INDICES:
        if n not in roots:
            result = exclude(flow,exact_spectra(n),reference,projection)
            if result is not None:
                excluded[n] = result
                print("excluded",n,compact(result).decode(),flush=True)
    unresolved = sorted(set(INDICES)-roots.keys()-excluded.keys())
    assert not roots.keys() & excluded.keys()
    assert len(roots)+len(excluded)+len(unresolved)==340
    report = {"catalogue_sha256":CATALOGUE_SHA,"root_witnesses":roots,
              "all_reference_exclusions":excluded,"unresolved_indices":unresolved,
              "positive_control":{"target":48067,"reference":35,**control},
              "roots_sha256":digest(sorted(roots)),"exclusions_sha256":digest(sorted(excluded)),
              "unresolved_sha256":digest(unresolved)}
    print(compact(report).decode(),flush=True)


if __name__ == "__main__":
    main()
