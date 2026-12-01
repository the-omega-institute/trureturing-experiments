"""Certify the exclusion of the best explored free-reference phase family."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Assertions required")
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
# Paths and hashes from the 36 sources at bf85cb121c42f3b088cb2ead14bde5ebe00a6fc1.
SOURCE_DIGEST = "35ad26abe13b17fd6233cbba869fb280071c72d5b91652d29938c01b36d798e1"
loaded = {}


def load(path, *args, **kwargs):
    path = Path(path).resolve()
    name = path.relative_to(ROOT).as_posix()
    if name not in loaded:
        loaded[name] = sha256(path.read_bytes()).hexdigest()
    return run_path(str(path), *args, **kwargs)


def verify_sources():
    entries = (f"{name} {loaded[name]}" for name in sorted(loaded))
    assert sha256("\n".join(entries).encode()).hexdigest() == SOURCE_DIGEST


import runpy
runpy.run_path = load
same = load(ROOT / "ch39-self-reference-global-joint.py")
mag = load(ROOT / "ch39-fifth-root-index-torus.py")
square, tower, flow = (same[k] for k in ("square", "tower", "flow"))
closed = mag["closed"]
charges = (1, -4, 6, 2, -3)


def magnetic_base():
    ctx.prec = 128
    edges, sites = closed["paths"]()
    g5, coeff = mag["spin_coefficients"]()
    green = mag["green_compression"](sites, mag["powers"](mag["primitive13"](), 13), g5, coeff)
    base, error = mag["inverse_certificate"](green)
    del green
    print("magnetic inverse error", error.upper().str(12), flush=True)
    offset = {site: 4*i for i, site in enumerate(sites)}
    links = [(offset[x], offset[closed["shift"](x, closed["STEPS"][j])], j, p, q)
             for (x,j),(p,q) in edges.items()]
    slopes = [max(abs(p)+abs(q) for _,_,k,p,q in links if k == j) for j in range(5)]
    assert slopes == [3,3,2,2,5]
    return base, error, coeff, links


def magnetic_numeric(data, x):
    base, coeff, links = data
    matrix = base.copy()
    for i,j,k,p,q in links:
        hop = coeff[k]*(np.exp(1j*(p*x[0]+q*x[1]))-1)
        matrix[i:i+4,j:j+4] += hop
        matrix[j:j+4,i:i+4] += hop.conj().T
    values = np.linalg.eigvalsh(matrix)
    return int(np.count_nonzero(values < 0))-518, float(np.min(np.abs(values)))


def discrete_logs(model, angles):
    tables = []
    for charge in charges:
        fixed, moving = tower["fixed_and_moving"](model, charge)
        matrix = np.broadcast_to(np.array(fixed.tolist(), dtype=complex),
                                 (len(angles),9,9)).copy()
        for i,j,clock,v in moving:
            matrix[:,i,i] += 1
            matrix[:,j,j] += 1
            matrix[:,i,j] = complex(v)*np.exp(1j*charge*angles[:,clock])
            matrix[:,j,i] = matrix[:,i,j].conj()
        eigenvalues = np.linalg.eigvalsh(matrix)
        tables.append(np.log(eigenvalues)/2-np.log(32))
    return np.stack(tables, axis=1)


def numeric_flow(tables, w, length):
    source = np.array(list(map(float,flow["source"])))
    beta = -np.array(list(map(float,flow["sm"]["BETA"])))/(2*np.pi)
    matrix = -np.array(flow["sm"]["B"],dtype=float)/(8*np.pi**2)
    b = -np.array([x for x,_ in flow["species"]],dtype=float)/(2*np.pi)
    B = -np.array([x for _,x in flow["species"]],dtype=float)/(8*np.pi**2)
    shifts = np.log(np.abs([1,1+5*w,1-5*w,(1-w)/(1+4*w),1]))
    events = sorted((length+v+shifts[tag],tag) for tag,row in enumerate(tables) for v in row)
    last = 0
    for stop,tag in events+[(length,None)]:
        duration = stop-last
        assert duration >= 0
        steps = max(1,int(np.ceil(duration*8)))
        dt = duration/steps
        for _ in range(steps):
            k1 = beta+matrix@(1/source)
            k2 = beta+matrix@(1/(source+dt*k1/2))
            k3 = beta+matrix@(1/(source+dt*k2/2))
            k4 = beta+matrix@(1/(source+dt*k3))
            source += dt*(k1+2*k2+2*k3+k4)/6
        if tag is not None:
            beta += b[tag]
            matrix += B[tag]
        last = stop
    return source[[0,2]]-source[1]


def root_numeric(target, reference, start=(-.425,28.8)):
    tables = np.concatenate([reference,np.tile(target,(1,12))],axis=1)
    point = np.array(start)
    for _ in range(5):
        f = numeric_flow(tables,*point)
        derivative = np.column_stack([(numeric_flow(tables,*(point+dx))-f)/step
                                      for dx,step in ((np.array([1e-5,0]),1e-5),
                                                      (np.array([0,1e-4]),1e-4))])
        point -= np.linalg.solve(derivative,f)
        if not (-.49 < point[0] < -.36 and 25 < point[1] < 33):
            break
        if np.max(np.abs(f)) < 1e-7:
            break
    return point


def screen(model, size):
    # Freeze two-loop inverse couplings at a representative value for screening only.
    rows = np.array([[115,-333,218],[1,-1,0]])
    beta = np.array([x for x,_ in flow["species"]],dtype=float)
    B = np.array([x for _,x in flow["species"]],dtype=float)
    weights = (rows@beta.T)/(2*np.pi)+np.einsum("ij,qjk,k->iq",rows,B,[.036,.028,.033])/(8*np.pi**2)
    source = rows @ np.array(list(map(float,flow["source"])))
    sm = rows@np.array(list(map(float,flow["sm"]["BETA"])))/(2*np.pi)
    def shift(w):
        return np.log(np.abs(np.stack([np.ones_like(w),1+5*w,1-5*w,
                                        (1-w)/(1+4*w),np.ones_like(w)],axis=-1)))
    fixed = np.array([[float(model["phases"](acb.zeta_zero(label).imag)[key].arg())
                       for key in square["keys"]] for label in (48067,35)])
    known = discrete_logs(model,fixed)
    known_w, known_L = -.43753266019,28.7084682767
    residual = -(source-sm*known_L+weights@(12*known[0].sum(axis=1)+known[1].sum(axis=1)
                                           +117*shift(np.array(known_w))))
    ws = np.linspace(-.50,-.35,4097)
    shifts = 117*shift(ws)@weights.T
    # First row has zero standard-model one-loop scale slope.
    assert abs(sm[0]) < 1e-12
    order = np.argsort(shifts[:,0])
    coords = np.array(list(product(range(size//2),range(size))))
    angles = (coords+.5)*2*np.pi/size
    logs = discrete_logs(model,angles)
    ref = angles[::1] if size <= 64 else np.array(list(product(range(32),range(64))))*2*np.pi/64
    ref_logs = discrete_logs(model,ref)
    spectra = logs.sum(axis=2)@weights.T
    ref_spectra = ref_logs.sum(axis=2)@weights.T
    rows_out = []
    for i,(a,b) in enumerate(spectra):
        total = np.array([a,b])*12+ref_spectra+source+residual
        w = np.interp(-total[:,0],shifts[order,0],ws[order])
        length = (total[:,1]+117*shift(w)@weights[1])/sm[1]
        # Positive score means inside the approximate window; distance scaled by window width.
        score = np.minimum.reduce([(w+.45)/.05,(-.40-w)/.05,
                                   (length-12*np.log(10))/np.log(10),
                                   (13*np.log(10)-length)/np.log(10)])
        best = int(np.argmax(score))
        rows_out.append((float(score[best]),i,best))
    rows_out.sort(reverse=True)
    return angles, logs, ref, ref_logs, rows_out


def search(model, size, limit):
    angles, logs, ref, ref_logs, ordered = screen(model,size)
    protected = same["magnetic_cover"](256)
    # Exclude points strictly inside previously certified net-zero cover.
    pairs = [(score,i,j) for score,i,j in ordered
             if tuple(np.floor(angles[i]*256/(2*np.pi)).astype(int)) not in protected]
    print("screen", size, "inside approx window",sum(score>0 for score,_,_ in ordered),
          "best outside prior zero cover",[(s,angles[i].tolist(),ref[j].tolist()) for s,i,j in pairs[:8]],flush=True)
    data = magnetic_base()
    approx = (np.array(data[0].tolist(),dtype=complex),
              [np.array(c.tolist(),dtype=complex) for c in data[2]],data[3])
    for n,(score,i,j) in enumerate(pairs[:limit]):
        index,gap = magnetic_numeric(approx,angles[i])
        if n < 12 or index != 0 or n%20 == 0:
            print("screened",n,score,"x",angles[i].tolist(),"y",ref[j].tolist(),
                  "I",index,"gap",gap,flush=True)
        if index != 0 or n < 4:
            w,L = root_numeric(logs[i],ref_logs[j])
            print("numerical root",float(w),float(L),flush=True)
        if index == 3:
            print("net-three candidate",angles[i].tolist(),ref[j].tolist(),flush=True)
            if -.45 < w < -.4 and 12*np.log(10) < L < 13*np.log(10):
                break


def certify_magnetic(data, center, radius):
    base,error,coeff,links = data
    free,free_gap = closed["prior"]["inertia_gap"](base)
    assert free == [518,518] and free_gap > error
    matrix = base*1
    for i,j,k,p,q in links:
        hop = coeff[k]*(acb(0,p*center[0]+q*center[1]).exp()-1)
        for a,b in product(range(4),repeat=2):
            matrix[i+a,j+b] += hop[a,b]
            matrix[j+b,i+a] += hop[a,b].conjugate()
    inertia,gap = closed["prior"]["inertia_gap"](matrix)
    margin = gap-error-30*radius
    assert margin > 0
    print("strict magnetic certificate", inertia, "index", inertia[0]-518,
          "half-width", radius.str(12), "Schur gap >",margin.lower().str(15),flush=True)
    return inertia[0]-518, margin


def phase_tables(model, center, radius):
    degrees = [0]*19
    for i,j,d,_ in model["edges"]:
        if d in square["keys"]:
            degrees[i] += 1
            degrees[j] += 1
    phases = {k:acb(0,a).exp() for k,a in zip(square["keys"],center,strict=True)}
    return [[e.log()/2-arb(32).log() for e in square["squared_levels"](
             model,phases,radius,degrees,q)] for q in charges]


# Exact decimal radians, chosen from the coarse numerical screening near
# (pi/2,3*pi/2). The target half-width is in both angular coordinates.
TARGET = ("1.5462526341887264","4.6878452877785195")
TARGET_RADIUS = ".00001"
REFERENCE_RADIUS = ".01"


def verify(model):
    data = magnetic_base()
    x = tuple(map(arb,TARGET))
    radius = arb(TARGET_RADIUS)
    index,margin = certify_magnetic(data,x,radius)
    assert index == 3 and margin > arb(".00069999")
    del data
    ctx.prec = 160
    target = phase_tables(model,x,radius)
    reference_centers = ((arb(0),arb.pi()), (arb.pi(),arb(0)))
    results = []
    for y in reference_centers:
        reference = phase_tables(model,y,arb(REFERENCE_RADIUS))
        tables = [r+12*t for r,t in zip(reference,target,strict=True)]
        assert all(len(row)==117 for row in tables)
        classification = square["decade"]["classify"](tables,None)
        assert classification[1] == 0 and classification[0]>0
        results.append(classification)
        print("all-window classification", [a.str(15) for a in y],
              classification,flush=True)
    print(json.dumps({"target_center_exact_radians":TARGET,
                      "target_radius":TARGET_RADIUS,
                      "reference_centers_in_pi_units":[[0,1],[1,0]],
                      "reference_radius":REFERENCE_RADIUS,
                      "magnetic_index":index,"schur_gap_strict_lower":"0.00069999",
                      "full_window_classification":results,
                      "dependency_files":len(loaded)},sort_keys=True),flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--search",action="store_true",help="Exploratory numerical screening only")
    parser.add_argument("--size",type=int,default=128)
    parser.add_argument("--limit",type=int,default=120)
    args = parser.parse_args()
    verify_sources()
    model = same["load_model"]()
    if args.search:
        search(model,args.size,args.limit)
    else:
        verify(model)
    verify_sources()


if __name__ == "__main__":
    main()
