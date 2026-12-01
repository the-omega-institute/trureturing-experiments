"""Post-publication readout of the frozen 256 raw-mirror height forecasts."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import os
import time

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
FORECAST = ROOT / "ch39-raw-mirror-forward-256-forecast.json"
SCORER = ROOT / "ch39-raw-mirror-forward-256-forecast.py"
NEIGHBORS = ROOT / "ch39-raw-mirror-neighboring-zeros-and-primes.py"
SOURCES = {
    FORECAST: "e12cfc131fed7c84af043fc57d483af2db9971bf6b663bc461ebf2d07383cafc",
    SCORER: "50a8b5b2ab39aea6d2bcc065f0e60ade6ec3f18d0dc173a56d829cd6c08f05b7",
    NEIGHBORS: "4dbecc124ea4d3a7ca9f0abe692356d118728a3252d90d942cf28f209b23149d",
}
SCALE = 2**40
MODES = ("actual", "g", "H", "R")


def compact(record):
    return json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False)


def emit(record):
    print(compact(record), flush=True)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def cell(word):
    return arb(word)/SCALE + arb(0, arb(1)/(2*SCALE))


def certified_word(index, hardy_z):
    with ctx.workprec(192):
        zero = acb.zeta_zero(index)
        assert zero.real == arb(1)/2
        height = zero.imag
        code = int((height*SCALE + arb(1)/2).floor().unique_fmpz())
        left, right = (arb(2*code+d)/(2*SCALE) for d in (-1, 1))
        assert left < height < right
        counts = [int(x.zeta_nzeros().unique_fmpz()) for x in (left, right)]
        assert counts == [index-1, index]
        signs = [hardy_z(x) for x in (left, right)]
        assert signs[0] < 0 < signs[1] or signs[1] < 0 < signs[0]
        return code, {"n": index, "word": code, "cut_ticks_2^-41": [2*code-1, 2*code+1],
                      "counts": counts, "hardy_z_signs": [1 if v > 0 else -1 for v in signs],
                      "height": height.str(45, more=True)}


def coarse_spectrum(arcs, charges, height, *, extended=False):
    # A wider rank bracket is adequate for the inexpensive necessary condition.
    spectra = []
    for charge in charges:
        links = arcs.links(height, charge, raw=True)
        guesses = arcs.float_levels(links)
        assert arcs.count(arb(0), links) == 0
        assert arcs.count(arb(20000), links) == 9
        row = []
        for rank, guess in enumerate(guesses):
            radii = ("1e-7", "1e-6", "1e-5", "1e-4")
            if extended:
                radii += ("1e-3",)
            for radius in radii:
                lo, hi = (arb(guess)-arb(radius)).mid(), (arb(guess)+arb(radius)).mid()
                try:
                    assert (arcs.count(lo, links), arcs.count(hi, links)) == (rank, rank+1)
                    break
                except AssertionError:
                    continue
            else:
                raise ArithmeticError(f"uncertified spectral rank {rank} of charge {charge}")
            level = lo.union(hi)
            assert 0 < level < 16 and (not row or row[-1] < level)
            row.append(level)
        spectra.append(row)
    return spectra


def projected_screen(gauge, point, table, box, steps):
    """Direct interval integral of the signed first gauge row at t=1.

    Same rate/tube bounds as make_profile in the continuation certificate.
    Project before integration to retain cancellations; bound the explicit
    one-loop endpoint analytically using a monotone mass-shift combination.
    """
    w, length = box
    row = gauge.rows[0]
    pi = arb.pi()
    sm = gauge.flow["sm"]
    yrows = [[v/(32*pi**3) for v in r] for r in sm["D"]]
    matrices = (gauge.m0, *gauge.m)
    projection = [[dot(row, col) for col in zip(*matrix)] for matrix in matrices]
    yprojection = [dot(row, col) for col in zip(*yrows)]
    grid, _, exposures = gauge.exposure(table, None, w, steps)
    correction = [arb(0)]*3
    projected = arb(0)
    logs = [2*arb(y).log() for y in point["YUKAWA"]]
    minimum = min(gauge.source).lower()
    for tail in (False, True):
        dt = (arb(8) if tail else length-8)/steps
        for k in range(steps):
            if tail:
                elapsed = length+grid[k].union(grid[k+1])
                counts = [arb(late[k][0]).union(early[k+1][0]) for late, early in exposures]
                exposure = [late[k][1].union(early[k+1][1]) for late, early in exposures]
            else:
                elapsed = arb(k).union(k+1)*dt
                counts = exposure = [arb(0)]*5
            center = [a-b*elapsed-sum(br[i]*e for br,e in zip(gauge.b, exposure, strict=True))
                      +correction[i] for i,(a,b) in enumerate(zip(gauge.source,gauge.b0,strict=True))]
            wide = [a+arb(0,(11*dt).upper()) for a in center]
            minimum = min(minimum, *(a.lower() for a in wide))
            assert minimum > 3
            inv = [1/a for a in wide]
            powers = [(y+arb(0,(dt/2).upper())).exp() for y in logs]
            traces = [sum(powers[i:i+3]) for i in (0,3,6)]
            trace = 3*(traces[0]+traces[1])+traces[2]
            common = [2*(trace-4*pi*dot(r,inv)) for r in sm["C"]]
            active = [arb(1), *counts]
            rates = [-sum(n*dot(m[i],inv) for n,m in zip(active,matrices,strict=True))
                     +dot(yrows[i],traces) for i in range(3)]
            dy = []
            for family in range(3):
                other = arb(0).union(traces[1-family].upper()) if family < 2 else 0
                dy.extend((3*(v-other)+common[family])/(16*pi**2)
                          for v in powers[3*family:3*family+3])
            assert all(abs(v)<11 for v in rates) and all(abs(v)<arb(1)/2 for v in dy)
            correction = [v+dt*r for v,r in zip(correction,rates,strict=True)]
            projected += dt*(-dot(active,[dot(m,inv) for m in projection])+dot(yprojection,traces))
            logs = [v+dt*r for v,r in zip(logs,dy,strict=True)]
    weights = [dot(row,b) for b in gauge.b]
    gradient = (0, 5/(1+5*w), -5/(1-5*w), -1/(1-w)-4/(1+4*w), 0)
    derivative = dot(weights, gradient)
    shifts = gauge.flow["mass_shifts"]
    if derivative > 0 or derivative < 0:
        shift = dot(weights,shifts(w.lower())).union(dot(weights,shifts(w.upper())))
    else:
        shift = dot(weights,shifts(w))
    one_loop = (dot(row,gauge.source)-dot(row,gauge.b0)*length
                +dot(weights,[sum(t) for t in table])+117*shift)
    return one_loop+projected, {"steps_per_segment": steps, "row_e12": raw_bounds(row),
                               "one_loop_e12": raw_bounds([one_loop])[0],
                               "correction_e12": raw_bounds([projected])[0],
                               "residual_e12": raw_bounds([one_loop+projected])[0],
                               "minimum_inverse_alpha_lower_e12": raw_bounds([minimum])[0][0]}


def raw_bounds(values):
    return [[int((v*10**12).lower().floor().unique_fmpz()),
             int((v*10**12).upper().ceil().unique_fmpz())] for v in values]


def gauge_proof(raw, gauge, refined, feedback, point, table, *, box=None):
    strength = arb(1)
    def image_for(box,t):
        return feedback["parameter_image"](gauge,refined,point,table,None,None,box,t)

    try:
        outer, coverage = raw["constrain_roots"](gauge.window if box is None else box,image_for,strength,rounds=5)
    except (AssertionError, ValueError, ArithmeticError) as error:
        return {"count": None, "reason": str(error), "stage": "full_window_image"}
    if outer is None:
        return {"count": 0, "closed_window": coverage}
    proof = {"closed_window": coverage}
    # The old 99596 local box is not used. Find a box inside the original
    # closed window from this input's own root enclosure. Strict inward
    # image proves existence for each height in its cell by Brouwer.
    for padding in ("1", "2", "4"):
        p = arb(padding)
        margins = (p*arb(".001"), p*arb(".02"))
        limits = ((-arb(9)/20,-arb(2)/5),(12*gauge.log10,13*gauge.log10))
        faces = [(max(lo.upper(),(v.lower()-margin).lower()),
                  min(hi.lower(),(v.upper()+margin).upper()))
                 for (lo,hi),v,margin in zip(limits,outer,margins,strict=True)]
        local = tuple(lo.union(hi) for lo,hi in faces)
        try:
            image, report = image_for(local,strength)
        except (AssertionError, ValueError, ArithmeticError):
            continue
        inward = [min((v.lower()-lo).lower(),(hi-v.upper()).lower())
                  for (lo,hi),v in zip(faces,image,strict=True)]
        # Ball rounding can enlarge local slightly; test the exact
        # outward image against the certified interior parameter faces.
        if all(m>0 for m in inward):
            proof["inward"] = {"box_e12": raw_bounds(local), "image": report,
                               "margins_lower_e12": [raw_bounds([m])[0][0] for m in inward]}
            return {"count": 1, **proof}
    return {"count": None, "reason": "no separated image or inward box", **proof}


def split_gauge_proof(raw, gauge, refined, feedback, point, table):
    """A finer integration and bounded closed-box subdivision of unresolved inputs."""
    integrator = feedback["normalized_feedback"].__globals__
    old_steps = integrator["STEPS"]
    integrator["STEPS"] = 2048
    history = []
    pending = [(gauge.window, 0)]
    unresolved = 0
    try:
        while pending and len(history) < 24:
            box, depth = pending.pop()
            proof = gauge_proof(raw,gauge,refined,feedback,point,table,box=box)
            history.append({"input_box_e12":raw_bounds(box),"depth":depth,**proof})
            if proof["count"] == 1:
                return {"count":1,"method":"refined_parameter_image",
                        "steps_per_segment":2048,"boxes":history}
            if proof["count"] == 0:
                continue
            if depth >= 5:
                unresolved += 1
                continue
            remaining = proof.get("closed_window",{}).get("all_roots_e12")
            if remaining is not None:
                box = tuple(v.intersection((arb(lo)/10**12).union(arb(hi)/10**12))
                            for v,(lo,hi) in zip(box,remaining,strict=True))
            axis = max(range(2),key=lambda j:box[j].rad()/(gauge.window[j].rad()))
            interval = box[axis]
            for half in (interval.lower().union(interval.mid()),
                         interval.mid().union(interval.upper())):
                child = list(box)
                child[axis] = half.intersection(interval)
                pending.append((tuple(child),depth+1))
        unresolved += len(pending)
        return {"count":None if unresolved else 0,"method":"refined_parameter_image",
                "steps_per_segment":2048,"boxes":history,"unresolved_boxes":unresolved}
    finally:
        integrator["STEPS"] = old_steps


def setup():
    for path, expected in SOURCES.items():
        assert sha256(path.read_bytes()).hexdigest() == expected, str(path)
    ctx.prec,ctx.threads = 160,1
    score = run_path(str(SCORER))
    neighbors = run_path(str(NEIGHBORS))
    raw = run_path(str(neighbors["checked_path"]("raw-mirror-amplitude-gauge-meetings")))
    reps = raw["load"]("squared-tower-five-representations")
    checked = raw["load"]("uniform-square-three-meeting-energies")["checked"]
    refined = checked("refined-340-gauge")
    feedback = checked("light-yukawa-full-magnetic-rectangles")
    point = checked("light-yukawa-magnetic-targets")
    free = checked("free-reference-chiral-gauge")
    gauge = checked("one-doubled-replica-full-feedback")["fixed_table_flow"](refined,free)
    feedback["check_inputs"](gauge,point,checked("flavour-symmetry-gap")["ckm"])
    hardy_z = checked("four-high-magnetic-targets")["hardy_z"]
    assert gauge.charged["charges"] == raw["CHARGES"]
    assert gauge.charged["high"].overlaps(arb(raw["HEAVY_TEST"]).log()/2-arb(32).log())
    model = free["same"]["load_model"]()
    native = gauge.charged["equal"]["native"]
    inertia = native["six"]["spectrum"].__globals__["finite"]["negative_inertia"]
    arcs = raw["ArcSpectrum"](model,inertia)
    slopes = tuple(model["theta"](d)-model["theta"](244) for d in (724,804))
    actual, zero = reps["height_certificate"](35,hardy_z)
    levels = neighbors["spectrum"](arcs,raw["CHARGES"],actual)
    reference_logs = neighbors["log_levels"](levels)
    return score,neighbors,raw,reps,refined,feedback,point,gauge,hardy_z,arcs,slopes,reference_logs,zero


def read_one(n, mode, word, setup_data, magnetic, *, extended=False):
    score,neighbors,raw,reps,refined,feedback,point,gauge,hardy_z,arcs,slopes,reference,zero = setup_data
    height = cell(word)
    row = {"stage":"readout","n":n,"mode":mode,"word":word}
    try:
        levels = coarse_spectrum(arcs,raw["CHARGES"],height,extended=extended)
        table,thresholds = raw["threshold_table"](gauge,reference,neighbors["log_levels"](levels))
        evidence = { "levels_e12":[raw_bounds(v) for v in levels],"thresholds":thresholds}
        proof = None
        for steps in (128,256,512):
            try:
                residual,screen = projected_screen(gauge,point,table,gauge.window,steps)
                evidence["screen"] = screen
                if not residual.contains(0):
                    proof = {"count":0,"method":"projected_full_window"}
                    break
            except (AssertionError, ValueError, ArithmeticError):
                continue
        if proof is None:
            proof = (split_gauge_proof if extended else gauge_proof)(raw,gauge,refined,feedback,point,table)
        row.update(evidence,**proof)
    except (AssertionError,ValueError,ArithmeticError) as error:
        row.update(count=None,reason=f"spectrum or gauge: {error}")
    count = row["count"]
    joint = 0 if count == 0 else None
    if count == 1:
        with ctx.workprec(128):
            if not magnetic:
                scanner = reps["load"]("free-reference-candidate-magnetic-index")
                magnetic[:] = [scanner, scanner["prepare"]()]
            scanner, prepared = magnetic
            cert = scanner["certify"](prepared,tuple(s*height for s in slopes))
            if cert["status"] == "invertible":
                index = cert["I"]
                half = reps["HALF_DIMENSION"]
                assert cert["negative"]-518 == index == 518-cert["positive"]
                cert["wilson_inertia_zero_negative_positive"] = [0,half+index,half-index]
                joint = int(index == 3)
            row["magnetic"] = cert
    row["joint"] = joint
    return row


def refine_pending(pending,truths,reads,setup_data,magnetic):
    for old in pending:
        n, mode, word = old["n"], old["mode"], old["word"]
        row = read_one(n,mode,word,setup_data,magnetic,extended=True)
        row["stage"] = "refinement"
        row["first_pass_reason"] = old.get("reason")
        # Preserve an already certified window if only the magnetic step was unresolved.
        assert old["count"] is None or row["count"] == old["count"]
        emit(row)
        offset = n-131073
        labels = [row["count"],row["joint"]]
        if mode == "actual":
            truths[offset][2:] = labels
        else:
            reads[offset][MODES.index(mode)] = labels
        emit({"stage":"refined_row","truth":truths[offset],"readout":reads[offset]})


def resume_first_pass(output, previous):
    # Resume only a completed original 256-row calculation. The saved first
    # pass is retained verbatim; refinement is identical to a fresh replay.
    started = time.monotonic()
    setup_data = setup()
    score = setup_data[0]
    _, forecasts = score["load_rows"](FORECAST,"forecast",4)
    rows = [json.loads(line) for line in previous.read_text().splitlines()]
    assert rows[-1]["stage"] == "complete" and rows[-1]["rows"] == 256
    assert rows[0]["forecast_sha256"] == SOURCES[FORECAST]
    truths, reads, pending = [], [], []
    heights = [r for r in rows if r["stage"] == "height"]
    readouts = [r for r in rows if r["stage"] == "readout"]
    assert len(heights) == 256 and len(readouts) == 1024
    for i,(n,*words) in enumerate(forecasts):
        h = heights[i]
        assert h["n"] == n and h["predicted_words"] == words
        assert h["counts"] == [n-1,n] and h["cut_ticks_2^-41"] == [2*h["word"]-1,2*h["word"]+1]
        assert h["hardy_z_signs"] in ([-1,1],[1,-1])
        group = readouts[4*i:4*i+4]
        pairs = []
        for mode,word,r in zip(MODES,[h["word"],*words],group,strict=True):
            assert (r["n"],r["mode"],r["word"]) == (n,mode,word)
            pairs.append([r["count"],r["joint"]])
            if r["count"] is None or r["joint"] is None:
                pending.append(r)
        truths.append([n,h["word"],*pairs[0]])
        reads.append([n,*pairs[1:]])
    for row in rows:
        if row["stage"] not in ("scores","complete"):
            emit(row)
    refine_pending(pending,truths,reads,setup_data,[])
    finish(output,score,truths,reads)
    emit({"stage":"complete","rows":len(truths),"seconds":time.monotonic()-started})


def replay(output, limit):
    started = time.monotonic()
    setup_data = setup()
    score,neighbors,raw,reps,refined,feedback,point,gauge,hardy_z,arcs,slopes,reference,zero = setup_data
    frozen, forecasts = score["load_rows"](FORECAST,"forecast",4)
    assert sha256(score["pack_words"](forecasts)).hexdigest() == score["WORDS_SHA256"]
    emit({"stage":"inputs", **score["IDENTITY"],"forecast_sha256":SOURCES[FORECAST],
          "word_digest":score["WORDS_SHA256"],"reference_zero":zero,
          "reference_log_levels_e12":[raw_bounds(row) for row in reference],
          "window_e12":raw_bounds(gauge.window),"charge_order":raw["CHARGES"],
          "first_pole":arcs.first_pole_modes(),"source_sha256":{p.name:d for p,d in SOURCES.items()}})
    truths, reads = [], []
    pending = []
    magnetic = []
    for n,*predicted in forecasts[:limit]:
        code,certificate = certified_word(n,hardy_z)
        emit({"stage":"height",**certificate,"predicted_words":predicted})
        labels = []
        for mode,word in zip(MODES,(code,*predicted),strict=True):
            row = read_one(n,mode,word,setup_data,magnetic)
            labels.append([row["count"],row["joint"]])
            emit(row)
            if row["count"] is None or row["joint"] is None:
                pending.append(row)
        truths.append([n,code,*labels[0]])
        reads.append([n,*labels[1:]])
        emit({"stage":"row","truth":truths[-1],"readout":reads[-1]})
    refine_pending(pending,truths,reads,setup_data,magnetic)
    if limit == 256:
        finish(output,score,truths,reads)
    emit({"stage":"complete","rows":len(truths),"seconds":time.monotonic()-started})


def finish(output,score,truths,reads):
    output.mkdir(parents=True,exist_ok=True)
    identity = score["IDENTITY"]
    fmt = score["FORMAT"]
    truth = {**identity,"format":f"{fmt}/truth-v1","rows":truths}
    readout = {**identity,"format":f"{fmt}/readout-v1","rows":reads,
               "models":list(score["MODELS"]),"words_sha256":score["WORDS_SHA256"]}
    for name,val in (("truth",truth),("readout",readout)):
        (output/f"{name}.json").write_text(compact(val)+"\n")
    result = score["score"](FORECAST,output/"truth.json",output/"readout.json")
    (output/"scores.json").write_text(compact(result)+"\n")
    emit({"stage":"scores",**result})

if __name__ == "__main__":
    assert __debug__, "Replay requires assertions"
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--limit",type=int,default=256)
    parser.add_argument("--resume-first-pass",type=Path)
    args = parser.parse_args()
    assert 1 <= args.limit <= 256
    if args.resume_first_pass is None:
        replay(args.output,args.limit)
    else:
        assert args.limit == 256
        resume_first_pass(args.output,args.resume_first_pass)
