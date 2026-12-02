#!/usr/bin/env python3
"""Certify the closed restoring-angle band in the original full-tower flow."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
LOW = "ch39-two-fixed-mass-all-scale-low-angle.py"
LOW_HASH = "d267256f805c36ec84c877605cd223679d4714fb625c38588bb995b00f0a85a3"
LEFT, RIGHT = F("9.27e-9"), F("73.82e-9")
STEP = F(1, 32)
FLOOR = F("0.001")
REPORTED_FLOOR = F("0.0035")
REPORTED_GAUGE = F("11.09")
MAX_DEPTH = 16


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def ball(value):
    value = F(value)
    return arb(value.numerator)/value.denominator


def make_flow():
    path = HERE/LOW
    require(sha256(path.read_bytes()).hexdigest() == LOW_HASH, "fixed low-angle source")
    low = run_path(str(path))
    prior, fixed, source = (low["load"](name) for name in
                            (low["PRIOR"], low["FIXED"], low["GROUP"]))
    flow = low["make_flow"](prior, fixed, source)
    # The inherited tower bounds use the same gap and heat-trace constants
    # after shifting. Verify those constants on this larger radius.
    shift = 6*arb(2).sqrt()*ball(RIGHT)
    require(shift < ball(".12").sqrt() and
            (ball(".12").sqrt()-shift)**2 > ball(".11999"),
            "full-band shifted Dirac gap")
    require(shift < 1 and (1-shift)**2 > ball(".99"),
            "full-band nonzero scalar bound")
    return flow


def certify(flow, lo, hi):
    masses = tuple(
        ball(F(m*m, flow.mu0**2)+2*(q*(flow.kk//flow.mu0)*lo)**2).union(
        ball(F(m*m, flow.mu0**2)+2*(q*(flow.kk//flow.mu0)*hi)**2))
        for q, _, _, _, m in flow.fields)
    state = flow.initial
    step = ball(STEP)
    end_step = int((flow.end/step).floor().unique_fmpz())
    disturbance = arb(0, flow.eps.abs_upper())
    cut, minimum_gauge = None, arb(100)
    for n in range(end_step+1):
        t = n*step
        h = step if n < end_step else flow.end-t
        require(0 < h <= step, "positive last step to physical endpoint")
        tube = tuple(v+arb(0, flow.pad) for v in state)
        if not (all(a > 10 for a in tube[:3]) and tube[-1] < 0):
            return None, "physical time tube"
        minimum_gauge = min(minimum_gauge, *(a.lower() for a in tube[:3]))
        speed, _, third = flow.derivatives(t.union(t+h), tube, masses, 2)
        if not all(h*(abs(v)+flow.eps) < flow.pad for v in speed):
            return None, "first-exit tube"
        if t >= 23:
            v12, v23 = (v+disturbance for v in speed[3:5])
            if not (v12 < 0 and v23 < 0):
                return None, "strict difference monotonicity"
            # Choose a dyadic offset near the crossing of the middle values
            # of D13. The proof uses the entire derivative intervals below.
            if cut is None or (state[3]+state[4]).abs_lower() < 1:
                guess = float(((state[3]+state[4])/(-v12-v23)).mid())
                ticks = min(int(float(h.lower())*2**20), max(0, int(guess*2**20)))
                offset = arb(ticks)*arb(2)**-20
                require(0 <= offset <= h, "cut lies within the certified step")
                d12 = state[3]+offset*v12
                minus_d23 = -state[4]-offset*v23
                margin = min(d12.lower(), minus_d23.lower())
                if margin > ball(FLOOR) and (cut is None or margin > cut[1]):
                    cut = t+offset, margin
        first, second = flow.derivatives(t, state, masses, 1)
        error = arb(0, (flow.eps*h*(h/4).exp()).abs_upper())
        state = tuple(x+h*(v+h*(acc/2+h*jerk/6))+error
                      for x, v, acc, jerk in zip(state, first, second, third, strict=True))
    if cut is None:
        return None, "no strict cut"
    return (*cut, minimum_gauge), None


def main():
    ctx.prec, ctx.threads = 160, 1
    flow = make_flow()
    measure = 2*(RIGHT-LEFT)
    require(measure == F("1.291e-7"), "signed band Haar measure")
    print("signed closed-band measure", measure, flush=True)
    require(23 < (arb(10**13)/flow.mu0).log(), "lower physical time covered")
    cells = []

    def visit(lo, hi, depth):
        result, failure = certify(flow, lo, hi)
        if result is None:
            require(depth < MAX_DEPTH, f"unresolved angle [{lo}, {hi}]: {failure}")
            mid = (lo+hi)/2
            visit(lo, mid, depth+1)
            visit(mid, hi, depth+1)
            return
        cut, margin, gauge = result
        cells.append((lo, hi, cut, margin, gauge))
        print(f"angle [{lo}, {hi}] cut={cut.str(18)} "
              f"spread>{margin.str(12)} gauge>{gauge.str(12)}", flush=True)

    visit(LEFT, RIGHT, 0)
    require(cells[0][0] == LEFT and cells[-1][1] == RIGHT and
            all(first[1] == second[0] for first, second in zip(cells[:-1], cells[1:], strict=True)),
            "gapless closed band")
    minimum = min(cell[3] for cell in cells)
    gauge = min(cell[4] for cell in cells)
    require(minimum > ball(REPORTED_FLOOR) > ball(FLOOR) and
            gauge > ball(REPORTED_GAUGE) > 10, "strict whole-band floors")
    print("angle boxes", len(cells), "strict spread lower bound", minimum.str(15),
          "inverse coupling floor", gauge.str(15), flush=True)


if __name__ == "__main__":
    main()
