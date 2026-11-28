"""One-loop radial curvature and energy drop for the nineteen split vector levels."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

scalars = run_path(str(Path(__file__).with_name("ch39-gauge-adjoint-scalars.py")))


def readouts(a, offsets):
    ys = [d/a for d in offsets]
    slopes = [1-y*(1/y).log1p() for y in ys]
    areas = [arb(1)/2+y-y*(1+y)*(1/y).log1p() for y in ys]
    scalar_sum = 8*10**2+3*40**2
    curvature = (scalar_sum+36*a*a*sum(slopes))/(480*arb.pi()**2)
    drop = (arb(scalar_sum)/2+36*a*a*sum(areas))/(64*arb.pi()**2)
    return sum(slopes), curvature.sqrt(), (curvature/a).sqrt(), drop


def verify():
    source = scalars["fixed"]["chiral"]["source"]
    model = source["mean"]["inputs"]()[0]
    ctx.prec = 384
    unit = arb("2.435e18")/724**2
    vacuum = arb("2e15")
    amin, amax = (25*4*arb.pi()/arb(c) for c in ("37.26", "36.34"))
    for index in (*scalars["ladder"]["FIT"], *scalars["ladder"]["hold"]["HOLD"]):
        raw = model["shell"]["shell_spectra"]((0,5), zero_index=index)
        ctx.prec = 384
        center = sum(raw[0])/18
        heights = [x*abs(x-center) for x in raw[5]]
        assert len(heights) == 19 and all(h > 0 for h in heights)
        offsets = [(76*unit*h/vacuum)**2 for h in heights]
        lower = readouts(amin, offsets)
        upper = readouts(amax, offsets)
        assert arb("4.72") < lower[0] < upper[0] < arb("4.82")
        # The derivative of m_rad^2/M_X^2 has the sign of the derivative
        # of 5600/a + 36*a*sum(slopes). Each slope increases with a.
        assert 36*lower[0] > 5600/amin**2
        assert arb("1.933") < lower[1] < upper[1] < arb("1.980")
        assert arb(".6657") < lower[2] < upper[2] < arb(".6733")
        assert arb("12.97") < lower[3] < upper[3] < arb("13.57")
        print(index, "radial to bare vector mass", lower[2].lower().str(9), upper[2].upper().str(9))


if __name__ == "__main__":
    verify()
