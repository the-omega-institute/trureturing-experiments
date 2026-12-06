"""Arb bounds for robust three-read recovery and the axial last-read optimum."""

from pathlib import Path
from runpy import run_path

from flint import arb


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    refined = run_path(str(root / "native-seam-hopf-refined-three-read-noise.py"), run_name="__main__")
    intrinsic = refined["intrinsic"]
    radius = refined["radius"]
    rho = 4*radius
    chi = intrinsic["cutoff_magnitude"]
    quarter = arb.pi()/4
    upper_radius = arb(".033")
    error_factor = arb("1.02")
    sine_factor = 2-arb(8)*upper_radius**2/6

    amplitude, angle = arb(".84"), arb(".132")
    nearest = quarter-angle
    assert rho < angle < quarter/2
    assert amplitude*(nearest-rho).cos() < chi
    assert amplitude*angle.sin() < chi < amplitude*angle.cos()
    assert amplitude*nearest.sin()*sine_factor > error_factor
    assert amplitude*(quarter-rho).sin()*sine_factor > error_factor
    # Different diagonal centers allow the reflected half-gap to be as small
    # as angle-rho+2*epsilon. The other pairs have fixed positive margins.
    assert amplitude*(quarter/2-rho/2).sin()*(quarter/2-angle-rho/2).sin() > error_factor*upper_radius
    assert amplitude*quarter.sin()*angle.sin() > error_factor*upper_radius
    assert 2*amplitude*(nearest-rho).sin() > arb(".625")

    cutoff_error = error_factor*upper_radius
    assert arb(".6")-cutoff_error > arb(".3")
    assert arb(".8")+cutoff_error < arb(".9") < 1-cutoff_error
    assert arb(2).sqrt()*sine_factor > 2*error_factor
    transverse = arb(".7")
    assert transverse < chi
    assert transverse*arb(".4")/arb(5).sqrt() > 2*(1+(1-transverse**2).sqrt())*cutoff_error
    assert (2*arb(".6")-1/arb(2).sqrt())/arb(5).sqrt() > 2*cutoff_error
    assert arb(".6")/arb(5).sqrt() > 2*cutoff_error
    assert 2/(arb(10).sqrt()) < chi
    assert arb(2).sqrt()/arb(5).sqrt() > arb(".625")
    assert arb("1.6")*(1+(arb(2).sqrt()-1)**2) < arb("1.88")
    drift_and_report = (2+error_factor)*upper_radius
    assert (quarter/2).sin() > 2*drift_and_report
    assert ((quarter/2).cos()-(quarter/2).sin())/2 > 2*drift_and_report
    assert arb(".5")+2*upper_radius < chi

    # At the balanced single-read optimum for epsilon <= rho/8, the distance
    # to the nearest diagonal is bigger than .6 and below pi/4-M. Its
    # reference amplitude fits inside the unit sphere.
    gamma_lower = ((rho.cos()-rho.sin())/(rho.cos()+rho.sin()+2*(rho/4).sin())).atan()
    assert gamma_lower > arb(".6") and gamma_lower > rho
    assert (quarter-rho/2).cos() > chi
    assert (gamma_lower-rho).sin() > (rho/4).sin()
    flagged_limit = 2*chi*(quarter-rho).tan()
    numeric_limit = 2*chi*(quarter-rho).sin()/(quarter-2*rho).cos()
    assert arb("1.11693") < flagged_limit < arb("1.11694")
    assert arb("1.02280") < numeric_limit < arb("1.02282")

    # Two output reads can first identify a diagonal strip and then use a
    # cutoff at its center. This applies once the first read identifies +i.
    assert 1-arb(".01") > arb(".8")+arb(".01")
    assert (quarter-rho).sin()*(quarter/4-rho).sin() > arb(".02")
    cutoff_angle = (-chi).acos()
    assert 0 < cutoff_angle-rho and cutoff_angle+rho < arb.pi()
    assert (3*arb.pi()/16-rho).sin() > 1/arb("2.3")
    print("Three reads tolerate error <= 1.02 times the angular buffer.")
    print("The sharp axial last-read limits are", flagged_limit, "with flags and", numeric_limit, "with all reports valid.")
    print("The +i input can use two post-gate reads and tolerate error 0.01 up to the open collision boundary.")
