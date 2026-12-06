"""Check three numerical log-overlap reads without trusting window flags."""

from pathlib import Path
from runpy import run_path

from flint import arb


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    prior = run_path(str(root / "native-seam-hopf-near-collision-flags.py"), run_name="__main__")
    width = prior["width"]
    chi = prior["chi"]
    factor = arb("1.411")
    error = factor*width
    half_width = 2*width
    reference_readings = prior["readings"]
    assert all(right-left > 2*(half_width+error)
               for left, right in zip(reference_readings[1:], reference_readings[2:]))
    assert arb(1)/arb(2).sqrt() < chi
    assert arb(".5")-half_width > 2*error
    assert arb(1)/arb(2).sqrt()-half_width > 2*error

    # The tangent reference separates the two planar labels and the
    # exceptional axis. Its smallest transverse amplitude is sqrt(3)/2.
    sine_factor = 2-8*width**2/6
    assert arb(3).sqrt()*sine_factor > 2*factor
    assert arb(3).sqrt()*half_width.cos() > arb("1.4")

    # One final numeric read separates all axial output strips.
    gamma = arb.pi()/4-arb(".002")
    assert gamma > half_width and gamma+half_width < arb.pi()/4
    assert (gamma-half_width).cos() < chi
    assert gamma.sin()*sine_factor > factor
    assert (gamma+half_width).cos()-(gamma+half_width).sin() > 2*error
    assert 2*(gamma-half_width).sin() > 1/arb(".71")
    assert arb(".71")/((arb.pi()/8).cos()**2) < arb(".833")
    assert arb(".5")+half_width < chi
    assert ((arb.pi()/8).cos()-(arb.pi()/8).sin())/2 > 2*(half_width+error)

    # Each fibre has a second direction whose entire common-address set
    # is disjoint. This remains true as the slope varies in the acute orbit.
    minimax = prior["prior"]
    recovery = minimax["intrinsic"]["recovery"]
    pooled = recovery["pooled"]
    guards = {direction: set.intersection(*rays.values()) for direction, rays in pooled.items()}
    axial_guards = [common for direction, common in guards.items()
                    if sum(not coordinate.is_zero for coordinate in direction) == 1]
    assert len(axial_guards) == 6
    assert all(any(not common & other for other in axial_guards) for common in guards.values())
    # The adversary can force an axial branch to spend two pre-gate reads.
    # Check the endpoint bounds for the sharp balanced final projection.
    maximum_m = half_width/3
    gamma_lower = ((half_width.cos()-half_width.sin()) /
                   (2*maximum_m.sin()+half_width.cos()+half_width.sin())).atan()
    gamma_upper = arb.pi()/4-half_width
    assert gamma_lower > half_width
    assert (gamma_lower-half_width).cos() < chi
    assert 2*(gamma_lower-half_width).sin() > 1/arb(".71")
    assert (gamma_lower-half_width).sin() > maximum_m.sin()
    largest_error = arb(2).sqrt()*width
    assert all(right-left > 2*(half_width+largest_error)
               for left, right in zip(reference_readings[1:], reference_readings[2:]))
    assert arb(3).sqrt()*sine_factor > 2*arb(2).sqrt()
    assert ((arb.pi()/8).cos()-(arb.pi()/8).sin())/2 > 2*(half_width+largest_error)
    optimal_limit = 2*gamma_upper.sin()
    assert arb("1.41279") < optimal_limit < arb("1.41281")

    # No single reference is uniformly in the registered Gaussian prior,
    # even allowing its upper log-overlap endpoint 1.02.
    prior_cutoff = 1-2*arb("-2.04").exp()
    assert prior_cutoff < arb(".74") < arb(".75")
    for maximum in (1/arb(3).sqrt(), arb(".75")):
        second = ((1-maximum**2)/2).sqrt()
        assert (maximum+second)/arb(2).sqrt()-half_width > prior_cutoff

    print("Three numeric reads tolerate arbitrary first reports on -i and error 1.411 epsilon elsewhere.")
    print("The no-flag read count is sharp with one common acute gate.")
    print("The exact three-read error supremum on the smaller buffer range has limiting coefficient", optimal_limit)
