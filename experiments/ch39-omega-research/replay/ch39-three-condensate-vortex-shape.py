"""Verify finite coefficients and examples in the three-section vortex construction."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODEL_PIN = "1eb066040ce67cb02c7472e186880c8dcae9bb30"
MODEL_INPUTS = {"ch39-five-current-free-condensates.md":
                "8cdb3bbe74432eaab0a314e119be7252d5071ab24b60aa35ca955b889a4e0c19"}


def main():
    for name, digest in MODEL_INPUTS.items():
        if sha256((HERE / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Source digest changed for {name}")
    d1, d2 = 3, 9
    square = 2*d1*d2
    threshold = d1+d2
    sample_parameter = Q(13)
    normalized_energy = sample_parameter*threshold - Q(square, 2)
    assert square == 54 and normalized_energy == 129
    shapes = []
    for area, u, v in [(Q(1), Q(0), Q(0)), (Q(1, 2), Q(0), Q(0)),
                       (Q(3, 4), Q(1, 5), Q(2, 5))]:
        cross_norm = u*u + v*v
        other = (1+cross_norm)/area
        assert area*other-cross_norm == 1
        trace = d1*other+d2*area
        # determinant-one trace inequality after squaring; all terms nonnegative.
        assert trace**2 - 4*d1*d2 == (d2*area-d1*other)**2+4*d1*d2*cross_norm
        shapes.append({"area1": str(area), "area2": str(other),
                       "off_diagonal": [str(u),str(v)], "normalized_flux_trace": str(trace)})
    critical = Q(threshold)
    def volume_energy(scale):
        positive_part = max(critical-sample_parameter*scale, Q(0))
        return sample_parameter*scale*critical - Q(square, 2) + positive_part**2/2

    phase_boundary = critical/sample_parameter
    assert volume_energy(phase_boundary) == critical**2 - Q(square, 2)
    assert volume_energy(Q(1)) == normalized_energy
    assert volume_energy(Q(1,2)) == (critical**2+(sample_parameter/2)**2-square)/2
    assert 2*square - 3*critical**2 < 0
    # Product of two nonzero linear forms gives the three homogeneous coordinates.
    # Fixed examples at finite and infinite poles cover the three chart boundaries.
    for a, b, c, d in [(1,0,0,1),(0,1,1,0),(0,1,0,1),(2,3,5,7)]:
        assert any((a*c, a*d+b*c, b*d))
    return {"source": MODEL_PIN, "flux_periods": [d1,d2], "self_intersection": square,
            "square_bradlow_parameter_strict_lower": threshold,
            "mean_norm_in_units_2pi_over_e2_at_parameter_13": str(sample_parameter-threshold),
            "square_energy_in_units_4pi2_over_e2_at_parameter_13": int(normalized_energy),
            "unit_log_area_energy_slope_in_same_units": int(sample_parameter*(d2-d1)),
            "minimum_flux_trace_squared": 4*d1*d2,
            "square_volume_scale_at_threshold_for_parameter_13": str(phase_boundary),
            "square_energy_at_volume_scale_one_half": str(volume_energy(Q(1,2))),
            "optimal_area2_over_area1": str(Q(d2,d1)), "samples": shapes}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization to enable certificate checks.")
    print(json.dumps(main(), indent=2))
