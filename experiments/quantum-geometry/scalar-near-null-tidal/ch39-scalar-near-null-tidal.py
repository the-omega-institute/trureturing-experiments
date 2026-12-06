"""Verify the near-null determinant bound and a nonzero refinement limit."""

from fractions import Fraction as Q


def gram_determinant(first, second, third):
    return 1 + 2 * first * second * third - first**2 - second**2 - third**2


def screen_curvatures(step, spatial_norm, time_norm, screen_norm):
    gap = spatial_norm - time_norm
    assert gap
    scale = screen_norm / (16 * step**2 * abs(gap))
    return spatial_norm * scale, time_norm * scale


def check_bounds(step, spatial_norm, time_norm, relative_time, relative_space, screen_norm):
    gap = spatial_norm - time_norm
    assert screen_norm <= relative_space
    spatial, electric = screen_curvatures(step, spatial_norm, time_norm, screen_norm)
    determinant = 4 * gap * (relative_time - spatial_norm)
    assert determinant >= 4 * spatial_norm * (1 - spatial_norm) * screen_norm
    spatial_bound = abs(relative_time - spatial_norm) / (16 * step**2 * (1 - spatial_norm))
    assert spatial <= spatial_bound
    assert electric <= spatial_bound + relative_space / (16 * step**2)
    return spatial, electric


def period_eight_example():
    # τ=1, a_i=2, p=(1,2,2,0), q=(1,2,0,2) in units of π/4.
    spatial_norm = Q(1, 2)
    time_norm = Q(1)
    relative_space = Q(1, 2)
    relative_time = Q(0)
    spatial = gram_determinant(1 - 2 * spatial_norm, 0, 0)
    temporal = gram_determinant(1 - 2 * time_norm, 0, 0)
    assert temporal == 0
    assert spatial - temporal == 4 * (spatial_norm - time_norm) * (relative_time - spatial_norm)
    assert check_bounds(
        Q(1), spatial_norm, time_norm, relative_time, relative_space, relative_space
    ) == (Q(1, 32), Q(1, 16))


def symmetric_refinement():
    # Spatial angles ±ell around the common k axis. The symmetric inputs have
    # rho = sin²(k) and sigma = sin²(ell) in one fixed aspect ratio.
    values = []
    for step in (Q(1, 8), Q(1, 16), Q(1, 32), Q(1, 64), Q(1, 128)):
        rho = 4 * step**2
        sigma = 4 * step**4
        input_time = (rho + sigma) / 4
        spatial_norm = rho * (1 - rho)
        time_norm = 4 * input_time * (1 - input_time)
        relative_space = sigma * (1 - sigma)
        input_phase_entry = 1 - 2 * input_time
        spatial_gram = gram_determinant(1 - 2 * spatial_norm, input_phase_entry, input_phase_entry)
        temporal_gram = gram_determinant(1 - 2 * time_norm, input_phase_entry, input_phase_entry)
        assert temporal_gram == 0
        assert spatial_gram == 4 * (spatial_norm - time_norm) * (-spatial_norm)
        assert spatial_norm - time_norm == -16 * step**4 + 8 * step**6 + 4 * step**8

        response = check_bounds(
            step, spatial_norm, time_norm, Q(0), relative_space, relative_space
        )
        expected = tuple(
            scaled_norm * (1 - 4 * step**4) / (64 - 32 * step**2 - 16 * step**4)
            for scaled_norm in (spatial_norm / step**2, time_norm / step**2)
        )
        assert response == expected
        assert all(abs(value - Q(1, 16)) < step**2 for value in response)
        values.append(response)
    assert 0 < values[0][0] < values[-1][0] < Q(1, 16)
    print("The strict-CFL pair has a fourth-order null gap and nonzero limit 1/16 in both screens.")


if __name__ == "__main__":
    period_eight_example()
    symmetric_refinement()
    print("Exact determinant and curvature bounds passed.")
