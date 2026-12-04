"""Check the transported frame angles of both one-corner coarsenings."""

from flint import arb, arb_mat, ctx


def dot(left, right):
    return (left.transpose()*right)[0,0]


def rotate_along_leg(first, second, identity):
    skew = second*first.transpose()-first*second.transpose()
    return identity+skew+(skew*skew)/(1+dot(first,second))


def verify_angles(angles, tilt=0, *, squared_overlap=False):
    identity = arb_mat([[int(i==j) for j in range(4)] for i in range(4)])
    basis = [arb_mat([[int(i==j)] for i in range(4)]) for j in range(4)]
    a,b,c = angles
    tilt = arb(tilt)
    p0 = basis[0]
    p1 = p0*a.cos()+basis[1]*a.sin()
    p2 = p1*b.cos()+basis[2]*b.sin()
    normal = -basis[0]*a.sin()+basis[1]*a.cos()
    last_tangent = normal*tilt.sin()+basis[3]*tilt.cos()
    p3 = p2*c.cos()+last_tangent*c.sin()

    def along(first, second):
        return rotate_along_leg(first,second,identity)

    last = along(p2,p3)
    fine = last*along(p1,p2)*along(p0,p1)
    coarse_through_first = along(p1,p3)*along(p0,p1)
    coarse_through_second = last*along(p0,p2)
    tail_rotation = fine*coarse_through_first.transpose()
    head_rotation = fine*coarse_through_second.transpose()

    tail_axis = normal*tilt.cos()-basis[3]*tilt.sin()
    head_axis = last*basis[3]
    residual = dot(p0,p3)-a.cos()*b.cos()*c.cos()
    axis_overlap = residual/(a.sin()*c.sin())
    assert axis_overlap.overlaps(-tilt.sin())
    assert dot(tail_axis,head_axis).overlaps(axis_overlap)
    for rotation,axis in ((tail_rotation,tail_axis),(head_rotation,head_axis)):
        assert all(entry.contains(0) for entry in (rotation*axis-axis).entries())

    def overlap_squared(rotation):
        return sum(rotation[i,i] for i in range(4))/4

    h_head = (a/2).tan()*(b/2).tan()
    h_tail = (b/2).tan()*(c/2).tan()
    assert overlap_squared(head_rotation).overlaps(1/(1+h_head**2))
    assert overlap_squared(tail_rotation).overlaps(1/(1+h_tail**2))
    coarse_relative = coarse_through_second*coarse_through_first.transpose()
    expected = (1+axis_overlap*h_head*h_tail)**2/((1+h_head**2)*(1+h_tail**2))
    assert overlap_squared(coarse_relative).overlaps(expected)
    if squared_overlap:
        return overlap_squared(coarse_relative)
    return expected.sqrt().acos()


def verify_fixed_outer_domain():
    outer = arb.pi()/3
    t = arb(3)/5
    middle = t.acos()
    side = (t/2).acos()
    speed1,speed2 = arb(3)/5,arb(5)/13
    wait = arb(1)/7

    def clocks(lengths, speeds):
        arrival = wait+sum(length/speed for length,speed in zip(lengths,speeds,strict=True))
        proper = wait+sum(length*(1-speed**2).sqrt()/speed
                          for length,speed in zip(lengths,speeds,strict=True))
        return arrival,proper

    for direct,reverse in zip(clocks((outer,side),(speed1,speed2)),
                              clocks((side,outer),(speed2,speed1)),strict=True):
        assert direct.overlaps(reverse)

    for mu in (t,arb(1),(2+5*t)/(3*(1+2*t))):
        coarse_squared = verify_angles((outer,middle,outer),-mu.asin(),squared_overlap=True)
        expected_cosine = 1-(1-mu)*(1-t)/(4+2*t)
        assert coarse_squared.overlaps(expected_cosine**2)
    print("Verified reversed physical clocks and all three fixed-outer frame branches.")


def main():
    ctx.prec = 280
    verify_fixed_outer_domain()
    verify_angles((arb(1)/5,arb(3)/8,arb(2)/7))
    verify_angles((arb(1)/7,arb(3)/10,arb(1)/7))
    for orientation in (-1,1):
        verify_angles((arb(1)/5,arb(3)/8,arb(2)/7),arb(orientation)/6)
    for exponent in (4,8,12,16):
        height = arb(2)**exponent
        angle = 2*(1/(2*height)).atan()
        separation = verify_angles((angle,arb(2).sqrt()*angle,angle))
        assert abs(separation*height**2-arb(1)/2) < 1/height**2
        tilted = verify_angles((angle,arb(2).sqrt()*angle,angle),angle)
        assert abs((tilted-separation)*height**3-arb(1)/4) < 1/height
        print("Coarse-frame angular separation times height squared",exponent,separation*height**2)


if __name__ == "__main__":
    main()
