"""Finite critical-record completion and exact leading saddle check."""

from fractions import Fraction as Q


def basis(index,size):
    return tuple(int(j==index) for j in range(size))


def dot(left,right):
    return sum(x*y for x,y in zip(left,right))


def insert_missing(vector,index):
    """An isometry into a space with one extra bulk coordinate."""
    return vector[:index]+(0,)+vector[index:]


def emit_missing(bulk,record,index):
    """A strict unitary comparison that swaps the unused bulk coordinate."""
    replacement=bulk[:index]+(record,)+bulk[index+1:]
    return replacement,bulk[index]


def completion_fixture():
    initial=(2,-3,5,7)
    incoming=11
    for index in (0,2,4):
        middle=insert_missing(initial,index)
        missing=basis(index,len(middle))
        assert dot(missing,middle)==0
        assert dot(middle,middle)==dot(initial,initial)
        terminal,record=emit_missing(middle,incoming,index)
        assert record==0
        assert dot(terminal,terminal)==dot(initial,initial)+incoming**2
        complement=emit_missing(missing,0,index)
        assert complement==((0,)*len(middle),1)
        # The critical missing direction is now a purely outgoing record;
        # the bulk compression loses it although the full complement is nonzero.
        assert dot(terminal,complement[0])==0
        print("missing coordinate",index,"transported to pure outgoing record")
    # Increasing occupation missing projections vanish on each fixed finite test,
    # but their operator norm on the corresponding varying unit vector is one.
    finite=(1,2,3,4,0,0,0,0)
    for n in (4,5,6,7):
        q=basis(n,len(finite))
        assert dot(q,finite)==0 and dot(q,q)==1
    print("finite-test strong-zero and norm-one missing projections checked")


def saddle_fixture():
    # Scale choice a=3/32 makes A=1 and P=-2 exactly.
    a=Q(3,32)
    L,P=Q(1),Q(-2)
    assert L*L==Q(32,3)*a
    assert P==-Q(3,16)/(a*L)
    assert Q(3,2)*L+8*a*L*L*P==0
    assert -Q(5,2)*P-8*a*L*P*P-2/L**3==0
    j11=Q(3,2)+16*a*L*P
    j12=8*a*L*L
    j21=-8*a*P*P+6/L**4
    j22=-Q(5,2)-16*a*L*P
    trace=j11+j22
    determinant=j11*j22-j12*j21
    assert trace==-1 and determinant==-3
    assert trace*trace-4*determinant==13
    # epsilon=delta^(1/2), x=epsilon^(-3/4).
    exponent_x=Q(1,2)*Q(-3,4)
    exponent_damping=1+4*exponent_x+Q(1,2)
    exponent_radial=1+2*exponent_x
    assert exponent_damping==0 and exponent_radial==Q(1,4)
    print("leading saddle trace/determinant",trace,determinant,
          "critical damping/radial exponents",exponent_damping,exponent_radial)


if __name__=="__main__":
    completion_fixture()
    saddle_fixture()
