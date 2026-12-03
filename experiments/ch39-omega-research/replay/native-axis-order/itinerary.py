# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify frame labels of the latitude with angle equal to normalized axial height."""
from fractions import Fraction
from flint import arb, ctx


def ball(q):
    return arb(q.numerator)/q.denominator


def marked_ray(precision):
    ctx.prec=precision
    lo,hi=Fraction(0),Fraction(1)
    for _ in range(precision-24):
        mid=(hi+lo)/2
        value=ball(mid)
        residual=value.cos()-value
        if residual>0:
            lo=mid
        elif residual<0:
            hi=mid
        else:
            raise ArithmeticError("unresolved sign in the initial bisection")
    theta=arb(ball((hi+lo)/2),ball((hi-lo)/2))
    return (arb(2).sqrt()*theta/(1-theta**2).sqrt())


def encode(precision,nsteps):
    initial=marked_ray(precision)
    t=initial
    digits=[]
    # Reconstruct the original slope via integer inverse branch matrices.
    a,b,c,d=1,0,0,1
    for _ in range(nsteps):
        if t>2:
            t-=2
            digit=2
            b,d=2*a+b,2*c+d
        elif t>0 and t<2:
            t=2/t-1
            digit=3
            a,b,c,d=b,2*a+b,d,2*c+d
        else:
            raise ArithmeticError("address touches a threshold at the chosen precision")
        digits.append(digit)
        reconstructed=(a*t+b)/(c*t+d)
        assert (reconstructed-initial).contains(0)
    return initial,tuple(digits),(a,b,c,d)


def cartesian_digits(direction,depth):
    axes = ((1,0,0),(0,1,0),(0,0,1))

    def add(left,right):
        return tuple(a+b for a,b in zip(left,right,strict=True))

    def det(a,b,c):
        return (a[0]*(b[1]*c[2]-b[2]*c[1])
                +a[1]*(b[2]*c[0]-b[0]*c[2])
                +a[2]*(b[0]*c[1]-b[1]*c[0]))

    point = (1,1,direction)
    current=axes
    digits=[]
    for _ in range(depth):
        a,b,c=current
        ab,bc,ca=add(a,b),add(b,c),add(c,a)
        children=((a,ab,ca),(ab,b,bc),(ca,bc,c),(bc,ca,ab))
        inside=[]
        for k,cols in enumerate(children):
            u,v,w=cols
            assert det(u,v,w)>0
            signs=(det(point,v,w),det(u,point,w),det(u,v,point))
            if all(n>0 for n in signs):
                inside.append(k)
            else:
                assert any(n<0 for n in signs)
        assert len(inside)==1
        k,=inside
        current=children[k]
        digits.append(k)
    return tuple(digits),det(*current)


if __name__=='__main__':
    t,digits,matrix=encode(320,192)
    t2,other,_=encode(512,192)
    assert digits==other and (t-t2).contains(0)
    labels=[16*digits[i]+4*digits[i+1]+digits[i+2] for i in range(0,len(digits),3)]
    print("normalized meridian parameter",t.str(21))
    print("first 16 frame labels",labels[:16],"total frames",len(labels))
    print("central digits",digits.count(3),"polar digits",digits.count(2))
    raw,index=cartesian_digits(t2,len(other))
    assert raw==other and index==2**other.count(3)
    print("three-coordinate tests matched",len(raw),"digits, index",index)
