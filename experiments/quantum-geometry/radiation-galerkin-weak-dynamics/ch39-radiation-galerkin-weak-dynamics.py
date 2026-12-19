"""Exact finite-dimensional norm escape and composition-defect replay."""

from fractions import Fraction as Q


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def rotation_pair(c,s,vector):
    result=list(vector)
    result[0]=c*vector[0]-s*vector[-1]
    result[-1]=s*vector[0]+c*vector[-1]
    return result


def fixture():
    ca,sa=Q(3,5),Q(4,5)
    cb,sb=Q(5,13),Q(12,13)
    assert ca**2+sa**2==cb**2+sb**2==1
    target_defect=sa*sb
    for r in (4,16,64,256):
        original=[Q(1)]+[Q(0)]*r
        left=rotation_pair(ca,sa,original)
        right=rotation_pair(cb,sb,original)
        assert dot(left,left)==dot(right,right)==1
        weak_left=[ca]+[Q(0)]*r
        weak_right=[cb]+[Q(0)]*r
        defect=dot(left,right)-dot(weak_left,weak_right)
        loss_a=Q(1)-dot(weak_left,weak_left)
        loss_b=Q(1)-dot(weak_right,weak_right)
        assert defect==target_defect and defect**2==loss_a*loss_b
        assert dot(left[1:],left[1:])==loss_a
        # For sigma=1, the escaped mass becomes small in W^{-sigma}.
        weak_error=left[-1]**2/Q(r+1)**2
        assert weak_error==loss_a/Q(r+1)**2
        print(f"cutoff={r}: exact defect={defect}, weak-norm error²={weak_error}")


def graph_weight_bound():
    # A representative symmetric bandwidth-one family with growth n².
    # Row/column sums of W^-2 H are bounded uniformly in every cutoff.
    for r in (8,32,128):
        rows=[Q(0)]*(r+1)
        columns=[Q(0)]*(r+1)
        for n in range(r):
            c=Q((n+1)**2)
            for i,j in [(n,n+1),(n+1,n)]:
                weighted=c/Q((i+1)**2)
                rows[i]+=abs(weighted)
                columns[j]+=abs(weighted)
        assert max(rows)<=2 and max(columns)<=2
    print("representative banded negative-order bound is uniform")


if __name__=='__main__':
    fixture()
    graph_weight_bound()
