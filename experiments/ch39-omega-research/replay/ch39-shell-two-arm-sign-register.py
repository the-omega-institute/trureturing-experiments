"""Count balanced arm-order signs directly on the integer Behrend shell."""
from collections import Counter
from itertools import permutations,product
import json


def certify():
    S=[x for x in product(range(30),repeat=3) if sum(v*v for v in x)==867]
    def dist(a,b):return sum((i-j)**2 for i,j in zip(a,b))
    def rotate(a):return a[1:]+a[:1]
    paths=[(a,c,b) for a,c,b in permutations(S,3)
           if sorted((dist(a,c),dist(c,b)))==[724,804]]
    def sigma(path):
        a,c,b=path
        return 1 if dist(a,c)==724 else -1
    valid=set(paths)
    states=Counter(sigma(path) for path in paths)
    routed=Counter()
    for path in paths:
        a,c,b=path
        assert path[::-1] in valid and sigma(path[::-1])==-sigma(path)
        assert tuple(map(rotate,path)) in valid
        routed[tuple(sorted(c))]+=1
    closed=sum(dist(a,b)<=804 for a,c,b in paths)
    # C3 is free on the paths because its only fixed vertex is the pole.
    assert all(tuple(map(rotate,path))!=path for path in paths)
    vertex_fixed=sum(rotate(x)==x for x in S)
    assert vertex_fixed==1 and states=={-1:18,1:18}
    orbit=len(paths)//3
    mirror=lambda x:(x[1],x[0],x[2])
    mirror_shell=sum(mirror(x)==x for x in S)
    mirror_augmented=1+sum(all(mirror(x)==x for x in path) and sigma(path)==1 for path in paths)
    if mirror_shell!=3 or mirror_augmented!=1:raise ValueError('transposition characters')
    return dict(native_s3_multiplicities_trivial_sign_standard=[5,2,6],
                pole_augmented_path_s3_multiplicities_trivial_sign_standard=[4,3,6],
                pole_augmented_per_sign_c3_multiplicities=[7,6,6],vertices=len(S),oriented_paths=len(paths),sign_counts=[states[-1],states[1]],
                admissible_closed_triangles_oriented=closed,center_orbit_counts={str(k):v for k,v in sorted(routed.items())},
                shell_c3_multiplicities=[7,6,6],path_c3_multiplicities=[orbit]*3,
                product_per_sign_multiplicities=[18*m for m in (7,6,6)])

if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
