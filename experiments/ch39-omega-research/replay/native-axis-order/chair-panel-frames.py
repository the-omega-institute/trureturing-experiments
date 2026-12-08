"""Enumerate frame choices hidden when only an identified native contact panel is visible."""
from collections import Counter,defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import hashlib,json,sys

api=run_path(str(Path(__file__).with_name("chair-contact-shells.py")))
act,inverse,pose,add,scaled=[api[s] for s in ('act','inverse','pose','add','scaled')]
E3=(0,0,1)

def contact_panels(certificate,solid):
    body=solid.read_bytes()
    assert hashlib.sha256(body).hexdigest()=="f320d7a0c2d784a3eb29f001dc035808f67591d9ea8d3dd45949e66442f0ed55"
    shape=json.loads(body)
    raw=certificate.read_bytes()
    assert hashlib.sha256(raw).hexdigest()=="44e9b3f6048497de02d1be72d0c80ddc94aaaf235382138c7468ffdbc5de5ff2"
    legal=json.loads(raw)['legal_contacts']
    marks={}
    faces=defaultdict(list)
    for patch in shape['patches']:
        coeff=patch['coefficient']; face=patch['face']
        center=tuple(sum(Fraction(point[j]) for point in patch['base'])/4 for j in range(3))
        normal=tuple((Fraction(patch['apex'][j])-center[j])/(coeff*Fraction(shape['height_unit'])) for j in range(3))
        assert all(8*x==int(8*x) for x in center)
        assert all(x==int(x) for x in normal) and sum(x*x for x in normal)==1
        point=tuple(int(8*x) for x in center)
        marks[point]=(face,coeff,tuple(int(x) for x in normal))
        faces[face].append(point)
    assert len(marks)==192 and len(faces)==24 and all(len(v)==8 for v in faces.values())
    result=defaultdict(list)
    for raw in legal:
        h,t=pose(raw)
        neighbor={add(act(h,x),scaled(t,8)):(j,c,act(h,n)) for x,(j,c,n) in marks.items()}
        for face,points in faces.items():
            if any(x not in neighbor for x in points):continue
            if all(neighbor[x][1]==-marks[x][1] and neighbor[x][2]==scaled(marks[x][2],-1) for x in points):
                mate,={neighbor[x][0] for x in points}
                result[face].append((h,t,mate))
    return result

if __name__=='__main__':
    certificate=Path(sys.argv[1])
    result=contact_panels(certificate,Path(sys.argv[2]))
    substitution={pose(e) for e in json.loads(certificate.read_bytes())["contact_states"]}
    witnesses=[(h,t,m) for h,t,m in result[16] if (h,t) in substitution]
    assert set(witnesses)=={(((0,1,2),(1,1,1)),(-1,-1,-1),23),(((1,0,2),(1,1,-1)),(0,0,0),16)}
    assert {act(inverse(h),E3) for h,t,m in witnesses}=={E3,scaled(E3,-1)}
    assert len({act(inverse(h),E3) for h,t,m in result[4] if (h,t) in substitution})==6
    for face,choices in sorted(result.items()):
        normals={act(inverse(h),E3) for h,_,_ in choices}
        print(face,len(choices),len(normals),sorted(normals))
        if face==0:print("face 0 candidate examples",choices[:7])
    print("multiplicity pairs",Counter((len(choices),len({act(inverse(h),E3) for h,_,_ in choices})) for choices in result.values()))
