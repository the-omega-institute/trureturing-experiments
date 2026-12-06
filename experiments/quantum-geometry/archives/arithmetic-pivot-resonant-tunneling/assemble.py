from decimal import Decimal, ROUND_CEILING, localcontext
import json
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path

from flint import acb, acb_series, arb, ctx
from algebra import ap, cholesky, correlation, matrix, schur, top

ROOT=Path(__file__).parent

def label(m,n):
    num=Fraction(max(m,n),min(m,n))
    return num.numerator,num.denominator

def compare(earlier,later):
    ctx.prec=420
    if earlier.keys()!=later.keys():
        raise ValueError((earlier.keys()-later.keys(),later.keys()-earlier.keys()))
    pairs=[(key,arb(earlier[key]),arb(later[key])) for key in earlier]
    failures=[key for key,x,y in pairs if not x.overlaps(y)]
    print(f'{len(pairs)} cross-precision pairs. Disjoint: {failures}')
    if failures:
        raise ValueError(failures)
    for label_, metric in (
        ('midpoint gap',lambda x,y:abs(x.mid()-y.mid())),
        ('256-bit radius',lambda x,y:x.rad()),
        ('320-bit radius',lambda x,y:y.rad())):
        key,value=max(((key,metric(x,y)) for key,x,y in pairs),
                      key=lambda pair:pair[1].upper())
        with localcontext() as c:
            c.prec=8
            c.rounding=ROUND_CEILING
            unrounded = Decimal(value.upper().str(125,radius=False))
            formatted = f'{+(unrounded + abs(unrounded) * Decimal("1e-120")):.7E}'
        print(f'max {label_} <= {formatted} ({key})')
    return pairs

def record(records,key,value):
    assert key not in records and value.is_finite(), (key,value)
    records[key]=value.str(ctx.dps+8,more=True)

def unconditional_error(s,T,m,n):
    N=max(2,int(T**0.5))
    mass=s.zeta()
    base=arb(m*n)**(-s)
    trunc=arb(N)**(1-s)/(s-1)
    gaussian=(-arb(T)**2/(2*(max(m,n)*N)**2)).exp()
    return base*(2*mass*trunc+mass**2*gaussian)

def assemble(block, p, rows):
    ctx.prec=p
    records={}
    def add(key,v):
        record(records,key,v)
    groups={}
    for item in rows:
        prec,family,sig,T,mode,num,den = item['job']
        if prec!=p:
            continue
        variant=(family,sig,T,mode)
        group=groups.setdefault(variant,{})
        assert (num,den) not in group
        group[num,den]=arb(item['full'])
        key=f'{family}/{sig}/{T}/{mode}/{num}:{den}'
        # The raw finite-interval balls and the tail bounds stay in the JSONL.
        # A pair represents the same finite integral only at matching cutoffs.
        add(key+'/window',group[num,den])
    if block==3:
        expected=20
    else:
        expected=12
    assert len(groups)==expected, (p,len(groups))
    for (family,sig,T,mode), values in sorted(groups.items()):
        s=arb(sig)
        pref=f'{family}/{sig}/{T}/{mode}'
        nodes=[1,2,4,3,9] if block==3 else [1,2,3]
        assert set(values)=={label(m,n) for m,n in product(nodes,nodes)}
        def g(m,n):
            return values[label(m,n)]*arb(m*n)**(-s)
        # All Cholesky pivots have strictly positive lower endpoints.
        cholesky(matrix(nodes,nodes,g))
        for i,m in enumerate(nodes):
            for n in nodes[i:]:
                add(f'{pref}/G{m},{n}',g(m,n))
                if block==3:
                    diff=g(m,n)-ap(s,m,n,mode=='-')
                    add(f'{pref}/difference{m},{n}',diff)
                    if s>1:
                        bound=unconditional_error(s,T,m,n)
                        assert abs(diff)<bound,(p,m,n,diff,bound)
                        add(f'{pref}/unconditionalBound{m},{n}',bound)
        add(pref+'/L2',correlation(g,[2],[3],[1]))
        if block==3:
            add(pref+'/L2b',correlation(g,[2,4],[3,9],[1]))
            for label_,V in (('L2',[1,2,3]),('L2b',nodes)):
                add(pref+'/'+label_+'/maxAPDifference',top([
                    abs(g(m,n)-ap(s,m,n,mode=='-')) for m,n in product(V,V)]))
        else:
            off=arb('0.5') if family=='real' else arb('0.75')
            delta=s-off
            s22,s33=[schur(g,[m],[m],[1])[0,0] for m in (2,3)]
            add(pref+'/dG11',delta*g(1,1))
            add(pref+'/dS22',delta*s22)
            add(pref+'/dS33',delta*s33)
            add(pref+'/dTrace',delta*(s22+s33))
            add(pref+'/S33I12',schur(g,[3],[3],[1,2])[0,0])
    return records

def residues(p):
    ctx.prec=p
    records={}
    def add(label,v):
        record(records,label,v)
    j=acb(0,1)
    n=40
    zeros=acb.zeta_zeros(1,n)
    weight=lambda g:(-g*g/200).exp()/(10*(2*arb.pi()).sqrt())
    c=arb_mat_res=[arb(0)]*6
    for k,rho in enumerate(zeros,1):
        gamma=rho.imag
        slope=abs(acb_series([rho,1],prec=2).zeta()[1])
        assert slope>0
        R=2*arb.pi()*weight(gamma)/slope**2
        for name,value in [('gamma',gamma),('slope',slope),('weight',weight(gamma)),('R11',R)]:
            add(f'real/{k}/{name}',value)
        vals=[((gamma*arb(n).log()).cos()*arb(n)**(-rho.real)) for n in (2,3)]
        s=[arb(n)**(-2*rho.real)*(gamma*arb(n).log()).sin()**2 for n in (2,3)]
        add(f'real/{k}/minimumTrace',R*sum(s))
        c=[x+y for x,y in zip(c,[R,R*vals[0],R*vals[1],R/2,R/3,R*sum(s)])]
        if k in (1,2,3,5,10,20,40):
            add(f'real/partial{k}/G11',c[0])
            add(f'real/partial{k}/trace',c[3]+c[4]-(c[1]**2+c[2]**2)/c[0])
            add(f'real/partial{k}/sumMinimumTrace',c[5])
    g=zeros[0].imag
    rho=arb('0.75')+j*g
    d=abs(rho.zeta()*(2*j*g)/(arb('0.5')*(arb('0.5')+2*j*g)))
    R=2*arb.pi()*weight(g)/d**2
    add('mock/slope',d)
    add('mock/R11',R)
    sch=[R*arb(n)**arb('-1.5')*(g*arb(n).log()).sin()**2 for n in (2,3)]
    assert sch[0]>0
    for n,s in zip((2,3),sch):
        add(f'mock/R{n}{n}',s)
    add('mock/trace',sum(sch))
    return records

if __name__=='__main__':
    block=int(sys.argv[1])
    if block in (1,2):
        R=[json.loads((ROOT/f'block{block}-{p}.json').read_text()) for p in (256,320)]
        pairs=compare(*R)
    elif block==0:
        R=[residues(p) for p in (256,320)]
        for p,r in zip((256,320),R):
            (ROOT/f'residues-{p}.json').write_text(json.dumps(r,indent=2))
        pairs=compare(*R)
    else:
        rows=[json.loads(l) for l in (ROOT/f'certified-integrals-{block}.jsonl').read_text().splitlines()]
        R=[assemble(block,p,rows) for p in (256,320)]
        for p,r in zip((256,320),R):
            (ROOT/f'block{block}-{p}.json').write_text(json.dumps(r,indent=2))
        pairs=compare(*R)
        matched={}
        for item in rows:
            precision,*key=item['job']
            matched.setdefault(tuple(key),{})[precision]=item
        print('Auxiliary finite intervals and tail bounds at matching cutoffs')
        finite_records=[{} for _ in range(2)]
        for key,items in matched.items():
            if items[256]['L']==items[320]['L']:
                for i,p in enumerate((256,320)):
                    for kind in ('finite','tail'):
                        finite_records[i][str(key)+'/'+kind]=items[p][kind]
        if finite_records[0]:
            extra=compare(*finite_records)
        print('Cutoffs differ on',sum(v[256]['L']!=v[320]['L'] for v in matched.values()),'frequency pairs')
    for key,x,y in pairs:
        if block==1 and ('/ratio' in key or '/rescaled/' in key or key in ['theta1','theta2','limitRatio']):
            print(key,y.str(14))
        if block==2 and key.endswith(('/correlation','/condition','/maxSAB')):
            print(key,y.str(14))
        if block==0 and (key.startswith(('real/1/','real/2/','real/3/','real/partial','mock/'))):
            print(key,y.str(16))
        if block==3 and key.endswith(('/L2','/L2b','/maxAPDifference')):
            print(key,y.str(14))
        if block==4 and key.endswith(('/dG11','/dTrace','/S33I12','/G1,1')):
            print(key,y.str(14))
