"""Bound extra squared-scale needed for the reference mean transition probability."""
from math import prod
from pathlib import Path
import json
import flavor_range
from flint import acb, arb, ctx

def separation(ids, ratios, score, origin, endpoint, masses, poles, slopes, probabilities, target, first_height):
    # Every included contact is an isolated indexed zeta zero. Only one side
    # of the very first admissible point belongs to the physical dictionary.
    full_range=flavor_range.enclose(ctx.prec)
    radial_gaps=[]
    for index,ratio in zip(ids,ratios):
        neighbors=[index+1] if index==ids[0] else [index-1,index+1]
        # On the final extremal sites the contiguous scans certify a longer
        # distance to every off-contact zero that actually passes the selector.
        if index==ids[0]:
            neighbors=[12336]
        else:
            for center in (1674659450,6025362920):
                path=Path(f'scan-{center}.json')
                if not path.exists(): continue
                data=json.loads(path.read_text())
                counts=sorted(data['counts'])
                start=counts[0][0]
                end=counts[-1][0]+counts[-1][1]
                assert all(a[0]+a[1]==b[0] for a,b in zip(counts,counts[1:]))
                if start<=index<end and str(index) in data['hits']:
                    neighbors=[start-1,end,*[int(n) for n in data['hits'] if int(n) not in ids]]
                    break
        distances=[abs(ratio-(first_height/acb.zeta_zero(n).imag)**2) for n in neighbors]
        assert min(distances)>0
        radial_gaps.append(min(distances))
    for exponent in range(2,76):
        step=arb(10)**(-exponent)
        whole=endpoint+arb(0).union(step)
        displacement=whole-origin
        xs=[whole*t for t in ratios]
        cleared=lambda x:prod(1+j*j*x for j in range(1,5))
        coeff=sum(s*prod(k*k-z for k in range(1,5))/prod(1+z*x for x in xs) for z,s in zip(poles,slopes))
        assert coeff>0
        contact_bound=arb(0)
        for i,(x,t) in enumerate(zip(xs,ratios)):
            denominator=whole**4*prod(abs(t-r) for j,r in enumerate(ratios) if j!=i)
            gap=whole*radial_gaps[i]
            contact_bound+=abs(full_range-probabilities[i]).upper()*cleared(x)*(poles[-1]+(1+poles[-1]*x)/gap)/denominator
        comparison=contact_bound/coeff
        # The shifted polynomial is exactly zero at the extremal squared-scale.
        denom=whole**4*prod(1+z*x for z in poles for x in xs)
        max_stationary_slack=abs(score.derivative()(displacement))*step/denom
        interpolated=sum(num(displacement)*u for num,u in zip(masses,probabilities))/whole**4
        if abs(target-interpolated)>comparison*max_stationary_slack:
            gain=first_height*step/((endpoint+step).sqrt()+endpoint.sqrt())
            print('squared-scale exclusion increment',step.str(8),'scale exclusion increment',gain.str(12))
            print('reference probability gap',(target-interpolated).str(11),'upper loss correction',(comparison*max_stationary_slack).str(11))
            print('interpolation bound',comparison.str(11),'stationarity slack',max_stationary_slack.str(11))
            return gain
    raise AssertionError('no strict exclusion found at the tested scales')
