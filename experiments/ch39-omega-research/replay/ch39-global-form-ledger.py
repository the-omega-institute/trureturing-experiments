"""四种全局群在同一代绝对迹处容许的完全手征谱。"""
from collections import defaultdict
from functools import cache
from pathlib import Path
from runpy import run_path

base = run_path(str(Path(__file__).with_name("ch39-chiral-ledger-index-cutoff.py")))


def enumerate_ledgers(limit,quotient):
    rows = base["species"](limit,quotient)
    pure = [i for i,r in enumerate(rows) if r.costs[:2]==(0,0)]
    pure.sort(key=lambda i:rows[i].label[-1],reverse=True)

    @cache
    def charges(types,budget,linear,cubic):
        if len(types)<=2:
            low = rows[types[-1]].label[-1]
            answer = []
            if len(types)==2:
                i = types[0]
                high = rows[i].label[-1]
                k,rem = divmod(cubic-low**2*linear,high*(high**2-low**2))
                if rem:
                    return []
                linear -= k*high
                cubic -= k*high**3
                budget -= abs(k)*high*high
                if k:
                    answer.append((i,k))
            k,rem = divmod(linear,low)
            if rem or low**3*k!=cubic or low**2*abs(k)!=budget:
                return []
            if k:
                answer.append((types[-1],k))
            return [answer]
        i = types[0]
        n = rows[i].label[-1]
        results = []
        for k in range(-(budget//(n*n)),budget//(n*n)+1):
            for rest in charges(types[1:],budget-abs(k)*n*n,linear-k*n,cubic-k*n**3):
                results.append(([(i,k)] if k else [])+rest)
        return results

    def partial(types):
        def walk(indices,budget,anomaly,items):
            if len(indices)==0:
                yield budget,anomaly,items
                return
            i = indices[0]
            r = rows[i]
            maximum = min(b//c for b,c in zip(budget,r.costs) if c)
            for k in range(-maximum,maximum+1):
                rem = tuple(b-abs(k)*c for b,c in zip(budget,r.costs))
                a = tuple(z+k*v for z,v in zip(anomaly,r.anomalies))
                yield from walk(indices[1:],rem,a,items+([(i,k)] if k else []))
        return walk(types,(limit,limit,30*limit),(0,)*5,[])

    weak = defaultdict(list)
    for rem,a,items in partial([i for i,r in enumerate(rows) if r.costs[0]==0 and r.costs[1]]):
        weak[limit-rem[1],a[2]].append((30*limit-rem[2],a[3],a[4],items))
    result = set()
    for rem,a,colored in partial([i for i,r in enumerate(rows) if r.costs[0]]):
        if rem[0] or a[0] or a[1]:
            continue
        for used,g,y,colorless in weak.get((rem[1],-a[2]),[]):
            if used>rem[2]:
                continue
            for singlets in charges(tuple(pure),rem[2]-used,-a[3]-g,-a[4]-y):
                indices,signed=zip(*(colored+colorless+singlets))
                result.add(base["ledger"](rows,indices,signed))
    return result


def verify():
    all_sets = {}
    for d in (1,2,3,6):
        assert not enumerate_ledgers(2,d)
        all_sets[d] = enumerate_ledgers(4,d)
    assert all_sets[6]<=all_sets[3]<=all_sets[1] and all_sets[6]<=all_sets[2]<=all_sets[1]
    counts = [len(all_sets[d]) for d in (1,2,3,6)]
    assert counts==[166,2,1,1]
    for d in (1,2):
        spectra = all_sets[d]
        dimensions = []
        for rep in spectra:
            flipped = sorted(((q,p,s,n),k) if n else ((p,q,s,0),-k) for (p,q,s,n),k in rep)
            sign = 1 if flipped[0][1]>0 else -1
            partner = tuple((label,k*sign) for label,k in flipped)
            assert partner in spectra and partner!=rep
            dimensions.append(sum((p+1)*(q+1)*(p+q+2)*(s+1)//2*abs(k) for (p,q,s,n),k in rep))
        assert min(dimensions)==15 and dimensions.count(15)==2
    print("双倍非阿贝尔指数四时，四种全局群的完全手征谱类数",counts)
    print("二阶商额外解",next(iter(all_sets[2]-all_sets[6])))


if __name__=="__main__":
    verify()
