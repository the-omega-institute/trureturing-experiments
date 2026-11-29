"""固定书中规范迹比例，按绝对指数分类最低的完全手征外尔谱。"""
from collections import Counter
from dataclasses import dataclass
from functools import cache
from itertools import product
from math import isqrt


@dataclass(frozen=True)
class Species:
    label: tuple
    costs: tuple
    anomalies: tuple
    dimension: int


def symmetric_weights(degree):
    # diag(1,1,-2) 在色对称幂上的整数权。
    return Counter({degree-3*k:degree-k+1 for k in range(degree+1)})


def color_moments(p,q):
    def tensor(a,b):
        result = Counter()
        for x,l in symmetric_weights(a).items():
            for y,r in symmetric_weights(b).items():
                result[x-y] += l*r
        return result
    weights = tensor(p,q)
    weights.subtract(tensor(p-1,q-1))
    assert min(weights.values())>=0
    return (sum(weights.values()), sum(m*x*x for x,m in weights.items())//6,
            -sum(m*x**3 for x,m in weights.items())//6)


def species(limit, quotient=6):
    output = []
    for p,q,s in product(range(4),repeat=3):
        color_dim,color_index,color_anomaly = color_moments(p,q)
        assert color_dim == (p+1)*(q+1)*(p+q+2)//2
        assert 12*color_index == color_dim*(p*p+q*q+p*q+3*p+3*q)
        assert 60*color_anomaly == color_dim*(p-q)*(p+2*q+3)*(2*p+q+3)
        dim = color_dim*(s+1)
        col = color_index*(s+1)
        weak = color_dim*s*(s+1)*(s+2)//6
        if col>limit or weak>limit:
            continue
        for n in range(isqrt(30*limit//dim)+1):
            if (2*(p-q)+3*s+n)%quotient or (n==0 and p<=q):
                continue
            costs = (col,weak,dim*n*n)
            anomalies = (color_anomaly*(s+1), col*n, weak*n, dim*n, dim*n**3)
            output.append(Species((p,q,s,n),costs,anomalies,dim))
    return sorted(output,key=lambda item:item.costs,reverse=True)


def ledger(rows,indices,multiplicities):
    # 所有重数整体变号视为同一个类。
    data = sorted((rows[i].label,k) for i,k in zip(indices,multiplicities) if k)
    sign = 1 if data[0][1]>0 else -1
    return tuple((label,k*sign) for label,k in data)


def census(rows,limit):
    @cache
    def possible(i,budget):
        if i==len(rows):
            return not any(budget)
        costs = rows[i].costs
        maximum = min(b//c for b,c in zip(budget,costs) if c)
        return any(possible(i+1,tuple(b-k*c for b,c in zip(budget,costs))) for k in range(maximum+1))

    result = set()
    unsigned = 0

    def visit(i,budget,configuration):
        nonlocal unsigned
        if not possible(i,budget):
            return
        if i==len(rows):
            unsigned += 1
            indices,absolute = zip(*configuration)
            for rest in product((1,-1),repeat=len(indices)-1):
                signed = [a*b for a,b in zip(absolute,(1,)+rest)]
                if all(sum(k*rows[j].anomalies[t] for j,k in zip(indices,signed))==0 for t in range(5)):
                    result.add(ledger(rows,indices,signed))
            return
        costs = rows[i].costs
        maximum = min(b//c for b,c in zip(budget,costs) if c)
        for k in range(maximum+1):
            remaining = tuple(b-k*c for b,c in zip(budget,costs))
            visit(i+1,remaining,configuration+([(i,k)] if k else []))

    visit(0,(limit,limit,30*limit),[])
    return unsigned,result


def separate_color_check(rows,limit):
    # 独立枚举有色与无色两半。签名重数直接进入反常，按残余整数组合两半。
    def half(types,colorful):
        out = {}
        def visit(i,budget,anomaly,config):
            if i==len(types):
                if colorful and (budget[0] or anomaly[0] or anomaly[1]):
                    return
                used = (limit-budget[1],30*limit-budget[2])
                key = (*used,*anomaly[2:])
                out.setdefault(key,[]).append(config)
                return
            j = types[i]
            row = rows[j]
            maximum = min(b//c for b,c in zip(budget,row.costs) if c)
            for k in range(-maximum,maximum+1):
                remaining = tuple(b-abs(k)*c for b,c in zip(budget,row.costs))
                totals = tuple(a+k*x for a,x in zip(anomaly,row.anomalies))
                visit(i+1,remaining,totals,config+([(j,k)] if k else []))
        visit(0,(limit,limit,30*limit),(0,)*5,[])
        return out
    with_color = half([i for i,row in enumerate(rows) if row.costs[0]],True)
    no_color = half([i for i,row in enumerate(rows) if not row.costs[0]],False)
    result = set()
    for (w,x,aw,ag,ay),left in with_color.items():
        for a,b in product(left,no_color.get((limit-w,30*limit-x,-aw,-ag,-ay),())):
            indices,signed = zip(*(a+b))
            result.add(ledger(rows,indices,signed))
    return result


def verify():
    unsigned_counts = [1,4,12,24,97,258,626,1724]
    standard = {(1,0,1,1):1,(1,0,0,4):-1,(0,1,0,2):1,(0,0,1,3):-1,(0,0,0,6):1}
    for limit,expected_count in zip(range(2,17,2),unsigned_counts):
        rows = species(limit)
        count,solutions = census(rows,limit)
        assert count==expected_count
        assert solutions==separate_color_check(rows,limit)
        standard_classes = 0
        extra = []
        for solution in solutions:
            if limit%4==0 and dict(solution)=={r:k*(limit//4) for r,k in standard.items()}:
                standard_classes += 1
            else:
                dimension = sum(abs(k)*next(r.dimension for r in rows if r.label==lab) for lab,k in solution)
                extra.append((dimension,solution))
        assert standard_classes==int(limit%4==0)
        assert [d for d,_ in extra]==({14:[39],16:[60]}.get(limit,[]))
        print("双倍非阿贝尔指数",limit,"无向候选",count,"整体共轭类",len(solutions))
        for dimension,configuration in extra:
            print("额外表示",dimension,configuration)


if __name__=="__main__":
    verify()
