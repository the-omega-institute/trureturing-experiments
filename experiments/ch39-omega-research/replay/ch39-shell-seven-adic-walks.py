"""Four prescribed shell walk lengths realise every probability on a finite septenary grid."""
from math import ceil, floor
from pathlib import Path
from runpy import run_path
import json

source=run_path(str(Path(__file__).with_name("ch39-shell-common-walk-top.py")))
prime=7
period=342
seeds=(8,1,6,2)


def matrix_product(left,right,modulus):
    columns=list(zip(*right))
    return [[sum(a*b for a,b in zip(row,col))%modulus for col in columns] for row in left]


def power(matrix,k,modulus):
    result=[[int(i==j) for j in range(len(matrix))] for i in range(len(matrix))]
    while k:
        if k%2:
            result=matrix_product(result,matrix,modulus)
        matrix=matrix_product(matrix,matrix,modulus)
        k//=2
    return result


def counts(matrix,k,modulus):
    return [sum(row)%modulus for row in power(matrix,k,modulus)]


def certificate():
    matrix=source["certificate"]()["quotient"]
    first=power(matrix,period,prime**2)
    identity=[[int(i==j) for j in range(4)] for i in range(4)]
    correction=[]
    for i,row in enumerate(first):
        diff=[v-one for v,one in zip(row,identity[i])]
        assert all(v%prime==0 for v in diff)
        correction.append([v//prime%prime for v in diff])
    slopes=[]
    for i,k in enumerate(seeds):
        vector=counts(matrix,k,prime)
        assert vector[i]==0
        slopes.append(sum(a*b for a,b in zip(correction[i],vector))%prime)
    assert slopes==[1,4,4,2]
    examples={}
    for label,(lo,hi) in source["parent"]["bands"].items():
        h=1
        while ceil(lo*prime**h)>floor(hi*prime**h):
            h+=1
        lengths=list(seeds)
        for m in range(1,h):
            modulus=prime**(m+1)
            for i,k in enumerate(lengths):
                residual=counts(matrix,k,modulus)[i]
                assert residual%prime**m==0
                digit=-(residual//prime**m)*pow(slopes[i],-1,prime)%prime
                lengths[i]+=period*prime**(m-1)*digit
        assert all(counts(matrix,k,prime**h)[i]==0 for i,k in enumerate(lengths))
        examples[label]=dict(first_septenary_precision=h,denominator=prime**h,
                             smallest_numerator=ceil(lo*prime**h),largest_numerator=floor(hi*prime**h),
                             prescribed_lengths=lengths)
    return dict(prime=prime,period=period,quotient=matrix,base_lengths=seeds,
                first_lift_matrix_mod_7=correction,unit_lift_coefficients=slopes,examples=examples)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
