"""Check the rational three-mean design for two hidden phases in B and F."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

P = [(Q(0),Q(1)),(Q(0),Q(-1)),(Q(1,2),Q(1,2)),
     (Q(-1,2),Q(-1,2)),(Q(1,2),Q(-1,2)),(Q(-1,2),Q(1,2))]
C = [[Q(x,10**6) for x in row] for row in
     [[154400,0,421760],[200,0,-1000],[134250,317544,183430],
      [288450,-682456,-393810],[288450,682456,-393810],
      [134250,-317544,183430]]]
r, cut, Y, F = Q(1144,3125), Q(1,5), Q(73,100), Q(50053,50000)

def ham(p,q):
    a,x,y,z=p; b,u,v,w=q
    return (a*b-x*u-y*v-z*w,a*u+x*b+y*w-z*v,
            a*v-x*w+y*b+z*u,a*w+x*v-y*u+z*b)

def star(p): return (p[0],-p[1],-p[2],-p[3])

def numerator(word):
    a,b,c,d=[(1,*word[i:i+3]) for i in (0,3,6,9)]
    l,t=ham(c,a),ham(d,b)
    return tuple(-(l[0]*t[i]+t[0]*l[i]) for i in (1,2,3))

def trace16(l,t,q):
    left,right=ham(l,q),star(ham(t,q))
    return sum(ham(ham(left,tuple(int(i==j) for i in range(4))),right)[j]
               for j in range(4))

def row_certificate():
    words=list(product((-1,1),repeat=12))
    native={}
    for word in words:
        n=numerator(word)
        assert all(x%8==0 for x in n)
        native[word]=tuple(Q(x,8) for x in n)
        a,b,c,d=[(1,*word[i:i+3]) for i in (0,3,6,9)]
        l,t=ham(c,a),ham(d,b)
        for k in range(3):
            q=(1,*tuple(int(k==j) for j in range(3)))
            assert trace16(l,t,q)-trace16(l,t,star(q))==64*native[word][k]
    answer=[]
    for block in range(4):
        for family,offsets in [('B',(0,2)),('F',(1,2))]:
            h,k=[3*block+i for i in offsets]
            hist={}; reps={}
            for word in words:
                if word[h]!=-1 or word[k]!=-1: continue
                completions=[]
                for sh,sk in product((-1,1),repeat=2):
                    w=list(word); w[h],w[k]=sh,sk
                    completions.append(native[tuple(w)])
                m=tuple(sum(row[i] for row in completions)/4 for i in range(3))
                zero=list(word); zero[h]=zero[k]=0
                assert m==tuple(Q(x,8) for x in numerator(zero))
                orientation=-1 if m[2]<0 else 1
                m=tuple(orientation*x for x in m)
                hist[m]=hist.get(m,0)+1
                reps.setdefault(m,{'visible_word_with_hidden_zeros':zero,
                                   'orientation':orientation})
            assert sum(hist.values())==1024
            top={(x,y) for x,y,z in hist if z==1}
            expected=set(P)|{(Q(0),Q(0))}
            if family=='F': expected={(y,x) for x,y in expected}
            assert top==expected
            for x,y,z in hist:
                assert abs(x)<=2 and abs(y)<=2
                assert z==1 or 0<=z<=Q(3,4)
            selected=[]
            for p in P:
                x,y=p if family=='B' else p[::-1]
                selected.append({'row':list(map(str,(x,y,Q(1)))),**reps[(x,y,Q(1))]})
            answer.append({'family':family,'hidden_positions_one_based':[h+1,k+1],
                           'visible_classes':1024,'distinct_rows':len(hist),
                           'selected_class_representatives_in_matrix_order':selected})
    return answer

def matrix_certificate():
    M=[[Q(1)]*6,[p[0] for p in P],[p[1] for p in P]]
    MC=[[sum(M[i][j]*C[j][k] for j in range(6)) for k in range(3)] for i in range(3)]
    assert MC==[[Q(int(i==j)) for j in range(3)] for i in range(3)]
    slacks={}
    for j,(a,bx,by) in enumerate(C):
        if j==1: continue
        slack=a*a-r*r*(bx*bx+by*by)
        assert a>0 and slack>0
        slacks[str(j+1)]=str(slack)
    assert C[1]==[Q(1,5000),Q(0),Q(-1,1000)]
    apex=[a+by*Y for a,bx,by in C]
    assert apex[1]==-Q(53,100000)
    assert all(x>0 for j,x in enumerate(apex) if j!=1)
    assert sum(abs(x) for x in apex)==F
    K=Y*cut/r-F*r
    coverage=Q(1,20)*K-(F-1)
    assert K>0 and coverage>0
    strict=(1+2*r)**2-3
    assert strict>0  # r > (sqrt(3)-1)/2.
    sin2=Q(405317,30313442)
    half_angle_sin2=lambda x:4*x*x/(1+x*x)**2
    lo=sin2-half_angle_sin2(Q(1,20))
    hi=half_angle_sin2(Q(3,50))-sin2
    assert lo>0 and hi>0
    lower_gap=Q(1,16)-8*Q(3,50)**2
    assert lower_gap>0
    return {'C_rows_z_x_y':[[str(x) for x in row] for row in C],
            'physical_rows_x_y_z':[[str(x),str(y),'1'] for x,y in P],
            'MC':[[str(x) for x in row] for row in MC],
            'certified_R_coefficient':str(r),
            'five_Cauchy_Schwarz_squared_slacks':slacks,
            'apex_before_normalization':list(map(str,apex)),
            'apex_norm':str(F),
            'negative_apex_coefficient_after_normalization':str(apex[1]/F),
            'coverage_K':str(K),'coverage_margin_at_t_1_over_20':str(coverage),
            'improvement_square_margin':str(strict),
            'sin2_lambda':str(sin2),'t_lower_bound':'1/20','t_upper_bound':'3/50',
            'lower_t_squared_sine_margin':str(lo),'upper_t_squared_sine_margin':str(hi),
            'lower_row_gap_squared_margin':str(lower_gap)}

if __name__ == "__main__":
    matrix_certificate()
    row_certificate()
    print("Verified the rational B/F design and all 8,192 associated visible classes.")
