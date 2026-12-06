"""Independent complete scalar-row residue check by direct q convolution.

Scientific validation of bounded generated coefficients, not a mocked unit test.
No native helper, source receipt or live carrier norm is consulted.  Given
qr,qi shaped (sectors,sectors,N), verify_row returns one Python integer: the
sum over every scalar column of chord2(S-W*trunc(S/W)), where
S_(i,s),(j,t) = sum_(k,u) q(k-i)[s,u] q(j-k)[u,t].
Negative lags mean q(-d)=q(d)^*.  Scalar columns are envelope-major (j,t).
"""
from pathlib import Path
import hashlib,json
import numpy as np


def _chord2(re,im):
    x,y=sorted((abs(int(re)),abs(int(im))),reverse=True)
    if 12*y<=5*x:
        return 2*x+(2*y+4)//5
    if 4*y<=3*x:
        return (7*x+4*y+3)//4
    return (53*x+46*y+34)//35


def _trunc(x,w):
    return (-1 if x<0 else 1)*(abs(x)//w)


def _prepare(qr,qi,row_index,residue_divisor):
    ar,ai=np.asarray(qr),np.asarray(qi)
    assert ar.ndim==3 and ar.shape==ai.shape
    L,L2,N=ar.shape
    assert L==L2 and L>0 and N>0
    assert np.issubdtype(ar.dtype,np.integer) and np.issubdtype(ai.dtype,np.integer)
    # Convert extrema to Python integers BEFORE abs or int64 conversion.
    M=max(abs(int(a.min())) for a in [ar,ai])
    M=max(M,*(abs(int(a.max())) for a in [ar,ai]))
    assert M<2**63
    # Every convolution component is <=N*M^2; the complex difference/sum
    # and sum over L sector directions are <=2*N*L*M^2.
    # The strict margin also bounds all np.int64 products and accumulations.
    assert 2*N*L*M*M<2**62, ('unsafe direct convolution width',N,L,M)
    assert isinstance(row_index,(int,np.integer)) and 0<=int(row_index)<N*L
    assert isinstance(residue_divisor,int) and 0<residue_divisor<2**62
    ar=ar.astype(np.int64,copy=False);ai=ai.astype(np.int64,copy=False)
    assert np.array_equal(ar[:,:,0],ar[:,:,0].T)
    assert np.array_equal(ai[:,:,0],-ai[:,:,0].T), 'q(0) must be Hermitian'
    # Signed lag arrays indexed d+(N-1), d=-(N-1),...,N-1.
    fullr=np.empty((L,L,2*N-1),dtype=np.int64)
    fulli=np.empty_like(fullr)
    fullr[:,:,N-1:]=ar;fulli[:,:,N-1:]=ai
    if N>1:
        fullr[:,:,:N-1]=ar[:,:,1:][:,:,::-1].transpose(1,0,2)
        fulli[:,:,:N-1]=-ai[:,:,1:][:,:,::-1].transpose(1,0,2)
    i,s=divmod(int(row_index),L)
    return fullr,fulli,N,L,i,s


def direct_square_row(qr,qi,row_index):
    """Return exact S row as (real,imag) int64 arrays shaped (N,L).

    Independent direct linear convolution; no block-Toeplitz endpoint update.
    The entire N-cell sum and both finite boundaries occur in A[k].
    """
    fr,fi,N,L,i,s=_prepare(qr,qi,row_index,2**28)
    out_r=np.zeros((N,L),dtype=np.int64)
    out_i=np.zeros_like(out_r)
    for u in range(L):
        # A[k]=q(k-i)[s,u], k=0,...,N-1.
        aa_r=fr[s,u,N-1-i:2*N-1-i]
        aa_i=fi[s,u,N-1-i:2*N-1-i]
        assert aa_r.shape==aa_i.shape==(N,)
        for t in range(L):
            # B[d+(N-1)]=q(d)[u,t]. The target convolution coefficient
            # at j+(N-1) is sum_k q(k-i)[s,u] q(j-k)[u,t].
            bb_r=fr[u,t];bb_i=fi[u,t]
            out_r[:,t]+=np.convolve(aa_r,bb_r)[N-1:2*N-1]-np.convolve(aa_i,bb_i)[N-1:2*N-1]
            out_i[:,t]+=np.convolve(aa_r,bb_i)[N-1:2*N-1]+np.convolve(aa_i,bb_r)[N-1:2*N-1]
    return out_r,out_i


def verify_row(qr,qi,row_index,residue_divisor=2**28):
    """Return exact complete scalar-row twice-residue ceiling (Python int).

    Default W=2^28 matches D=2^20,E=4096. Optional W supports finite
    independent scientific diagnostics. The caller compares this result to
    the independently produced native row receipt; this function reads none.
    """
    _prepare(qr,qi,row_index,residue_divisor)
    sr,si=direct_square_row(qr,qi,row_index)
    total=0
    for re,im in zip(sr.flat,si.flat):
        re,im=int(re),int(im)
        ur=re-residue_divisor*_trunc(re,residue_divisor)
        ui=im-residue_divisor*_trunc(im,residue_divisor)
        assert abs(ur)<residue_divisor and abs(ui)<residue_divisor
        total+=_chord2(ur,ui)
    return total


def _direct_entry(qr,qi,row_index,col_index):
    L,_,N=qr.shape
    i,s=divmod(row_index,L);j,t=divmod(col_index,L)
    def q(d,s,t):
        if d>=0:return int(qr[s,t,d]),int(qi[s,t,d])
        return int(qr[t,s,-d]),-int(qi[t,s,-d])
    re=im=0
    for k in range(N):
        for u in range(L):
            a,b=q(k-i,s,u);c,d=q(j-k,u,t)
            re+=a*c-b*d;im+=a*d+b*c
    return re,im


def self_check():
    rng=np.random.default_rng(2452026)
    count=0;cases=0;rows=0
    for N in range(1,8):
        for L in range(1,5):
            for rep in range(3):
                qr=rng.integers(-700,701,size=(L,L,N),dtype=np.int64)
                qi=rng.integers(-700,701,size=(L,L,N),dtype=np.int64)
                # Include a nonzero Hermitian q(0), although actual q(0)=0.
                qr[:,:,0]=qr[:,:,0]+qr[:,:,0].T
                qi[:,:,0]=qi[:,:,0]-qi[:,:,0].T
                for r in range(N*L):
                    sr,si=direct_square_row(qr,qi,r)
                    for c,(a,b) in enumerate(zip(sr.flat,si.flat)):
                        assert (int(a),int(b))==_direct_entry(qr,qi,r,c)
                        count+=1
                    for W in [17,2**28]:
                        expected=0
                        for c in range(N*L):
                            a,b=_direct_entry(qr,qi,r,c)
                            expected+=_chord2(a-W*_trunc(a,W),b-W*_trunc(b,W))
                        assert verify_row(qr,qi,r,W)==expected
                        count+=1
                    rows+=1
                cases+=1
    # Explicit empty truncation and negative quotient boundary diagnostics.
    for x in [-(2**28)-1,-(2**28),-1,0,1,2**28,2**28+1]:
        assert abs(x-2**28*_trunc(x,2**28))<2**28
        count+=1
    # Unsafe-width inputs must fail BEFORE native int64 convolution.
    try:
        verify_row(np.full((1,1,2),2**61,dtype=np.int64),np.zeros((1,1,2),dtype=np.int64),0)
    except AssertionError:
        count+=1
    else:
        raise AssertionError('unsafe input was admitted')
    report={'status':'pass','assertions':count,'complete_small_rows':rows,'small_matrix_cases':cases,
            'input_scope':'seeded bounded integer matrices only; no live carrier data or norm receipts read',
            'formula':'conv(A[k]=q(k-i)[s,u], B[d+N-1]=q(d)[u,t])[j+N-1]',
            'width_guard':'2*N*L*max_component^2 < 2^62 before int64 arithmetic',
            'interface':'verify_row(qr,qi,row_index,residue_divisor=2**28) -> Python int',
            'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'limits':['Complete selected rows only, not all 5632 rows of every actual carrier.',
                      'Scientific production checker; no compiler or Lean invocation.',
                      'The modulus chord is the retained proved ceiling; a different row-summation algorithm supplies independent indexing/arithmetic evidence.']}
    (Path(__file__).parent/'review-direct-row.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    self_check()
