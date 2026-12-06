"""Exact integer certificate for the referenced parallel three-call problem.

The saved integer matrices include the rational square witnesses. Verification
uses integer arithmetic for PSD residuals, tester normalization, and both
objective bounds. No eigensolver or optimizer is required.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('VECLIB_MAXIMUM_THREADS','1')
from pathlib import Path
from fractions import Fraction
import json,numpy as np
import parallel_probe as p
folder=Path(__file__).resolve().parent
D=10**8
LD=10**9

def projectors_int():
 vv=np.array([e.reshape(-1)/4 for e in p.E]).T
 pp=[]
 for w in p.rot:
  v=np.kron(w,np.eye(16))@vv
  pp.append(v@v.conj().T)
 pp=np.array(pp)
 assert np.array_equal(pp.imag,np.zeros_like(pp.imag))
 pi=np.rint(pp.real*64).astype(np.int64)
 assert np.array_equal(pp.real,pi/64)
 for a in pi:
  assert np.array_equal(a,a.T)
  assert np.array_equal(a@a,64*a)
  assert np.trace(a)==6400
  assert np.array_equal(np.einsum('oioj->ij',a.reshape(16,16,16,16)),400*np.eye(16,dtype=np.int64))
 return pi

def upper_gersh_int(a):
 return int(np.max(np.diag(a)+np.sum(np.abs(a),axis=1)-np.abs(np.diag(a))))

def lower_gersh_int(a):
 return int(np.min(np.diag(a)-np.sum(np.abs(a),axis=1)+np.abs(np.diag(a))))

def certify_psd(a_int,denominator,li):
 # Prove A-LL^t PSD by exact integer diagonal dominance.
 # All scale factors divide LD^2.
 assert LD*LD % denominator==0
 scale=LD*LD//denominator
 assert li.shape==(256,256) and li.dtype==np.int64
 assert not np.any(np.triu(li,1))
 assert np.max(np.abs(li))<10**9
 max_norm2=max(sum(int(x)*int(x) for x in row) for row in li)
 assert max_norm2<2**61
 assert int(np.max(np.abs(a_int)))*scale<2**61
 residual=scale*a_int-li@li.T
 assert int(np.max(np.abs(residual)))*256<2**61
 assert np.array_equal(residual,residual.T)
 lower=lower_gersh_int(residual)
 assert lower>=0, ('rational PSD certificate failed',lower)
 return lower

def verify():
 pi=projectors_int()
 z=np.load(folder/'parallel_certificate.npz',allow_pickle=False)
 assert int(z['D'])==D and int(z['L_denominator'])==LD
 ai=z['A'];hi=z['H']
 for a in ai:
  assert np.array_equal(a,a.T)
 primal_residuals=[certify_psd(a,D,l) for a,l in zip(ai,z['primal_L'])]
 # Common denominator D works because 1600 divides D.
 dual_residuals=[certify_psd(hi-(D//1600)*a,D,l) for a,l in zip(pi,z['dual_L'])]
 S=sum(ai)
 ptr=np.einsum('oioj->ij',S.reshape(16,16,16,16))
 lift=np.kron(np.eye(16,dtype=np.int64),ptr)
 assert np.array_equal(16*S,lift)
 e=max(0,upper_gersh_int(16*S-lift))
 den=int(np.trace(S))+16*e
 f=lift+e*np.eye(256,dtype=np.int64)-16*S
 assert lower_gersh_int(f)>=0
 assert np.array_equal(np.einsum('oioj->ij',lift.reshape(16,16,16,16)),16*ptr)
 rho_num=ptr+e*np.eye(16,dtype=np.int64)
 assert int(np.trace(rho_num))==den
 total=sum(64*a+f for a in ai)
 assert np.array_equal(total,4*np.kron(np.eye(16,dtype=np.int64),rho_num))
 num=sum(int(np.einsum('ij,ji->',a,64*b+f)) for a,b in zip(pi,ai))
 lower=Fraction(num,6400*den)
 hptr=np.einsum('oioj->ij',hi.reshape(16,16,16,16))
 upper=Fraction(upper_gersh_int(hptr),D)
 result={'scope':'Three parallel payloads, arbitrary finite reference memory, ordinary channel queries; no feedback between calls.',
 'lower_numerator':lower.numerator,'lower_denominator':lower.denominator,'lower_decimal':float(lower),
 'upper_numerator':upper.numerator,'upper_denominator':upper.denominator,'upper_decimal':float(upper),
 'gap':float(upper-lower),'rho_denominator':den,'slack_e_integer':e,
 'primal_psd_residual_margins_scaled_1e18':primal_residuals,'dual_psd_residual_margins_scaled_1e18':dual_residuals,
 'all_psd_claims_verified_by_exact_integer_diagonal_dominance':True}
 assert lower == Fraction(2203019181,4000821760)
 assert upper == Fraction(6883827,12500000)
 print(json.dumps(result,indent=2))

if __name__=='__main__':
 verify()
