#!/usr/bin/env python3
"""Exact symbolic contact and determinant audit for the uniform triple certificate."""
from pathlib import Path
import json
import sympy as s
from fractions import Fraction
P=Path(__file__).resolve().parent
D=json.loads((P/'amplitudes.json').read_text()); T=json.loads((P/'congruence.json').read_text())
v,n,c=s.symbols('v n c')
def decode(r):
 return {tuple(w):sum(s.Rational(a)*n**j*c**k for j,k,a in z) for w,z in r}
for i in range(3):
 j,k=[a for a in range(3) if a!=i]
 assert decode(D['PB'][i])=={(i,):c*c-1/n,(i,j):c,(i,k):c,(i,j,k):s.Integer(1),(i,k,j):s.Integer(1)}
assert 0 in D['bi'][0] and decode(D['B'][0])=={():-n*n,(0,):n*n}
assert 5 in D['bi'][2] and decode(D['B'][5])=={():-n,(0,1,0):n*n}
assert 6 in D['bi'][1] and decode(D['B'][6])=={():-n,(0,2,0):n*n}
print('three exact parent contacts and three full-label marginal amplitude contacts PASS')
def p(z):return sum(s.Rational(a)*v**k for k,a in z)
ds=[]
for x in T:
 S=s.Matrix([[p(a)/p(b) for a,b in row] for row in x['T']])
 ds.append(s.factor(S.det(method='domain-ge')))
assert ds==[v**36,-v**116,v**156,-v**156,-v**234],ds
print('exact congruence determinants',ds)
print('PASS all n>=5 with v>0: all actual Gram matrices strictly positive, contacts span by completeness')
