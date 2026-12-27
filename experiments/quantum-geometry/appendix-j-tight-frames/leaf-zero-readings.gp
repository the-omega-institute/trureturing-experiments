\\ Zero readings on the fifteen leaf circles: models and support primes (PARI/GP 2.15.4).
\\ Run: gp -q leaf-zero-readings.gp > zero.log; then python3 leaf-zero-readings.py zero.log
default(recover,0);default(parisizemax,1000000000);
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];q=matdiagonal([1,7,7])/7884;g=V~*matdiagonal([1,7,7])*V;
cross(A,B)=[A[2]*B[3]-A[3]*B[2],A[3]*B[1]-A[1]*B[3],A[1]*B[2]-A[2]*B[1]]~;
checks=0;ok(c,msg)=if(!c,print("FAIL ",msg);quit(1));checks++;
rf(t)=abs(numerator(t)*denominator(t));
ints(f)={my(c=content(f));f/c*core(numerator(c)*denominator(c))};
\\ the vectors e of leaf_circles.py for the reversed circles
REV=[[1,2,[25975682/25651251,-167972/117129,-8086/117129]~],[3,4,[-123332/1784193,7980/8147,263/8147]~],[4,3,[-1613161/1094781,8799/19996,33725/19996]~]];
row=0;
emit(i,j,sg,A,Q,z)={
  my(D=7/3*Q^-1-A*A~,T=D*Q,gg=matdet(T),G=gg*z^2,J=poldisc(charpoly(T,y),y)*z^6,dQ=matdet(Q),K=Q-D^-1);
  my(rt=matdet(T-matid(3))*z^2);
  ok(type(G)=="t_POL"&&poldegree(G)==4&&polisirreducible(G),"G irreducible quartic");
  ok(type(J)=="t_POL"&&poldegree(J)==12,"J of degree 12");
  \\ two completing lines orthogonal => det(T - I) = 0, but z^2 det(T - I) is an irreducible quartic
  ok(type(rt)=="t_POL"&&poldegree(rt)==4&&polisirreducible(rt),"z^2 det(T-I) irreducible quartic");
  \\ the six anchor inner products: no zero at a rational parameter or at infinity
  my(P=A~*Q*A);
  for(m=1,4,for(n=m+1,4,my(w=P[m,n]);
    ok(w!=0&&poldegree(numerator(w))>=poldegree(denominator(w))&&#select(f->poldegree(f)==1,factor(numerator(w))[,1])==0,"anchor zero")));
  my(bad=simplify(2*3*7*73*denominator(content(z))*denominator(content(A*z))));bad*=rf(dQ)*denominator(content(Q))*rf(content(G))*rf(content(J));ok(type(bad)=="t_INT","integral bad product");
  my(F=G/content(G),big=abs(numerator(polresultant(F,z)*polresultant(F,J/content(J)))));
  ok(big!=0,"spectral resultant");
  for(m=1,4,my(a=A[,m],n=Q*a,X=-dQ*a~*Q*(T^2-2*T+gg*matid(3))*a);
    \\ the square class of minus the determinant of K on the plane q-orthogonal to a
    ok(-n~*matadjoint(K)*n==X/gg,"adjugate identity");
    my(H=X*z^2);
    ok(type(H)=="t_POL"&&poldegree(H)==4,"H is a quartic");
    if(m==i,ok(H==polcoef(H,0)*z^2,"moving leaf"));
    my(R=abs(numerator(polresultant(F,H/content(H)))));ok(R!=0,"mixed resultant");
    my(N=bad*rf(content(H))*gcd(big,R),S=Vec(factor(N)[,1]));
    row++;print([row,Vec(ints(G)),Vec(ints(H)),S,[i,j,sg,m]]));
};
for(i=1,4,for(j=1,4,if(i!=j,my(w=V[,i],u=V[,j],d=w~*q*u,e=w-d*u,h=7/(6*7884)*q^-1*cross(u,w),z=1+219*x^2,v=d*u+((1-219*x^2)*e+2*x*h)/z,A=V);A[,i]=v;emit(i,j,1,A,q,z))));
{foreach(REV,r,my(i=r[1],j=r[2],kl=setminus([1..4],Set([i,j])),o=concat([j],kl),Q=matrix(3,3,k,l,g[o[k],o[l]]*if(k+l==5,-1,1))/7884,d=g[i,j]/7884,u=[1,0,0]~,e=r[3],h=cross(Q*u,Q*e),k0=h~*Q*h/(e~*Q*e),z=1+k0*x^2,v=d*u+((1-k0*x^2)*e+2*x*h)/z,A=matrix(3,4));
  ok(u~*Q*e==0&&e~*Q*e==1-d^2,"reversed leaf");
  for(k=1,3,A[,o[k]]=matid(3)[,k]);A[,i]=v;emit(i,j,-1,A,Q,z));}
print(["end",row,checks]);
quit
