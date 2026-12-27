\\ Orthogonal anchor-completion pairs on the 7884 four-cycles (PARI/GP 2.15.4).
\\ Run: gp -q certificate.gp > models.log; then python3 check.py models.log
default(parisizemax,800000000);
allrows=List();
V=[4,24,25,88;32,-12,14,2;10,30,29,-4]; original=V~*matdiagonal([1,7,7])*V/7884;
scales=[1,772/675,4/3,773/507];

\\ A nonzero primitive polynomial with a rootless projective reduction has no rational root.
chart(j,r,s)={
  my(kl=setminus([1,2,3,4],[1,j]));
  a=original[1,kl[1]]; b=original[1,kl[2]];
  c=original[j,kl[1]]; d=s*original[j,kl[2]];
  F=(1-y^2)*(1-x^2)-r*(a^2+b^2+c^2+d^2)+2*r*((a*c+b*d)*y+(a*b+c*d)*x-(a*d+b*c)*y*x)+r^2*(a*d-b*c)^2;
};
certificate(j,r,s,swapcase)={
  chart(j,r,s); if(swapcase,my(old=b);b=c;c=old;F=subst(subst(subst(F,x,ww),y,x),ww,y));
  my(X=Mod(x,F),T=7/3,bad0=y^2-1,ans=List());
  my(M=[1,y,a,b;y,1,c,d;a,c,1/r,X/r;b,d,X/r,1/r],W=matdiagonal([1,1,r,r]));
  my(n=X^2+y^2+r*(a^2+b^2+c^2+d^2),tri=r*((a*c+b*d)*y+(a*b+c*d)*X));
  my(poly=z^3-4*z^2+(6-n)*z-(4-2*n+2*tri),detT=subst(poly,z,T));
  my(U=T*M-M*W*M,L=(T-1)*U-M*W*U);
  my(f1=1-y^2-r*(a^2+c^2)+2*r*a*c*y,f2=1-y^2-r*(b^2+d^2)+2*r*b*d*y);
  my(pr=numerator(norm(detT)),Z=1);
  for(i=3,4,
    my(f=lift(L[i,i]-U[i,i]+detT*M[i,i]));
    if(poldegree(f,y)!=2 || poldisc(f,y)==0 || poldegree(gcd(f,f1*f2*(y^2-1)*pr),y)>0,error("not disjoint"));
    my(gg=(T^3-4*T^2+(6-(x^2+y^2+r*(a^2+b^2+c^2+d^2)))*T-(4-2*(x^2+y^2+r*(a^2+b^2+c^2+d^2))+2*r*((a*c+b*d)*y+(a*b+c*d)*x))));listput(allrows,[j,r,s,swapcase,i,vector(9,k,polcoef(polcoef(F,(k-1)%3,x),(k-1)\3,y)),vector(9,k,polcoef(polcoef(gg,(k-1)%3,x),(k-1)\3,y)),vector(3,k,polcoef(-r*f,k-1,y)),vector(3,k,polcoef(f1,k-1,y)),vector(3,k,polcoef(f2,k-1,y))]);Z*=f);
  if(poldisc(Z,y)==0,error("shared zero"));
  

};
for(j=2,4,foreach(scales,r,forstep(s=1,-1,-2,for(swapcase=0,1,certificate(j,r,s,swapcase)))));
rows=Vec(allrows);
for(k=1,96,my(v=rows[k]);if(v[8][3]!=1/3||v[9][3]!=-1||v[10][3]!=-1,error("leading coefficients")));
install("hyperell_locally_soluble","lGG",hloc);
fromb(v)={sum(i=0,8,v[i+1]*x^(i%3)*y^(i\3))};
ints(v)={my(a=content(v));(v/a)*core(numerator(a)*denominator(a))};
support(k)={my(v=rows[k],F=fromb(v[6]),g=fromb(v[7]),f=Polrev(v[8],y),d1=Polrev(v[9],y),d2=Polrev(v[10],y),RG=polresultant(F,g,x),rf=polresultant(f,RG,y),rd=polresultant(d1,d2,y),dv=lcm(apply(q->denominator(q),concat(v[6..10]))),c0=(7/3)^3-4*(7/3)^2+6*(7/3)-4,n=x^2+y^2+3*(c0-v[7][1]),ee=11/3-n,rr=polresultant(F,ee*(9-4*ee),x),both=polresultant(RG,rr*d1*d2,y),small=gcd(abs(numerator(rd*rf)),abs(numerator(both))));if(!small,error("intersection"));Set(concat(Vec(factor(6*73*dv*abs(numerator(v[2])*denominator(v[2])))[,1]),Vec(factor(small)[,1])))};
ells(k)={my(v=rows[k]);[ints(Polrev(v[8])*Polrev(v[9])),ints(Polrev(v[8])*Polrev(v[10]))]};
unitc(p)={if(p==2,return([1,3,5,7]));my(u=2);while(kronecker(u,p)!=-1,u++);[1,u]};
localmask(k,p)={my(q=ells(k),t=unitc(p),c=concat(t,p*t));select(a->hloc(a*q[1],p)&&hloc(a*q[2],p),c)};
classat(d,p)={my(e=valuation(d,p),u=d/p^e);if(p==2,return(lift(Mod(u,8))*2^(e%2)));if(kronecker(u,p)>0,1,unitc(p)[2])*p^(e%2)};
quartproj(k,b,i)={my(v=rows[k],f=Polrev(v[8]),z1=Polrev(v[8+i]),q=[-b,b*polcoef(z1,1)/2,0;b*polcoef(z1,1)/2,b*polcoef(z1,0),0;0,0,-1],p0=qfsolve(q));if(type(p0)=="t_INT",error("conic"));my(P=qfparam(q,p0)*[x^2,x,1]~);if(P~*q*P,error("conic parametrization"));my(fnew=sum(j=0,2,polcoef(f,j)*P[1]^j*P[2]^(2-j)));ints(b*fnew)};
newopt(k,bb)={my(S=support(k),t=Set(concat(Vec(primes([2,97])),select(p->p<3000,S))),ds=divisors(vecprod(S)));foreach(t,p,my(ok=Set(localmask(k,p)));ds=select(d->setsearch(ok,classat(d,p)),ds));my(f=Polrev(rows[k][8]),c=polcoef(f,1)*3/2,h=c^2-3*polcoef(f,0),ps=Set(concat(S,Vec(factor(6*abs(numerator(h)*denominator(h)))[,1]))));foreach(bb,b,my(q=select(d->#select(p->hilbert(3*d*b,h,p)<0,ps)==0,ds));for(i=1,2,my(U=quartproj(k,b,i),disc=poldisc(U),places=t);if(!disc||poldegree(U)!=4,error("square-free quartic"));foreach(S,p,if(disc%p&&polcoef(U,4)%p&&#polrootsmod(U,p)==0,q=select(d->d%p,q)));foreach(select(p->p<4000,places),p,my(ut=unitc(p),cs=Set(concat(ut,p*ut)),ok=select(a->hloc(a*U,p),cs));q=select(d->setsearch(ok,classat(d,p)),q)));foreach(q,d,print(["candidate",k,b,d])));};
possibleb(k)={my(v=rows[k],U=Polrev(v[9]),V=Polrev(v[10]),L=2*lcm(denominator(content(U)),denominator(content(V))),u=L^2*subst(U,x,x/L),w=L^2*subst(V,x,x/L),M=polcoef(u,0)+(polcoef(u,1)/2)^2,N=polcoef(w,0)+(polcoef(w,1)/2)^2,R=abs(polresultant(u,w)),S=Vec(factor(abs(2*M*N*R))[,1]),ts=divisors(vecprod(Vec(factor(R)[,1]))));select(b->#select(p->hilbert(-b,M,p)<0||hilbert(-b,N,p)<0,S)==0,ts)};
active=concat([[1..24],[33..40],[49..52],[57..60],[65..72],[85..88]]);
for(k=1,96,print(["model",k,apply(q->apply(a->[numerator(a),denominator(a)],q),rows[k][6..10])]));
for(ti=1,#active,my(k=active[ti],bb=possibleb(k));print(["classes",k,bb]);newopt(k,bb));
print(["end",#active]);
