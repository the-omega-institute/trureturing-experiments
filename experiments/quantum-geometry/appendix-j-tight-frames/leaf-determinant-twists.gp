\\ Determinant twists on the original leaf circle with leaf 3 and centre 4 (PARI/GP 2.15.4).
\\ Run: gp -q leaf-determinant-twists.gp
default(recover,0);default(parisizemax,2000000000);
install("hyperell_locally_soluble","lGG","hloc");
checks=0;ok(c,msg)=if(!c,print("FAIL ",msg);quit(1));checks++;
nd(t)=abs(numerator(t)*denominator(t));
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];Q=matdiagonal([1,7,7])/7884;
cross(A,B)=[A[2]*B[3]-A[3]*B[2],A[3]*B[1]-A[1]*B[3],A[1]*B[2]-A[2]*B[1]]~;
w=V[,3];u=V[,4];dd=w~*Q*u;e=w-dd*u;h=7/(6*7884)*Q^-1*cross(u,w);z=1+219*x^2;
v=dd*u+((1-219*x^2)*e+2*x*h)/z;
D0=7*Q^-1/3-V*V~+w*w~;T=(D0-v*v~)*Q;G=matdet(T)*z^2;U=matdet(T-matid(3))*z^2;
F=G/content(G);J=(z^2+4*U)/content(z^2+4*U);
ok(Vec(F)==[611229877633,-3167197244,2550948590,-14593900,10310521],"F");
\\ det(DQ) = G/z^2 lies in the square class of 219 F(t)
ok(issquare(content(G)/219),"square class 219");
ok(polisirreducible(F)&&subst(F,x,0)==3211^2,"F irreducible, F(0) = 3211^2");

\\ ---------------------------------------------------------------- 1. the sixteen support primes
\\ Outside N, D0 is integral and unimodular, Q is unimodular and z v is integral.
ok(denominator(D0)==1,"D0 integral");
ok(setminus(Set(factor(denominator(z*v))[,1]),Set([2,3,73]))==[],"denominators of z v");
N=2*3*7*73*nd(matdet(D0*Q))*nd(content(G))*nd(content(z^2+4*U));
A=abs(N*pollead(F)*polresultant(F,z)*polresultant(F,J));
S=[2,3,5,7,11,17,23,37,73,263,331,863,644057,7837657,4388776190277717540583,6058445909350056282479];
ok(vecmin(apply(isprime,S))==1,"primality of S");
foreach(S,p,while(A%p==0,A/=p));
removable=26575212071;
ok(A==removable&&isprime(removable),"support product");
\\ the extra prime divides only the leading coefficient of F: in the finite chart F and z J have
\\ no common root modulo it, and at infinity z and J are units
ok(pollead(F)==23*removable&&N%removable!=0,"extra prime");
ok(poldegree(gcd(F*Mod(1,removable),z*J*Mod(1,removable)))==0&&pollead(z)*pollead(J)%removable!=0,"extra prime removable");

\\ ---------------------------------------------------------------- 2. seven local filters
\\ first cone: [C(K)] = B0 + (G/d*, U/e*) with B0 = [C(Q - D0^-1)] (leaf-circle-residues.md, (1))
Af=(V*V~-w*w~)*Q;dstar=-matdet(Q)*matdet(4/3-Af);estar=matdet(Q)*matdet(7/3-Af);
dcl=core(numerator(dstar)*denominator(dstar));ecl=core(numerator(estar)*denominator(estar));ok(dcl==-6148033&&ecl==83743,"d*, e*");
inv(M,p)={my(k=M[1,1],m=matdet(M[1..2,1..2]),d=matdet(M));ok(k&&m&&d,"diagonal");hilbert(-m,-k*d/m,p)};
B=Q-D0^-1;Bp=concat([2],Vec(factor(nd(B[1,1])*nd(matdet(B[1..2,1..2]))*nd(matdet(B)))[,1]));
ok(select(p->inv(B,p)==-1,Set(Bp))==[2,23,331]&&inv(B,0)==-1,"B0 ramified at infinity, 2, 23, 331");
places=[2,3,7,11,23,73,331];
reps(p)={if(p==2,return([1,3,5,7,2,6,10,14]));my(r=2);while(kronecker(r,p)!=-1,r++);[1,r,p,p*r]};
cl(n,p)={my(k=valuation(n,p),r=n/p^k);if(p==2,4*(k%2)+(lift(Mod(r,8))-1)/2,2*(k%2)+(kronecker(r,p)==-1))};
\\ at 23: if v_23(d) is odd, t reduces to a root of F modulo 23, namely -5 or infinity
ok(Set(lift(polrootsmod(F,23)))==[18]&&pollead(F)%23==0,"roots of the binary form F modulo 23: 18 and infinity");
ok(valuation(subst(z,x,-5),23)==0&&valuation(subst(U,x,-5),23)==0&&valuation(pollead(U),23)==0&&valuation(content(U),23)==0&&valuation(pollead(z),23)==0,"z and U are 23-integral with unit values at -5 and at infinity");
ok(hilbert(23/dstar,subst(U,x,-5)/estar,23)==1&&hilbert(23/dstar,pollead(U)/estar,23)==1,"symbols at 23");
accept(p)={my(rs=reps(p),l=List());
  foreach(rs,r,if(!hloc(219*F*r,p),next);
    if((p==2||p==23||p==331)&&cl(r,p)==cl(dcl,p),next);
    if(p==23&&cl(r,p)==2,next);
    listput(l,cl(r,p)));Set(Vec(l))};
Acc=apply(accept,places);
ls=List();
{forvec(m=vector(#S,k,[0,1]),my(d=prod(k=1,#S,S[k]^m[k]));if(vecmin(vector(#places,i,setsearch(Acc[i],cl(d,places[i]))>0)),listput(ls,d)));}
L=vecsort(Vec(ls));ok(#L==16,"sixteen classes");
print("sixteen classes: ",L);

\\ ---------------------------------------------------------------- 3. Jacobians and rank bounds
mm(d)=219*d/gcd(219,d)^2;
R=vector(16);
{for(k=1,16,my(d=L[k],E=ellminimalmodel(ellinit(ellfromeqn(y^2-mm(d)*F))),tor=elltors(E)[1],r=ellrank(E));
  ok(tor==1,"trivial torsion");R[k]=[d,r[2],r[3]];print("  d = ",d,": torsion 1, rank upper bound ",r[2],", s = ",r[3]));}
ok(vecsort(apply(t->t[2],R))==concat([[0,0],vector(12,i,1),[2,2]]),"rank bounds 12 x 1, 2 x 2, 2 x 0");
zero=select(t->t[2]==0,R);ok(#zero==2&&zero[1][3]==2&&zero[2][3]==2,"rank zero twists with s = 2");
print("rank zero twists: ",apply(t->t[1],zero));

\\ ---------------------------------------------------------------- 4. local solubility of the sixteen C_d
plist=setunion(S,Set(Vec(factor(abs(poldisc(F)))[,1])));
lsol(f,p)={if(p<=1600,return(hloc(f,p)));
  if(content(f)%p,for(t=0,512,my(a=subst(f,x,t));if(a%p&&kronecker(a,p)==1,return(1))));
  my(g=f/content(f),r=lift(polrootsmod(g,p)));
  for(j=1,#r,if(subst(deriv(g),x,r[j])%p,return(1)));0};
{foreach(L,d,my(f=mm(d)*F);ok(subst(f,x,0)>0,"real point");
  ok(poldisc(f)!=0,"squarefree");
  foreach(setunion(plist,Set(Vec(factor(2*219*d)[,1]))),p,ok(lsol(f,p),"local point")));}

print("PASS ",checks," checks");
quit
