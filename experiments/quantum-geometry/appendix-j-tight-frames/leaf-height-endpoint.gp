\\ Two exceptional parameters of the height sieve and the endpoint t = 57/1762 (PARI/GP 2.15.4).
\\ Run: gp -q leaf-height-endpoint.gp
default(recover,0);default(parisizemax,2000000000);
install("hyperell_locally_soluble","lGG","hloc");
checks=0;ok(c,msg)=if(!c,print("FAIL ",msg);quit(1));checks++;
V0=[4,24,25,88;32,-12,14,2;10,30,29,-4];q=matdiagonal([1,7,7])/7884;
cross(A,B)=[A[2]*B[3]-A[3]*B[2],A[3]*B[1]-A[1]*B[3],A[1]*B[2]-A[2]*B[1]]~;
\\ anchors of the original circle (leaf i, centre j) at the parameter t
anchors(i,j,t)={my(w=V0[,i],u=V0[,j],d=w~*q*u,e=w-d*u,h=7/(6*7884)*q^-1*cross(u,w),V=V0);
  V[,i]=d*u+((1-219*t^2)*e+2*t*h)/(1+219*t^2);V};
smooth(D)=matdet(D)!=0&&poldisc(charpoly(D*q))!=0&&matdet(D*q-1)!=0;
\\ direction quartic of the fibre through a rational point P of the first cone
quartic(H,K,P)={my(l=qfparam(K,P)*[x^2,x,1]~,f=-l~*H*matadjoint(K)*H*l,c=content(f));
  ok(l~*K*l==0,"parametrization");f*core(numerator(c)*denominator(c))/c};

\\ ---------------------------------------------------------------- 1. (leaf 4, centre 2, t = -14/25)
V=anchors(4,2,-14/25);D=7/3*q^-1-V*V~;H=D^-1;K=q-H;
ok(qfsign(D)==[3,0]&&smooth(D),"positive definite smooth fibre");
P=qfsolve(K);ok(type(P)=="t_COL"&&P~*K*P==0,"rational point of the first cone");
f=quartic(H,K,P);ok(poldegree(f)==4&&poldisc(f)!=0,"quartic");
ok(hloc(f,5)==0,"no point of the direction quartic over Q_5");
print("(4,2,-14/25): first cone point ",P~,", the direction quartic has no point over Q_5");

\\ ---------------------------------------------------------------- 2. (leaf 4, centre 3, t = 57/1762)
V=anchors(4,3,57/1762);D=7/3*q^-1-V*V~;H=D^-1;K=q-H;T=D*K;
ok(qfsign(D)==[3,0]&&smooth(D),"positive definite smooth fibre");
\\ the two new signed edges
ok(V[,4]~*q*V[,1]==17964308/27351567&&V[,4]~*q*V[,2]==-3694058/9117189&&V[,4]~*q*V[,3]==V0[,4]~*q*V0[,3],"edges");
P=[-16000621,1486502,-2332849]~;ok(P~*K*P==0,"first cone point");
fr=quartic(H,K,P);
f=Pol([218250057565413671571337180129,-86698238956351071525122678720,-443684975173688667854552733923,38028482777705195694634536624,452569049218394188311264277203]);
\\ an explicit isomorphism: (c x + d)^4 fr((a x + b)/(c x + d)) = lambda^2 f(x)
Mt=[-44830462679467,25326688282729;306301048,-173042853];
g=simplify((Mt[2,1]*x+Mt[2,2])^4*subst(fr,x,(Mt[1,1]*x+Mt[1,2])/(Mt[2,1]*x+Mt[2,2])));
lam2=simplify(g/f);ok(matdet(Mt)!=0&&type(lam2)=="t_INT"&&issquare(lam2),"isomorphism with the reduced model");
ok(polisirreducible(f)&&poldisc(f)!=0,"f irreducible and squarefree");
\\ local points: x = 0 at the real place, and the primes of 2 disc(f)
plist=Set(concat([2],Vec(factor(abs(poldisc(f)))[,1])));
ok(subst(f,x,0)>0,"real point");
foreach(plist,p,ok(isprime(p)&&hloc(f,p),"local point"));
print("(4,3,57/1762): W is smooth, y^2 = f(x) has points over R and every Q_p (primes of 2 disc(f): ",plist,")");

\\ ---- 2a. the Hilbert symbol certificate: W(Q) is empty
h=Pol([68506142326812246006001851002103120416939,-82792208946034622423793703720326497075228,90734210690377796473096531148997852074640]);
dd=-1942691115935524479619252133;a=pollead(h);HH=h/a;
L=(1390705083846973641891824273847738377562742765629080667866502*x-183696641108052883449780233465582924536156017533372657800887)/65643575773409695347146116804986455638769117472002807897621;
G=(f-dd*L^2)/HH;
ok(type(G)=="t_POL"&&poldegree(G)==2&&f==dd*L^2+HH*G,"f = d L^2 + H G");
ok(dd<0&&a>0&&poldisc(h)<0&&valuation(pollead(f),257)==1,"signs; no rational point at infinity");
hom(p,X,Z,n)=sum(i=0,n,polcoef(p,i)*X^i*Z^(n-i));
S=[2,3,7,23,151,257,269,3943,13877,159437,10250743,181441133,4606452957149,89126027956218677,2336924861958464550709,2693753215318175279813,12865504079043208474299683];
ok(vecmin(apply(isprime,S))==1,"primality of S");
n=abs(2*a*dd*poldisc(f)*denominator(content(L))*denominator(content(G)));
foreach(S,p,while(n%p==0,n/=p));ok(n==1,"support of 2 a d disc(f) and the denominators");
ok(a%2&&denominator(content(L))%2&&denominator(content(G))%2,"2-integrality");
\\ p = 2: at a primitive (X, Z) with f(X, Z) = 0, 1, 4 mod 8, H(X, Z) is odd and (d, H)_2 = 1
{for(X=0,7,for(Z=0,7,if(X%2==0&&Z%2==0,next);
  if(setsearch([0,1,4],hom(f,X,Z,4)%8)==0,next);
  my(e=lift(Mod(hom(HH,X,Z,2),8)));ok(e%2==1&&hilbert(dd,e,2)==1,"symbol at 2")));}
neg=List();
{foreach(S,p,if(p==2||kronecker(dd,p)==1,next);
  if(dd%p==0,
    \\ p | d: H is a unit square off the central disc and in the class of -disc(h)/(4 a^2) on it
    ok(valuation(dd,p)==1&&valuation(poldisc(h),p)==1&&a%p!=0,"ramified prime");
    ok(hilbert(dd,-poldisc(h)/(4*a^2),p)==1,"symbol on the central disc");next);
  if(p==23||p==257,
    my(rr=Vec(lift(polrootsmod(h,p))));ok(rr==[if(p==23,11,64)],"root of h");
    ok(kronecker(subst(f,x,rr[1]),p)==-1,"no point in the disc of the root");
    if(p==23,ok(a%23!=0,"unit leading coefficient at 23"),
      ok(valuation(a,p)==1&&valuation(content(G),p)==1&&valuation(pollead(G),p)==1,"valuations at 257");
      listput(neg,p));next);
  ok(a%p!=0&&denominator(content(L))%p!=0&&denominator(content(G))%p!=0,"units");
  ok(poldegree(gcd(f*Mod(1,p),h*Mod(1,p)))==0,"f, h coprime modulo p"));}
ok(Vec(neg)==[257],"only 257 negative");
print("Hilbert symbol (d, H(x)): -1 at 257 and +1 at every other place on W; W(Q) is empty");

\\ ---------------------------------------------------------------- 3. irrational readings at t = 57/1762
\\ readings of lines are proportional to cos^2 in q; T = D K = H^-1 K, and I + T = D q
M=qfparam(K,P);ell=M*[x^2,x,1]~;ok(ell~*K*ell==0,"cone parametrization");
ok(matid(3)+T==D*q&&trace(T)==0,"trace");
det3(a,b,c)=matdet(Mat([a,b,c]));
\\ equal squared readings from v to the two null lines of the plane H-orthogonal to l
dif(l,v)={my(zz=D*q*v);det3(l,zz,T*((l~*H*l)*zz-(l~*H*zz)*l))};
\\ (a) a rational first line: the five known lines (four anchors and l) see the conjugate pair
\\ with unequal readings at every rational parameter, including the parameter at infinity
{for(i=1,5,my(v=if(i<5,V[,i],ell),g=dif(ell,v),fa=factor(g/content(g))[,1]);
  ok(poldegree(g)>0&&#select(r->poldegree(r)==1,fa)==0&&apply(poldegree,fa~)==if(i<5,[6],[4,6]),"rational root");
  my(l0=M[,1],v0=if(i<5,V[,i],l0));ok(dif(l0,v0)!=0,"parameter at infinity");
  print("  known line ",i,": factor degrees ",apply(poldegree,fa~)));}
\\ (b) the explicit table over a real quadratic field
B=matker(Mat(P~*H));Mp=B*[x,1]~;f0=Mp~*K*Mp;fq=f0/content(f0);
ok(poldegree(fq)==2&&polisirreducible(fq)&&poldisc(fq)>0,"real quadratic");
ok(core(poldisc(fq))==68365049455720090486567357,"the field Q(sqrt(68365049455720090486567357))");
rt=Mod(x,fq);z6=subst(Mp,x,rt);z7=subst(Mp,x,-polcoef(fq,1)/pollead(fq)-rt);
Z=concat(concat(concat(V,P),z6),z7);Gm=Z~*q*Z;Nd=matdiagonal(vector(7,i,Gm[i,i]));I7=matid(7);Pr=3/7*Nd^-1*Gm;
ok(Pr^2==Pr&&trace(Pr)==3&&vecmin(vector(7,i,Pr[i,i]==3/7))==1,"frame projection");
c0=97/195;v0=7/45;S0=(I7+v0*(Pr-3*I7/7))/7;R0=(I7+v0/c0*(Pr-3*I7/7))/7;tau=trace(S0^2);
ok(S0^2==tau*R0&&trace(R0)==1,"fixed state equation");
Y=matrix(8,8,i,j,if(i<=7&&j<=7,S0[i,j]*S0[j,i]/tau,0));
israt(a)=type(a)!="t_POLMOD"||poldegree(lift(a))<=0;
nirr=sum(i=1,8,sum(j=1,8,!israt(Y[i,j])));
ok(sum(i=1,8,sum(j=1,8,Y[i,j]))==1&&nirr==20,"twenty irrational readings");
ok(vecmin(vector(7,i,Y[i,i]==675/4753))==1&&vecmin(vector(7,i,sum(j=1,8,Y[i,j])==1/7))==1,"diagonal and row sums");
\\ the fifth function of a line l is the squared reading between the other two lines
A=ell~*H*ell;Nf=concat(vector(4,i,(ell~*q*V[,i])^2),[-ell~*H*matadjoint(K)*H*ell/matdet(H)]);
cq2(a,b)=(a~*q*b)^2/((a~*q*a)*(b~*q*b));
ok(cq2(z6,z7)==(-P~*H*matadjoint(K)*H*P/matdet(H))/(P~*H*P),"fifth function on the explicit table");
ok(ell~*q*ell==A&&vecmin(vector(4,i,V[,i]~*q*V[,i]==1))==1,"the anchor functions are squared cosines");
print("explicit table over Q(sqrt(",core(poldisc(fq)),")): ",nirr," irrational readings out of 64");
\\ (c) no rational line: two functions of one group that are rational at an irrational real parameter
\\ take equal values at a conjugate parameter, so the parameter is a root of the elimination resultant
diffnum(n)=simplify((n*subst(A,x,y)-subst(n,x,y)*A)/(x-y));
bothrat(n1,n2,hh)=my(aa=Mod(A,hh));aa!=0&&poldegree(lift(Mod(n1,hh)/aa))<=0&&poldegree(lift(Mod(n2,hh)/aa))<=0;
Eset=List();
{for(i=1,4,for(j=i+1,5,my(g=polresultant(diffnum(Nf[i]),diffnum(Nf[j]),y),ff);ok(g!=0,"positive-dimensional coincidence");ff=factor(g)[,1];for(k=1,#ff,if(poldegree(ff[k])>1&&polsturm(ff[k])>0&&bothrat(Nf[i],Nf[j],ff[k]),listput(Eset,[i,j,ff[k]])))));}
mask(hh)=select(i->poldegree(lift(Mod(Nf[i],hh)/Mod(A,hh)))<=0,[1..5]);
ok(apply(r->[r[1],r[2]],Vec(Eset))==[[1,2],[1,3],[2,3],[3,4]]&&vecmax(apply(r->poldegree(r[3]),Vec(Eset)))==2,"four real quadratic exceptions");
{foreach(Eset,r,my(hh=r[3],s=factor(polresultant(hh,ell~*H*subst(ell,x,y),x))[,1]);ok(mask(hh)==[r[1],r[2]],"two rational functions");foreach(s,ss,my(s1=subst(ss,y,x));ok(poldegree(s1)==4&&polisirreducible(s1)&&mask(s1)==[],"the other two lines"));print("  exception (",r[1],",",r[2],"): the other two lines have quartic parameters, all readings irrational"));}
print("PASS ",checks," checks");
quit
