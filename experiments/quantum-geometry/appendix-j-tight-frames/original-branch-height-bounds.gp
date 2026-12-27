\\ Index one, a coefficient box and denominator bounds on the three original four-cycle branches (PARI/GP 2.15.4).
\\ See original-branch-height-bounds.md. Run from this directory: gp -q original-branch-height-bounds.gp
default(parisizemax,1000000000);
default(recover,0);
default(realprecision,60);
checks=0;ok(c,msg)=if(!c,error(msg));checks++;
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];G=V~*matdiagonal([1,7,7])*V/7884;
\\ ---------- the branch with missing edges 1j and kl, original scale and signs
setup(j)={my(s=setminus([1,2,3,4],[1,j]));KL=s;ca=G[1,s[1]];cb=G[1,s[2]];cc=G[j,s[1]];cd=G[j,s[2]];
 A=ca*cc+cb*cd;B=ca*cb+cc*cd;N=ca^2+cb^2+cc^2+cd^2;C=ca*cd+cb*cc;
 F=(1-x^2)*(1-y^2)-N+2*(A*x+B*y-C*x*y)+(ca*cd-cb*cc)^2;g=25/27-(x^2+y^2+N)/3-2*(A*x+B*y);
 D1=1-x^2-(ca^2+cc^2)+2*ca*cc*x;D2=1-x^2-(cb^2+cd^2)+2*cb*cd*x;
 h=D1*D2;aa=polcoef(h,3)/2;bb=(polcoef(h,2)-aa^2)/2;q=x^2+aa*x+bb;L=polcoef(h-q^2,1);M0=polcoef(h-q^2,0);
 E=ellinit([0,aa^2-4*bb,0,2*aa*L-4*M0,L^2]);
 DEN=lcm(apply(denominator,concat([E.a2,E.a4,E.a6,aa,bb,L,M0,A,B,C,N,ca,cb,cc,cd],concat(apply(f->concat(vector(3,i,vector(3,k,polcoef(polcoef(f,i-1,x),k-1,y)))),[F,g,D1,D2])))));
 my(w=(1-x^2)*y-B+C*x);ok(w^2-D1*D2==-(1-x^2)*F,"w^2=D1D2 on F=0");
 my(wr=(e)->polcoef(e,0,'W)+polcoef(e,2,'W)*h+'W*(polcoef(e,1,'W)+polcoef(e,3,'W)*h),tw=2*('W+q),uw=2*tw*x+aa*tw+L);
 ok(wr(uw^2-(tw^3+E.a2*tw^2+E.a4*tw+E.a6))==0,"(t,u) lies on E");
 ok(ellisoncurve(E,GENS[j-1])==[1,1,1,1,1]&&GENS[j-1][1][2]==0,"T,P1,...,P4 lie on E and T has order two");};
pt(X,Y)={my(t=2*((1-X^2)*Y-B+C*X+subst(q,x,X)));[t,2*t*X+aa*t+L]};
cl(t,p)={my(v=valuation(t,p),u=t/p^v);if(p==2,return(2^(v%2)*lift(Mod(numerator(u)*denominator(u),8))));my(n=2);while(kronecker(n,p)!=-1,n++);p^(v%2)*if(issquare(Mod(numerator(u)*denominator(u),p)),1,n)};
sqf(u)=core(numerator(u)*denominator(u));
\\ T and P1,...,P4 on E (the points of first-branch-two-isogeny-sieve.gp for j=2)
GENS=[[[-69454912849/331237083024, 0], [-209019987715/993711249072, 1984960189135/1101715240455513], [-68853290065/331237083024, 395677940/558962577603], [250153616405/110412361008, 26628070782775/5030663198427], [377287605695/331237083024, 1399221747385/558962577603]], [[-268075129/82809270756, 0], [-9518693107/20702317689, 2963309449793/4533807573891], [2689162630/6900772563, 2568369520255/3353775465618], [-37600459435/62106953067, 313095072514070/367238413485171], [-5253684205/62106953067, 21243633349015/367238413485171]], [[-422960356/20702317689, 0], [-144936256465/248427812268, 304502800126525/367238413485171], [59542273248115/208927790117388, 771227726578450105055/1307660339307515985774], [55278832859635/417607152422508, 1132668627190782618475/3695324049588474691686], [-6694164804957707/99653421711207204, 115008673925407867913/161601999697117478096361]]];
comb(j,k)={my(Q=[0]);for(i=1,5,Q=elladd(E,Q,ellmul(E,GENS[j-1][i],k[i])));Q};
\\ determinant classes: the 48 classes with 73 | d on (2,1) and the two on each of (3,1), (4,1)
src=readstr("four-cycle-determinant-covers.gp");eval(select(s->#s>5&&Vec(s)[1..5]==Vec("rows="),src)[1]);
DS=[select(d->d%73==0&&cl(d,17)!=cl(17,17),rows[1][3]),[219,38357054373219],[219,9079364266581311294697503085620688577430691617303763107243859]];
ok(#DS[1]==48&&vecmin(apply(d->d>0&&issquarefree(d),concat(DS))),"48 classes on (2,1); all classes positive squarefree");

\\ ---------- Section 2: minimal model, local index bound, rank bound, torsion
local2(j)={my(cg,E0=ellminimalmodel(E,&cg),Pt=apply(z->ellchangepoint(z,cg),GENS[j-1]),dsc=E0.disc,fa=factor(dsc)[,1]~,cb=1,cmax=2);
 ok(denominator(E0[1..5])==1&&dsc>0,"integral minimal model with positive discriminant");
 foreach(fa,p,my(vd=valuation(dsc,p),v4=valuation(E0.c4,p));ok(vd<12||v4<4,"minimal at p");cb*=if(v4==0,vd,4);cmax=max(cmax,if(v4==0,vd,4)));
 my(rk=ellrank(E0));ok(rk[2]==4,"machine rank bound four");
 my(gd=0);forprime(p=3,200,if(dsc%p,gd=gcd(gd,ellcard(E0,p))));ok(gd==2,"torsion of order two");
 [E0,Pt,2*cb,cmax]};

\\ ---------- Section 3: a lower bound for the canonical height on E_0
rootbr(f)={my(r=polrootsreal(f),k=40,br);ok(#r==3,"three real roots");
 br=vector(3,i,my(lo=floor(r[i]*2^k)/2^k,hi=lo+1/2^k);if(subst(f,x,lo)==0,[lo,lo],if(subst(f,x,hi)==0,[hi,hi],
  ok(subst(f,x,lo)*subst(f,x,hi)<0,"root bracket");[lo,hi])));
 ok(br[1][2]<br[2][1]&&br[2][2]<br[3][1],"disjoint brackets");br};
lambound(E0)={my(f=4*x^3+E0.b2*x^2+2*E0.b4*x+E0.b6,br=rootbr(f),k2=(br[3][1]-br[2][2])/(br[3][2]-br[1][1]),kap,t0,q0);
 ok(k2>0,"k'^2>0");kap=sqrt(k2);t0=sqrt((1+kap)*sqrt(kap)/2);q0=exp(-2*Pi*t0);
 ok(abs(imag(E0.omega[2]/E0.omega[1]))>=t0,"period ratio consistent");
 [log(E0.disc)/6+Pi*t0/3-2*log(2)-4*q0/(1-q0),kap,t0,q0]};

\\ ---------- Section 4: saturation by reductions at good primes
red0(P,p)=if(#P==1||denominator(P[1])%p==0,[0],Mod(1,p)*P);
chi(v,p)=(1-kronecker(v,p))/2;
\\ l=2: the components x -> chi(f_i(x)) of the Kummer map E(F_p)/2E(F_p) -> (F_p[x]/f)^*/squares, one per irreducible factor f_i of f mod p
kum2(E0,X,fi,p)={if(#X==1,return(vector(#fi)));my(v=vector(#fi,i,lift(subst(fi[i],x,X[1]))),z=select(i->v[i]==0,[1..#fi]),c=vector(#fi,i,if(v[i],chi(v[i],p),0)));
 ok(#z<=1,"separable cubic");if(#z,c[z[1]]=(vecsum(c)-c[z[1]])%2);c};
sat2(E0,Pt)={my(f=x^3+E0.b2/4*x^2+E0.b4/2*x+E0.b6/4,pts=concat(Pt[2..5],[Pt[1]]),r=[]);
 forprime(p=3,10^5,if(#r==5,break);if(E0.disc%p==0,next);
  my(fi=factor(Mod(1,p)*f)[,1]~,c=apply(P->kum2(E0,red0(P,p),fi,p),pts));
  for(i=1,#fi,my(M=concat(r,[vector(5,k,c[k][i])]));if(matrank(Mod(matconcat(M~),2))>#r,r=M)));
 ok(#r==5,"T,P1,...,P4 independent modulo 2E(Q)");#r};
\\ odd l: x -> discrete logarithm of (n/l)x at primes p with l || n=#E(F_p)
saturate(E0,Pt,bl,pcap=3*10^7)={my(todo=Map(),left=0,pmax=0,used=0);
 sat2(E0,Pt);forprime(l=3,bl,mapput(todo,l,[]);left++);
 forprime(p=3,pcap,if(!left,break);if(E0.disc%p==0,next);
  my(n=ellcard(E0,p),fa=factor(n),Ep=0);
  for(i=1,#fa[,1],my(l=fa[i,1],r);if(fa[i,2]!=1||l>bl||!mapisdefined(todo,l,&r),next);
   if(Ep==0,Ep=ellinit(E0,p));my(Q=apply(z->ellmul(Ep,red0(z,p),n/l),Pt[2..5]),g0=select(z->#z>1,Q));
   if(!#g0,next);my(Gq=g0[1],a=vector(4,s,if(#Q[s]==1,0,elllog(Ep,Q[s],Gq,l))));
   ok(vector(4,s,ellmul(Ep,Gq,a[s]))==Q,"discrete logarithms");
   my(M=concat(r,[a]));if(matrank(Mod(matconcat(M~),l))>#r,r=M);
   used++;if(#r==4,mapdelete(todo,l);left--;pmax=max(pmax,p),mapput(todo,l,r))));
 if(left,print("unsaturated: ",Vec(todo)));
 ok(!left,"every prime up to the bound is saturated");[pmax,used]};

\\ ---------- Section 5: the coefficient box
red(Q,p)=if(#Q==1||denominator(Q[1])%p==0,[0],Mod(1,p)*Q);
maskp(P,p,ds,qp,D1p,gq)={my(M=2^#ds-1,X,Y,hv,gv,s=0);if(#P==1||P[1]==0,return(M));X=(P[2]-aa*P[1]-L)/(2*P[1]);if(X^2==1,return(M));
 Y=(P[1]/2-subst(qp,x,X)+B-C*X)/(1-X^2);hv=subst(D1p,x,X);if(hv&&!issquare(219*hv),return(0));gv=subst(subst(gq,x,X),y,Y);
 for(k=1,#ds,if(!gv||(ds[k]%p&&issquare(ds[k]*gv)),s+=1<<(k-1)));s};
boxprep(j,ds,bx)={my(PR=List());forprime(p=11,850,if(DEN%p==0||valuation(E.disc,p),next);
  my(Ep=ellinit(E,p),gr=ellgroup(Ep,,1));if(#gr[2]!=1,next);my(n=gr[1],U=gr[3][1],v=[0],mk=vector(n),mp=Map(),qp=Mod(1,p)*q,D1p=Mod(1,p)*D1,gq=Mod(1,p)*g);
  for(i=0,n-1,mk[i+1]=maskp(v,p,ds,qp,D1p,gq);mapput(mp,v,i);v=elladd(Ep,v,U));ok(v==[0],"cyclic group order");
  my(gi=vector(5,k,my(r=red(GENS[j-1][k],p),z);ok(mapisdefined(mp,r,&z),"generator in the group");z));
  my(tb=vector(n,b,my(s=0);for(k=0,2*bx,if(mk[(b-1+(k-bx)*gi[5])%n+1],s+=1<<k));s));
  listput(PR,[n,gi,mk,tb,#select(z->!z,mk)/n]));
 vecsort(Vec(PR),(a,b)->sign(b[5]-a[5]))};
fullmask(PR,e,k1,k2,k3,k4,nd)={my(dm=(1<<nd)-1);for(i=1,#PR,my(pr=PR[i],gi=pr[2]);dm=bitand(dm,pr[3][(e*gi[1]+k1*gi[2]+k2*gi[3]+k3*gi[4]+k4*gi[5])%pr[1]+1]);if(!dm,break));dm};
boxsieve(j,ds,bx)={my(PR=boxprep(j,ds,bx),out=List(),full=(1<<(2*bx+1))-1,np=#PR);
 for(e=0,1,for(k1=-bx,bx,for(k2=-bx,bx,for(k3=-bx,bx,
  my(bits=full);
  for(i=1,np,my(pr=PR[i],gi=pr[2]);bits=bitand(bits,pr[4][(e*gi[1]+k1*gi[2]+k2*gi[3]+k3*gi[4])%pr[1]+1]);if(!bits,break));
  for(k=0,2*bx,if(bittest(bits,k),my(dm=fullmask(PR,e,k1,k2,k3,k-bx,#ds));if(dm,listput(out,[e,k1,k2,k3,k-bx]))))))));
 [np,Vec(out)]};
\\ the anchor of a surviving coefficient vector: 0 = x infinite, 1 = x=+-1, 2 = |x|>1, 3 = |x|<1
classify(j,k)={my(P=comb(j,k),X,Y);if(#P==1||P==[0,-L],return([0]));X=if(P[1]==0,-M0/L,(P[2]-aa*P[1]-L)/(2*P[1]));
 if(X^2==1,return([1]));Y=(P[1]/2-subst(q,x,X)+B-C*X)/(1-X^2);
 ok(subst(subst(F,x,X),y,Y)==0,"anchor on F=0");[if(abs(X)>1,2,3),X,Y]};

\\ ---------- Section 7: denominators of the missing edges
l1(P)=vecsum(apply(abs,Vec(P)));
denvec(v)=fold(lcm,apply(denominator,v));
denbound(j,hb)={my(dup1='s^4-E.b4*'s^2-2*E.b6*'s-E.b8,dup2=4*'s^3+E.b2*'s^2+2*E.b4*'s+E.b6,d0=denvec(concat(Vec(dup1),Vec(dup2))),dmax=d0*max(l1(dup1),l1(dup2)),
  U=2*(2+abs(aa)+abs(bb)),XX='s^2-4*q*'s-4*(L*x+M0),T2=2*((1-x^2)*y-(B-C*x)+q),rr=polresultant(F,'s-T2,x),fa=factor(rr),YY=0,out=[]);
 foreach(GENS[j-1][2..5],P,my(D=ellmul(E,P,2));ok(D[1]==subst(dup1,'s,P[1])/subst(dup2,'s,P[1]),"duplication formula"));
 ok(subst(XX,'s,2*((1-x^2)*y-B+C*x+q))==-4*(1-x^2)*F,"x-relation on F=0");
 for(i=1,#fa[,1],my(f=fa[i,1]);if(poldegree(f,'s)==2,YY=f,ok(poldegree(f,'s)==0,"other factors free of s");
   if(poldegree(f,y)>0,foreach(nfroots(,simplify(f)),r,ok(abs(r)>=1,"no rational root with |y|<1")))));
 ok(poldegree(YY,y)==2&&poldegree(YY,'s)==2,"(2,2) relation for y");ok(ca!=cb,"y=1 would force G_1k=G_1l");
 for(i=1,2,my(R=if(i==1,XX,YY),z=if(i==1,x,y),cf=vector(3,k,polcoef(R,k-1,'s)));cf*=denvec(concat(apply(Vec,cf)));
  ok(poldegree(gcd(gcd(cf[1],cf[2]),cf[3]),z)==0&&poldegree(cf[3],z)<=2&&poldegree(cf[2],z)<=2,"coprime coefficients of degree at most two");
  my(Mz=max(l1(cf[2]),l1(cf[3])),lb=(hb-log(dmax)/3-log(U*Mz))/(2*log(10)));out=concat(out,[lb]));
 [out,log(dmax)/3,log(U)]};

\\ ---------- run
HB=[4199,4689,3377];DB=[[891,890],[1000,999],[714,713]];ORIG=[[0,1,-1,-1,-1],[0,0,0,-1,0],[1,1,0,1,0]];
runbranch(j)={setup(j);
 my(kl=setminus([1,2,3,4],[1,j]),x0=G[1,j],y0=G[kl[1],kl[2]]);ok(comb(j,ORIG[j-1])==pt(x0,y0),"original anchor");
 my(l2=local2(j),E0=l2[1],Pt=l2[2],m=l2[3],cmax=l2[4]);
 my(lb=lambound(E0));ok(lb[1]>20.5,"canonical height above 20 on E_0");
 my(S=ellheightmatrix(E0,Pt[2..5]),reg=matdet(S),regu=ceil(reg),bl=floor(m*sqrt(regu)*2/400));
 ok(regu-reg>0.001,"regulator margin");
 ok(cmax<=bl,"bound covers every prime dividing the local index");
 my(sat=saturate(E0,Pt,bl));
 my(t1=getabstime(),bs=boxsieve(j,DS[j-1],24),cls=apply(k->classify(j,k),bs[2]));
 ok(#bs[2]==8,"eight coefficient vectors pass the sieve");
 ok(vecsort(apply(c->c[1],cls))==[0,0,1,1,1,1,2,3],"two at x=oo, four at x=+-1, one with |x|>1, one with |x|<1");
 for(i=1,8,if(cls[i][1]==2,ok(comb(j,bs[2][i])==[0,L]&&sqf(subst(D1,x,cls[i][2]))==-1,"the survivor with |x|>1 is (0,L), with [D1]=-1")));
 my(io=select(i->cls[i][1]==3,[1..8])[1]);ok(bs[2][io]==ORIG[j-1]&&cls[io][2..3]==[x0,y0],"the survivor with |x|<1 is the original anchor");
 ok(sqf(subst(D1,x,x0))==219&&sqf(subst(subst(g,x,x0),y,y0))==219,"original anchor classes 219,219");
 my(hm=625/vecmax(vector(4,i,(S^-1)[i,i])));ok(hm>HB[j-1]+0.1,"height bound");
 my(db=denbound(j,HB[j-1]));ok(apply(floor,db[1])==DB[j-1],"denominator exponents");
 printf("(%d,1): m=%d, height on E_0 > %.3f (k'>%.4f, q<%.4f), Reg=%.4f, primes up to %d saturated with %d reductions (largest p %d)\n",j,m,lb[1],lb[2],lb[4],reg,bl,sat[2],sat[1]);
 printf("   box: %d primes, survivors %s, classes %s; h>%.2f; log10 of denominators >= %.2f, %.2f (log c/3=%.2f, log U=%.2f)\n",bs[1],bs[2],apply(c->c[1],cls),hm,db[1][1],db[1][2],db[2],db[3])};
for(j=2,4,runbranch(j));
print("PASS ",checks," checks");
