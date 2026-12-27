\\ Local anchors with three completing lines on the four-cycle covers, freely and on fixed rational cosets (PARI/GP 2.15.4).
\\ See four-cycle-local-completions.md. Run from this directory: gp -q four-cycle-local-completions.gp
default(parisizemax,2000000000);
default(recover,0);
checks=0;ok(c,msg)=if(!c,error(msg));checks++;
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];G=V~*matdiagonal([1,7,7])*V/7884;
ents(Mt)=concat(vector(#Mt,k,Vec(Mt[,k])));
\\ ---------- the branch (j,r): anchor curve F=0, residual determinant g, minors D1,D2, Weierstrass model E, forms C,Q
setup(j,r)={my(s=setminus([1,2,3,4],[1,j]));JJ=j;RR=r;KL=s;ca=G[1,s[1]];cb=G[1,s[2]];cc=G[j,s[1]];cd=G[j,s[2]];
 A=r*(ca*cc+cb*cd);B=r*(ca*cb+cc*cd);N=r*(ca^2+cb^2+cc^2+cd^2);C=r*(ca*cd+cb*cc);
 F=(1-x^2)*(1-y^2)-N+2*(A*x+B*y-C*x*y)+(r*(ca*cd-cb*cc))^2;g=25/27-(x^2+y^2+N)/3-2*(A*x+B*y);
 D1=1-x^2-r*(ca^2+cc^2)+2*r*ca*cc*x;D2=1-x^2-r*(cb^2+cd^2)+2*r*cb*cd*x;
 h=D1*D2;aa=polcoef(h,3)/2;bb=(polcoef(h,2)-aa^2)/2;q=x^2+aa*x+bb;L=polcoef(h-q^2,1);M0=polcoef(h-q^2,0);
 E=ellinit([0,aa^2-4*bb,0,2*aa*L-4*M0,L^2]);t0=2*bb+polcoef(D1,0)+polcoef(D2,0);
 my(Mg=[1,x,ca,cb;x,1,cc,cd;ca,cc,1/r,y/r;cb,cd,y/r,1/r],Wt=matdiagonal([1,1,r,r]),U=7/3*Mg-Mg*Wt*Mg,n=x^2+y^2+N,tt=A*x+B*y);
 Cpol=((g-(11/3-n))*Mg+3*U-(7/3*U-Mg*Wt*U))[1..3,1..3];Qpol=Mg[1..3,1..3];
 my(hh=z^3-4*z^2+(6-n)*z-(4-2*n+2*tt));h43=subst(hh,z,4/3);hdisc=poldisc(hh,z);
 DEN=lcm(apply(denominator,concat([E.a2,E.a4,E.a6,aa,bb,L,B,C,r,ca,cb,cc,cd],concat(apply(f->concat(vector(5,i,vector(5,k,polcoef(polcoef(f,i-1,x),k-1,y)))),concat([F,g,D1,D2],concat(ents(Cpol),ents(Qpol))))))));
 \\ identities: discriminant, Weierstrass model, residual operator
 ok(poldisc(F,y)==4*D1*D2&&poldisc(D1*D2)!=0,"smooth (2,2) anchor curve");
 my(w=(1-x^2)*y-B+C*x);ok(w^2-D1*D2==-(1-x^2)*F,"w^2=D1D2 on F=0");
 my(wr=(e)->polcoef(e,0,'W)+polcoef(e,2,'W)*h+'W*(polcoef(e,1,'W)+polcoef(e,3,'W)*h),tw=2*('W+q),uw=2*tw*x+aa*tw+L);
 ok(wr(uw^2-(tw^3+E.a2*tw^2+E.a4*tw+E.a6))==0,"(t,u) lies on E");
 ok(wr((tw-t0)*(-D1)-('W-D1)^2)==0,"t-t0=(w-D1)^2/(-D1), so the Kummer class of a point is [-D1]");
 \\ direct check of C=gQ-Q adj(T) in the function field Q(y)[x]/(F)
 my(Qm=Mod(Qpol,F),c4=Qm^(-1)*Mod([cb,cd,y/r]~,F),T=7/3*matid(3)-(matdiagonal([1,1,r])*Qm+r*c4*c4~*Qm));
 ok(trace(T)==3&&matdet(T)==Mod(g,F)&&matdet(T-matid(3))==Mod(h43,F),"tr T=3, det T=g, det(T-I)=h(4/3)");
 ok(matdet(T)*Qm-Qm*matadjoint(T)==Mod(Cpol,F),"C=gQ-Q adj(T)");
 ok(matdet(Qpol)==D1/r&&Mod(matdet(Cpol),F)==Mod(D1/r*g^2*h43,F),"det Q=D1/r, det C=(D1/r)g^2 h(4/3)");
 \\ the Kummer class at the rational two-torsion point T0=(t0,0) is also [-D1]
 my(XY=xy([t0,0]),fp=subst(deriv(x^3+E.a2*x^2+E.a4*x+E.a6),x,t0),k0=-fp*subst(D1,x,XY[1]));
 ok(ev(F,XY[1],XY[2])==0&&k0!=0&&issquare(k0),"[f'(t0)]=[-D1(T0)]");};
pt(X,Y)={my(t=2*((1-X^2)*Y-B+C*X+subst(q,x,X)));[t,2*t*X+aa*t+L]};
xy(P)={my(t=P[1],u=P[2],X=(u-aa*t-L)/(2*t),w=t/2-subst(q,x,X));[X,(w+B-C*X)/(1-X^2)]};
kum(P)={my(z=P[1]-t0);if(z==0,z=subst(deriv(x^3+E.a2*x^2+E.a4*x+E.a6),x,t0));core(numerator(z)*denominator(z))};
cl(t,p)={my(v=valuation(t,p),u=t/p^v);if(p==2,return(2^(v%2)*lift(Mod(numerator(u)*denominator(u),8))));my(n=2);while(kronecker(n,p)!=-1,n++);p^(v%2)*if(kronecker(numerator(u)*denominator(u),p)==1,1,n)};
\\ square class of a p-adic number known to its precision: 1 square, -1 nonsquare, 0 undetermined (or zero)
sqclass(v,p)={if(v==0,return(0));my(e=valuation(v,p),k=padicprec(v,p)-e);if(k<1,return(0));if(e%2,return(-1));if(k<if(p==2,3,1),return(0));if(issquare(v),1,-1)};
nz(v,p)=v!=0&&padicprec(v,p)>valuation(v,p);
ev(Mt,X,Y)=subst(subst(Mt,x,X),y,Y);
mats(X,Y)={my(gv=ev(g,X,Y),Cd=ev(Cpol,X,Y),Hd=gv*ev(Qpol,X,Y)-Cd);[gv,Cd,Hd,-Hd*matadjoint(Cd)*Hd]};
\\ exceptional primes of the branch together with all primes up to bnd
sbase(bnd)={my(res=polresultant(F,g,y),f=res/pollead(res),Q4=x^4,rh=polresultant(F,h43*hdisc,y));
 forstep(k=3,0,-1,Q4+=polcoef(f-Q4^2,4+k)*x^k/2);
 ok(poldegree(res)==8&&content(f-Q4^2)!=0&&rh!=0,"g has eight zeros, its norm is not a square, h(4/3)disc(h) is not identically zero on F=0");
 my(raw=[DEN,E.disc,poldisc(D1*D2),pollead(res),content(res),content(f-Q4^2),content(rh),pollead(rh),RR,ca,cb,cc,cd,A,B,C,N,2*3*7*73]);
 ok(vecmin(apply(t->t!=0,raw)),"exceptional quantities nonzero");
 my(S=Set(Vec(primes([2,bnd]))));foreach(raw,t,S=setunion(S,Set(factor(abs(numerator(t)*denominator(t)))[,1]~)));S};
\\ ---------- direction witnesses (the second three-line condition at a fixed anchor)
\\ modulo a good prime: v with C(v,v)=0, H(v,v)!=0, D(v,v) a nonzero square, C nonsingular
dirmod(Cd,Hd,Dd)={if(matdet(Cd)==0,return(0));
 my(e3=[0,0,1]~,co=Cd[3,3],p=co.mod,good=(v)->my(hv=v~*Hd*v,dv=v~*Dd*v);hv!=0&&dv!=0&&issquare(dv));
 for(c=0,p,my(v0=if(c<p,[1,c,0]~,[0,1,0]~),ln=2*(e3~*Cd*v0),cs=v0~*Cd*v0,ts=[]);
  if(co!=0,my(dl=ln^2-4*co*cs);if(issquare(dl),my(rt=sqrt(dl));ts=[(-ln+rt)/(2*co),(-ln-rt)/(2*co)]),if(ln!=0,ts=[-cs/ln]));
  foreach(ts,t,my(v=v0+t*e3);if(good(v),return(lift(v)))));
 if(co==0&&good(e3),return(e3));0};
\\ exact chart check over Q_p: v[ix]=(1,s,t), t the root of sign sg of C(v,v)=0
dirchk(Cd,Hd,Dd,p,ix,s,sg)={my(Cr=vecextract(Cd,ix,ix),Hr=vecextract(Hd,ix,ix),Dr=vecextract(Dd,ix,ix),co=Cr[3,3]);
 if(!nz(co,p),return(0));my(ln=2*(Cr[1,3]+Cr[2,3]*s),cs=Cr[1,1]+2*Cr[1,2]*s+Cr[2,2]*s^2,dl=ln^2-4*co*cs);
 if(sqclass(dl,p)!=1,return(0));my(v=[1,s,(-ln+sg*sqrt(dl))/(2*co)]~);nz(v~*Hr*v,p)&&sqclass(v~*Dr*v,p)==1};
\\ search in the charts with s=u/p^k
dirpad(Cd,Hd,Dd,p,U=12,K=2)={for(sh=0,2,my(ix=vector(3,i,1+(sh+i-1)%3));
  for(k=0,K,for(u=-U,U,if(k&&u%p==0,next);forstep(sg=1,-1,-2,if(dirchk(Cd,Hd,Dd,p,ix,u/p^k,sg),return([ix,u/p^k,sg]))))));0};
\\ a point of the conic C(v,v)=0 over Q_p: by probing, or (p odd) by diagonalization
conicpt(Cd,p,U=30,K=3)={for(sh=0,2,my(ix=vector(3,i,1+(sh+i-1)%3),Cr=vecextract(Cd,ix,ix),co=Cr[3,3]);if(!nz(co,p),next);
  for(k=0,K,for(u=-U,U,if(k&&u%p==0,next);my(s=u/p^k,ln=2*(Cr[1,3]+Cr[2,3]*s),cs=Cr[1,1]+2*Cr[1,2]*s+Cr[2,2]*s^2,dl=ln^2-4*co*cs);
   if(sqclass(dl,p)!=1,next);my(v=vector(3)~,w=[1,s,(-ln+sqrt(dl))/(2*co)]);for(i=1,3,v[ix[i]]=w[i]);return(v))));0};
pdiag(K,p)={my(T=matid(3),B=K);
 for(k=1,3,my(best=k,vb=oo,vo=oo,io=0,jo=0);
  for(i=k,3,my(vi=if(B[i,i]==0,oo,valuation(B[i,i],p)));if(vi<vb,vb=vi;best=i));
  for(i=k,3,for(j=i+1,3,my(vij=if(B[i,j]==0,oo,valuation(B[i,j],p)));if(vij<vo,vo=vij;io=i;jo=j)));
  if(vo<vb,T[,io]+=T[,jo];B=T~*K*T;best=io;vb=valuation(B[io,io],p));if(vb==oo,return(0));
  if(best!=k,my(c=T[,best]);T[,best]=T[,k];T[,k]=c;B=T~*K*T);
  for(l=k+1,3,T[,l]-=T[,k]*(B[k,l]/B[k,k]));B=T~*K*T);T};
dconic(d,p)={my(v=apply(c->valuation(c,p),d),X=[1,1,1],dd=d);
 for(i=1,3,my(e=v[i]\2);X[i]=p^(-e);dd[i]=d[i]/p^(2*e));
 my(u0=select(i->valuation(dd[i],p)==0,[1,2,3]));
 if(#u0<2,my(u1=setminus([1,2,3],u0));for(i=1,3,if(setsearch(u0,i),X[i]*=p;dd[i]*=p));dd/=p;u0=u1);
 my(o=setminus([1,2,3],u0),Y=vector(3));
 if(#u0==2,my(i=u0[1],j=u0[2],r=-dd[j]/dd[i]);if(sqclass(r,p)!=1,return(0));Y[j]=1;Y[i]=sqrt(r);Y[o[1]]=0,
  for(s=0,p-1,my(r=-(dd[1]+dd[3]*s^2)/dd[2]);if(sqclass(r,p)==1,Y=[1,sqrt(r),s];break));if(Y==vector(3),return(0)));
 vector(3,i,X[i]*Y[i])~};
conicpt2(Cd,p)={my(T=pdiag(Cd,p));if(T==0,return(0));my(dg=vector(3,i,(T~*Cd*T)[i,i]),Xs=dconic(dg,p));if(Xs==0,return(0));T*Xs};
\\ a value of a p-adic quartic f that is a nonzero square, with k nonzero: residues, then roots of the reduction
qwit(f,k,p,dep=0)={if(dep>12,return([]));
 my(co=Vec(f),val=vecmin(apply(c->if(c==0,oo,valuation(c,p)),co)));if(val==oo,return([]));
 foreach(co,c,if(c!=0&&padicprec(c,p)<=val,return([])));
 if(val%2==0,for(t=0,min(p-1,300),if(sqclass(subst(f,'T,t),p)==1&&nz(subst(k,'T,t),p),return([t]))));
 my(fb=Mod(1,p)*Pol(apply(c->if(c==0,0,lift(c/p^val)),co),'T));if(poldegree(fb)<1,return([]));
 foreach(polrootsmod(fb,p),z,my(zz=lift(z),w=qwit(subst(f,'T,zz+p*'T),subst(k,'T,zz+p*'T),p,dep+1));if(#w,return([zz+p*w[1]])));[]};
\\ parametrize the conic from one point e: v(T)=C(w,w)e-2C(e,w)w with w=a+Tb, and search the quartic D(v(T),v(T))
dirq(Cd,Hd,Dd,p)={my(e=if(p>2,conicpt2(Cd,p),0));if(e==0,e=conicpt(Cd,p));if(e==0,return(0));
 my(m=1,vm=oo);for(i=1,3,my(vi=if(e[i]==0,oo,valuation(e[i],p)));if(vi<vm,vm=vi;m=i));
 my(o=setminus([1,2,3],[m]),a=vector(3)~,b=vector(3)~);a[o[1]]=1;b[o[2]]=1;
 my(par=(tau)->my(w=a+tau*b);(w~*Cd*w)*e-2*(e~*Cd*w)*w,v=par('T),f=v~*Dd*v,k=v~*Hd*v,r=qwit(f,k,p),tau=0);
 if(#r,tau=r[1],my(fr=subst(polrecip(f),'T,p*'T),kr=subst(polrecip(k),'T,p*'T));
  if(poldegree(f)<4,fr*=('T*p)^(4-poldegree(f)));if(poldegree(k)<4,kr*=('T*p)^(4-poldegree(k)));
  r=qwit(fr,kr,p);if(!#r,return(0));tau=1/(p*r[1]));
 par(tau)};
\\ turn an approximate direction into an exact chart witness
dirfix(Cd,Hd,Dd,p,v)={my(vv=apply(c->if(c==0,oo,valuation(c,p)),v));
 forvec(pr=[[1,3],[1,3],[1,3]],if(#Set(pr)<3,next);my(i=pr[1],j=pr[2]);if(vv[i]>vecmin(vv),next);
  my(r=v[j]/v[i],s=if(r==0,0,truncate(r+O(p^(valuation(r,p)+20)))));if(type(s)=="t_PADIC",s=lift(s));
  forstep(sg=1,-1,-2,if(dirchk(Cd,Hd,Dd,p,pr,s,sg),return([pr,s,sg]))));0};
dirwit(Cd,Hd,Dd,p)={my(w=dirpad(Cd,Hd,Dd,p));if(w,return(w));my(v=dirq(Cd,Hd,Dd,p));if(v,dirfix(Cd,Hd,Dd,p,v),0)};
\\ ---------- anchor witnesses without a coset condition
goodp(p,bc,hc)=p>3&&DEN%p&&valuation(E.disc,p)==0&&bc%p;
\\ modulo a good prime p with d a p-unit: a point of E(F_p) and a direction
freemod(p,bc,hc)={my(Ep=ellinit(E,p),Cp=Mod(1,p)*Cpol,Qp=Mod(1,p)*Qpol,gq=Mod(1,p)*g,D1p=Mod(1,p)*D1);
 for(i=0,p-1,foreach(ellordinate(Ep,i),u,my(P=[Mod(i,p),u]);if(P[1]==0,next);
   my(X=(P[2]-aa*P[1]-L)/(2*P[1]));if(X^2==1,next);
   my(XY=xy(P),Xv=XY[1],Yv=XY[2],dv=subst(D1p,x,Xv)*bc,gv=ev(gq,Xv,Yv)*hc);
   if(dv==0||gv==0||!issquare(dv)||!issquare(gv),next);
   my(Cd=ev(Cp,Xv,Yv),Hd=ev(gq,Xv,Yv)*ev(Qp,Xv,Yv)-Cd,w=dirmod(Cd,Hd,-Hd*matadjoint(Cd)*Hd));if(w,return([lift(P),w]))));0};
\\ over Q_p at a rational abscissa X
\\ acc, if given, is an extra condition on the anchor; lines=0 drops the direction
freepad(p,bc,hc,X,prec,acc=0,lines=1)={my(Ex=subst(F,x,X),a2=polcoef(Ex,2,y),dsc=poldisc(Ex,y)+O(p^prec));
 if(a2==0||sqclass(dsc,p)!=1||sqclass(subst(D1,x,X)*bc+O(p^prec),p)!=1,return(0));my(s=sqrt(dsc));
 forstep(sg=1,-1,-2,my(Y=(-polcoef(Ex,1,y)+sg*s)/(2*a2));if(sqclass(ev(g,X,Y)*hc,p)!=1,next);
  if(acc&&!acc(X+O(p^prec),Y),next);if(!lines,return([X,sg]));
  my(mt=mats(X+O(p^prec),Y),w=dirwit(mt[2],mt[3],mt[4],p));if(w,return([X,sg,w])));0};
probeset(p)={my(L=List());for(k=0,3,for(t=-30,30,if(k&&t%p==0,next);listput(L,t/p^k)));Vec(L)};
\\ residue anchors: common zeros of F and g modulo p with b D1 a nonzero square; c=1 if x is a local coordinate, c=2 if y is
reszeros(p,bc)={my(r=Mod(1,p)*polresultant(F,g,y),out=List());if(r==0,return([]));
 foreach(polrootsmod(r,p),X,foreach(polrootsmod(gcd(Mod(1,p)*subst(F,x,X),Mod(1,p)*subst(g,x,X)),p),Y,
  my(fx=ev(deriv(F,x),X,Y),fy=ev(deriv(F,y),X,Y),dv=subst(D1,x,X)*bc);
  if(dv!=0&&issquare(dv)&&(fx!=0||fy!=0),listput(out,[lift(X),lift(Y),if(fy!=0,1,2)]))));Vec(out)};
\\ the point of F=0 over Q_p whose coordinate z[c] is z[c]+ip exactly and whose other coordinate is congruent to the residue
rootnear(z,i,p,prec)={my(c=z[3],t=z[c]+i*p,Ex=if(c==1,subst(F,x,t),subst(F,y,t)),v=if(c==1,y,x),a2=polcoef(Ex,2,v),dsc=poldisc(Ex,v)+O(p^prec));
 if(sqclass(dsc,p)!=1,return([]));my(s=sqrt(dsc));
 forstep(sg=1,-1,-2,my(o=(-polcoef(Ex,1,v)+sg*s)/(2*a2));if(valuation(o-z[3-c],p)>=1,return(if(c==1,[t,o,sg],[o,t,sg]))));[]};
\\ at a good prime with v_p(d) odd: an anchor near a residue zero of g
freeodd(p,bc,hc,prec)={foreach(reszeros(p,bc),z,for(i=0,min(p-1,40),my(R=rootnear(z,i,p,prec));if(!#R,next);
  my(X=R[1],Y=R[2]);if(sqclass(subst(D1,x,X)*bc+O(p^prec),p)!=1||sqclass(ev(g,X,Y)*hc,p)!=1,next);
  my(mt=mats(X+O(p^prec),Y+O(p^prec)),w=dirwit(mt[2],mt[3],mt[4],p));if(w,return([z,i,R[3],w]))));0};
\\ residue balls in x (iv=0: x=t+O(p^n); iv=1: 1/x=t+O(p^n)); try the centre of every ball that is not discarded
bform(f,X,Z)=sum(i=0,2,polcoef(f,i,x)*X^i*Z^(2-i));
brow(f,X,Z,k)=bform(polcoef(f,k,y),X,Z);
ball(t,iv,n,p,bc,dc)={my(v=t+O(p^n),X=if(iv,1,v),Z=if(iv,v,1),s1=sqclass(bform(D1,X,Z)*bc,p),s2=sqclass(bform(D2,X,Z)*bc,p));
 if(s1<0||s2<0,return(-1));
 my(a=brow(F,X,Z,2),b=brow(F,X,Z,1),c=brow(F,X,Z,0),dsc=b^2-4*a*c,t0=sqclass(dsc,p));if(t0<0,return(-1));
 my(rt=if(t0,sqrt(dsc),O(p^ceil(valuation(dsc,p)/2))),alive=0);
 forstep(sg=1,-1,-2,my(cls=[]);
  foreach([[-b+sg*rt,2*a],[2*c,-b-sg*rt]],YU,if(YU[1]==0&&YU[2]==0,next);
   cls=concat(cls,sqclass((brow(g,X,Z,0)*YU[2]^2+brow(g,X,Z,1)*YU[1]*YU[2]+brow(g,X,Z,2)*YU[1]^2)*dc,p)));
  if(vecmin(concat(cls,[1]))<0,next);alive=1);
 if(alive,0,-1)};
level1(p)=concat(vector(p,t,[t-1,0]),[[0,1]]);
dirballs(p,bc,hc,cap,hmax,prec,acc=0,lines=1)={my(Lb=List(level1(p)));
 for(n=1,hmax,my(keep=List(),m=p^n);
  foreach(Lb,c,if(ball(c[1],c[2],n,p,bc,hc)<0,next);listput(keep,c);if(c[2]==1&&c[1]==0,next);
   my(r=freepad(p,bc,hc,if(c[2],1/c[1],c[1]),prec,acc,lines));if(r,return([n,r])));
  if(!#keep||#keep*p>cap,return(0));
  Lb=List();foreach(keep,c,for(k=0,p-1,listput(Lb,[c[1]+k*m,c[2]]))));0};
\\ all anchor witnesses for the classes bc,hc of b,d at p
freewit(p,bc,hc)={my(w=0,good=goodp(p,bc,hc));
 if(good&&hc%p,w=freemod(p,bc,hc);if(w,return([1,w])));
 if(good&&hc%p==0,w=freeodd(p,bc,hc,40);if(w,return([2,w])));
 foreach(probeset(p),X,w=freepad(p,bc,hc,X,if(p<50,60,30));if(w,return([3,w])));
 w=dirballs(p,bc,hc,20000,8,60);if(w,return([3,w]));0};
\\ ---------- anchor witnesses on a fixed rational coset P=Q+mR, m in {2,6}
red(Q,p)=if(#Q==1||denominator(Q[1])%p==0,[0],Mod(1,p)*Q);
\\ is Z in mE(F_p)?  halving by the quartic f'(u)^2-4f(u)(a2+2u+x(Z)), thirding by ellxn
divby(Ep,Z,m)={if(m==6,return(divby(Ep,Z,2)&&divby(Ep,Z,3)));if(#Z==1,return(1));
 my(pl=if(m==2,my(f=x^3+Ep.a2*x^2+Ep.a4*x+Ep.a6);deriv(f)^2-4*f*(Ep.a2+2*x+Z[1]),my(xn=ellxn(Ep,3));xn[1]-Z[1]*xn[2]));
 foreach(polrootsmod(pl,Ep.p),u,foreach(ellordinate(Ep,u),w,if(ellmul(Ep,[u,w],m)==Z,return(1))));0};
\\ modulo a good prime p with d a p-unit: R in E(F_p) with P=Q+mR an anchor; lines=1 also asks for a direction
cosetmod(p,Qd,m,bc,hc,lines)={my(Ep=ellinit(E,p),Qb=red(Qd,p),Cp=Mod(1,p)*Cpol,Qp=Mod(1,p)*Qpol,gq=Mod(1,p)*g,D1p=Mod(1,p)*D1);
 for(i=0,p-1,foreach(ellordinate(Ep,i),u,
   my(P=elladd(Ep,Qb,ellmul(Ep,[Mod(i,p),u],m)));if(#P==1||P[1]==0,next);
   my(X=(P[2]-aa*P[1]-L)/(2*P[1]));if(X^2==1,next);
   my(XY=xy(P),Xv=XY[1],Yv=XY[2],dv=subst(D1p,x,Xv)*bc,gv=ev(gq,Xv,Yv)*hc);
   if(gv==0||!issquare(gv)||dv==0,next);ok(issquare(dv),"Kummer class on the coset");
   if(!lines,return([i,lift(u)]));
   my(Cd=ev(Cp,Xv,Yv),Hd=ev(gq,Xv,Yv)*ev(Qp,Xv,Yv)-Cd,w=dirmod(Cd,Hd,-Hd*matadjoint(Cd)*Hd));if(w,return([i,lift(u),w]))));0};
\\ at a good prime with v_p(d) odd: a residue zero P0 of g with P0-Q in mE(F_p), then an anchor in the residue disc of P0
cosetodd(p,Qd,m,bc,hc,lines,prec)={my(Ep=ellinit(E,p),Qb=red(Qd,p));
 foreach(reszeros(p,bc),z,my(P0=Mod(1,p)*pt(z[1],z[2]));if(P0[1]==0,next);
  if(!divby(Ep,elladd(Ep,P0,ellneg(Ep,Qb)),m),next);
  for(i=0,min(p-1,40),my(R=rootnear(z,i,p,prec));if(!#R,next);my(X=R[1],Y=R[2]);
   if(sqclass(ev(g,X,Y)*hc,p)!=1,next);ok(sqclass(subst(D1,x,X)*bc+O(p^prec),p)==1,"Kummer class on the coset");
   my(Pp=pt(X+O(p^prec),Y));ok(valuation(Pp[1],p)==0&&Mod(1,p)*lift(Pp)==P0,"anchor in the residue disc of P0");
   if(!lines,return([z,i]));
   my(mt=mats(X+O(p^prec),Y+O(p^prec)),w=dirwit(mt[2],mt[3],mt[4],p));if(w,return([z,i,w]))));0};
\\ over Q_p: R with a rational abscissa on the minimal model, P=Q+mR computed p-adically
cosetpad(p,Qd,m,bc,hc,lines,prec,TT)={my(E0=ellminimalmodel(E,&cg),g0=4*(x^3+E0.a2*x^2+E0.a4*x+E0.a6)+(E0.a1*x+E0.a3)^2);
 for(k=0,2,for(t=-TT,TT,if(k&&t%p==0,next);my(tR=t/p^k,fv=subst(g0,x,tR)+O(p^prec));if(sqclass(fv,p)!=1,next);
  my(R=ellchangepointinv([tR+O(p^prec),(sqrt(fv)-E0.a1*tR-E0.a3)/2],cg),P=elladd(E,Qd,ellmul(E,R,m)));if(#P==1||!nz(P[1],p),next);
  my(XY=xy(P),X=XY[1],Y=XY[2]);if(!nz(1-X^2,p),next);
  if(sqclass(ev(g,X,Y)*hc,p)!=1||sqclass(subst(D1,x,X)*bc,p)!=1,next);
  if(!lines,return([tR]));
  my(mt=mats(X,Y),w=dirwit(mt[2],mt[3],mt[4],p));if(w,return([tR,w]))));0};
\\ reduction of a point of E(Q_p) known to absolute precision at least one; [] if undetermined
padred(P,p)={if(#P==1||valuation(P[1],p)<0,return([0]));if(padicprec(P[1],p)<1||padicprec(P[2],p)<1,return([]));Mod(lift(P),p)};
\\ at a good prime p prime to m: residue balls, accepting an anchor P with P-Q in mE(F_p)
cosetball(p,Qd,m,bc,hc,lines)={my(Ep=ellinit(E,p),Qb=red(Qd,p),acc=(X,Y)->my(Pb=padred(pt(X,Y),p));#Pb&&divby(Ep,elladd(Ep,Pb,ellneg(Ep,Qb)),m));
 dirballs(p,bc,hc,20000,8,60,acc,lines)};
cosetwit(p,Qd,m,bc,hc,lines)={my(w=0,good=goodp(p,bc,hc));
 if(good&&hc%p,w=cosetmod(p,Qd,m,bc,hc,lines);if(w,return([1,w])));
 if(good&&hc%p==0,w=cosetodd(p,Qd,m,bc,hc,lines,40);if(w,return([2,w])));
 foreach([40,300],TT,w=cosetpad(p,Qd,m,bc,hc,lines,if(p<50,80,40),TT);if(w,return([3,w])));
 if(good,w=cosetball(p,Qd,m,bc,hc,lines);if(w,return([3,w])));0};
\\ ---------- exhaustion over Q_p: no anchor with the classes bc,hc carries a first line v with D(v,v) a square
\\ direction balls in the charts (1,a,b), (a,1,b) with a in pZ_p, (a,b,1) with a,b in pZ_p
noline(Cd,Dd,p,maxd)={my(Lv=List());
 for(a=0,p-1,for(b=0,p-1,listput(Lv,[0,a,b])));for(b=0,p-1,listput(Lv,[1,0,b]));listput(Lv,[2,0,0]);
 for(n=1,maxd,my(keep=List(),m=p^n);
  foreach(Lv,c,my(A=c[2]+O(p^n),B=c[3]+O(p^n),v=if(c[1]==0,[1,A,B]~,if(c[1]==1,[A,1,B]~,[A,B,1]~)));
   if(nz(v~*Cd*v,p)||sqclass(v~*Dd*v,p)==-1,next);listput(keep,c));
  if(!#keep,return([1,n]));if(n==maxd,return([0,n]));
  Lv=List();foreach(keep,c,for(i=0,p-1,for(j=0,p-1,listput(Lv,[c[1],c[2]+i*m,c[3]+j*m])))));[0,maxd]};
\\ x-chart for anchors whose y has valuation > -K on the ball, y-chart s=1/y in p^K Z_p for the rest
obst(p,bc,hc,K,hmax,vmax)={my(st=[0,0,0,0,0],st2=[0,0,0,0],dx=0,Lb=List(level1(p)));
 my(Fs=simplify(subst(F*s^2,y,1/s)),gs=simplify(subst(g*s^2,y,1/s)),Cs=simplify(subst(Cpol*s^2,y,1/s)));
 ok(type(Fs)=="t_POL"&&type(gs)=="t_POL"&&vecmin(apply(e->type(e)!="t_RFRAC",ents(Cs))),"polynomial y-chart");
 for(n=1,hmax,my(keep=List(),m=p^n);
  foreach(Lb,c,my(v=c[1]+O(p^n),X=if(c[2],1,v),Z=if(c[2],v,1),s1=sqclass(bform(D1,X,Z)*bc,p),s2=sqclass(bform(D2,X,Z)*bc,p));
   if(s1<0||s2<0,st[1]++;next);
   my(a=brow(F,X,Z,2),b=brow(F,X,Z,1),cc=brow(F,X,Z,0),dsc=b^2-4*a*cc,t0=sqclass(dsc,p));
   if(t0<0,st[1]++;next);if(!t0||!s1||!nz(Z,p),listput(keep,c);next);
   my(rt=sqrt(dsc),undec=0);
   forstep(sg=1,-1,-2,my(R1=[-b+sg*rt,2*a],R2=[2*cc,-b-sg*rt],YU=if(nz(R1[2],p)&&(!nz(R2[2],p)||valuation(R1[2],p)<=valuation(R2[2],p)),R1,R2));
    if(nz(YU[1],p)&&valuation(YU[1],p)-valuation(YU[2],p)<=-K,st[5]++;next);
    if(!nz(YU[2],p),undec=1;break);
    my(Xa=X/Z,Ya=YU[1]/YU[2],gc=sqclass(ev(g,Xa,Ya)*hc,p));
    if(gc<0,st[2]++;next);if(gc==0,undec=1;break);
    my(mt=mats(Xa,Ya),r=noline(mt[2],mt[4],p,vmax));if(r[1],st[3]++;st[4]=max(st[4],r[2]),undec=1;break));
   if(undec,listput(keep,c)));
  if(!#keep,dx=n;break);if(n==hmax,return(0));
  Lb=List();foreach(keep,c,for(k=0,p-1,listput(Lb,[c[1]+k*m,c[2]]))));
 Lb=List([[0,K]]);
 for(n=K,hmax+K,my(keep=List(),m=p^n);
  foreach(Lb,c,my(S=c[1]+O(p^n),a=subst(polcoef(Fs,2,x),s,S),b=subst(polcoef(Fs,1,x),s,S),cc=subst(polcoef(Fs,0,x),s,S),dsc=b^2-4*a*cc,t0=sqclass(dsc,p));
   if(t0<0,st2[1]++;next);if(!t0||!nz(a,p),listput(keep,c);next);
   my(rt=sqrt(dsc),undec=0);
   forstep(sg=1,-1,-2,my(Xa=(-b+sg*rt)/(2*a),s1=sqclass(subst(D1,x,Xa)*bc,p),s2=sqclass(subst(D2,x,Xa)*bc,p));
    if(s1<0||s2<0,st2[1]++;next);if(!s1,undec=1;break);
    my(gv=subst(subst(gs,x,Xa),s,S),gc=sqclass(gv*hc,p));if(gc<0,st2[2]++;next);if(gc==0,undec=1;break);
    my(Cd=subst(subst(Cs,x,Xa),s,S),Hd=gv*subst(Qpol,x,Xa)-Cd,r=noline(Cd,-Hd*matadjoint(Cd)*Hd,p,vmax));
    if(r[1],st2[3]++;st2[4]=max(st2[4],r[2]),undec=1;break));
   if(undec,listput(keep,c)));
  if(!#keep,return([dx,n,st,st2]));if(n==hmax+K,return(0));
  Lb=List();foreach(keep,c,for(k=0,p-1,listput(Lb,[c[1]+k*m,c[2]]))));0};
\\ ---------- data
src=readstr("four-cycle-determinant-covers.gp");eval(select(s->#s>5&&Vec(s)[1..5]==Vec("rows="),src)[1]);
L1=select(d->d%73==0&&cl(d,17)!=cl(17,17),rows[1][3]);
ok(#L1==48,"the 48 everywhere locally soluble genus-nine covers on (2,1)");
COVERS=[[2,1,219,L1],[3,1,219,[219,38357054373219]],[4,1,219,[219,9079364266581311294697503085620688577430691617303763107243859]],[3,773/507,39,[2393202554205256225695283169644770068605324355155256997191639441837,151134229243258499965336863646111997175192111470165685307689047328652239917]]];
\\ generators T,P1,...,P4 of E(Q)/4E(Q) on the three original branches (T is the rational two-torsion point)
GENS=[[[-69454912849/331237083024, 0], [-209019987715/993711249072, 1984960189135/1101715240455513], [-68853290065/331237083024, 395677940/558962577603], [250153616405/110412361008, 26628070782775/5030663198427], [377287605695/331237083024, 1399221747385/558962577603]], [[-268075129/82809270756, 0], [-9518693107/20702317689, 2963309449793/4533807573891], [2689162630/6900772563, 2568369520255/3353775465618], [-37600459435/62106953067, 313095072514070/367238413485171], [-5253684205/62106953067, 21243633349015/367238413485171]], [[-422960356/20702317689, 0], [-144936256465/248427812268, 304502800126525/367238413485171], [59542273248115/208927790117388, 771227726578450105055/1307660339307515985774], [55278832859635/417607152422508, 1132668627190782618475/3695324049588474691686], [-6694164804957707/99653421711207204, 115008673925407867913/161601999697117478096361]]];
comb(j,k)={my(Q=[0]);for(i=1,5,Q=elladd(E,Q,ellmul(E,GENS[j-1][i],k[i])));Q};
pp=304672296151241;qq=67948812117168899730865225963;
\\ mod-six representatives [j,d,coefficients on T,P1..P4]; d=219 uses the original anchor
ROWS=[[2,949,[0,1,0,1,2]],[2,1241,[0,1,2,2,1]],[2,2263,[0,1,1,1,4]],[2,88257,[0,1,3,0,3]],[2,66723232857121779,[0,1,0,3,3]],[2,289134009047527709,[0,1,0,3,3]],[2,689473406190258383,[0,1,3,3,0]],[2,14745834461423913159,[0,5,4,4,1]],[2,26889462841420076937,[0,1,1,3,2]],[2,4960263284553329680353161495299,[0,3,1,3,4]],[2,193450268097579857533773298316661,[0,1,0,2,1]],[2,252973427512219813698011236260249,[0,1,0,2,1]],[2,461304485463459660272844019062807,[0,1,3,5,4]],[2,140546696811019030484686476217058379181949993487,[0,5,5,1,4]],[3,38357054373219,[0,0,0,1,0]],[4,9079364266581311294697503085620688577430691617303763107243859,[0,1,1,5,4]]];
\\ mod-two representatives [j,d,mask]: bit i selects the i-th generator
MASK2=[[2,58938937372362819235513683574895449334366126301,14],[2,333987311776722642334577540257740879561408049039,18],[2,609035686181082465433641396940586309788449971777,14],[2,1998986103674991861182324082605497,14],[2,1511254804419559467577273937817832034214516059,14]];
MASKB=[[2,115413,2],[2,152373622768047102643,2],[2,2614058750959604741546116108022573,2],[2,31060819995235205737115711243969901799210948560627,2]];
maskpt(j,mk)=comb(j,vector(5,i,bittest(mk,i-1)));
L24=select(d->d%990923,L1);L20=select(d->d%(17*31),L24);
L15=select(d->d%(13*pp*qq)&&d!=73*pp*qq&&d!=13*31*73*qq,L20);
ok(#L24==24&&#L20==20&&#L15==15,"class counts 24, 20, 15");
ok(Set(apply(r->r[2],select(r->r[1]==2,ROWS)))==setminus(Set(L15),[219]),"ROWS cover the fifteen classes");
ok(Set(apply(r->r[2],MASK2))==setminus(Set(L20),Set(L15)),"MASK2 covers the other five of the twenty");
ok(Set(apply(r->r[2],MASKB))==setminus(Set(L24),Set(L20)),"MASKB covers the four with 17*31 | d");
\\ ---------- runs
\\ (A) one anchor with three directions at every place, for the 54 covers other than (10049,78)
{my(tot=0);foreach(COVERS,br,setup(br[1],br[2]);my(S=sbase(1024),memo=Map(),cnt=[0,0,0],ncl=0);
  foreach(br[4],d,my(Sd=setunion(S,Set(factor(d*br[3])[,1]~)));
   foreach(Sd,p,my(key=[p,cl(br[3],p),cl(d,p)]);if(mapisdefined(memo,key),next);
    my(w=freewit(p,key[2],key[3]));ok(w,Str("no local anchor with three directions ",br[1..3]," ",key));
    cnt[w[1]]++;mapput(memo,key,w));ncl++);
  tot+=ncl;print("free anchors with three directions on (j,r,b)=",br[1..3],": ",ncl," covers, ",#S," exceptional primes, witnesses [mod p, odd valuation, p-adic]=",cnt));
 ok(tot==54,"54 covers");}
\\ the 2-adic obstruction for (b,d)=(10049,78) on (3,773/507)
{setup(3,773/507);ok(sqclass(poldisc(D1)+O(2^30),2)==-1&&sqclass(poldisc(D2)+O(2^30),2)==-1,"D1, D2 have no 2-adic root");
 my(r=obst(2,cl(10049,2),cl(78,2),6,24,8));ok(r,"2-adic exhaustion for (10049,78)");
 print("(b,d)=(10049,78): no 2-adic anchor with a first line; x-chart levels ",r[1],", y-chart from level 6 to ",r[2],", tallies ",r[3]," ",r[4]);}
\\ cosets: D for the 19 classes (m=6, lines), C for five more (m=2, lines), B for the last four (m=2, no lines)
cosetrun(name,list,m,lines,bnd)={my(cnt=[0,0,0],nk=0,cur=0,S=0);
 foreach(list,rp,my(j=rp[1],d=rp[2],Qd=rp[3]);if(cur!=j,setup(j,1);S=sbase(bnd);cur=j);
  ok(kum(Qd)==-219,"Kummer class of the representative");
  foreach(setunion(S,Set(factor(219*d)[,1]~)),p,my(w=cosetwit(p,Qd,m,cl(219,p),cl(d,p),lines));
   ok(w,Str(name," fails at ",[j,d,p]));cnt[w[1]]++;nk++));
 print(name,": ",#list," classes, ",nk," local tests, witnesses [mod p, odd valuation, p-adic]=",cnt)};
\\ the generators lie on E, and T is the two-torsion point (t0,0)
for(j=2,4,setup(j,1);ok(vecmin(apply(z->ellisoncurve(E,z),GENS[j-1]))&&GENS[j-1][1]==[t0,0],"generators"));
reps(list,f)={my(out=List());foreach(list,r,setup(r[1],1);listput(out,[r[1],r[2],f(r)]));Vec(out)};
orig(j)={setup(j,1);my(kl=setminus([1,2,3,4],[1,j]),x0=G[1,j],y0=G[kl[1],kl[2]]);ok(ev(F,x0,y0)==0,"original anchor");pt(x0,y0)};
REPD=vecsort(concat(vector(3,i,[i+1,219,orig(i+1)]),reps(ROWS,r->comb(r[1],r[3]))),1);
cosetrun("D (m=6, three lines)",REPD,6,1,100000);
cosetrun("C (m=2, three lines)",reps(MASK2,r->maskpt(r[1],r[3])),2,1,4096);
cosetrun("B (m=2, genus 17)",reps(MASKB,r->maskpt(r[1],r[3])),2,0,1600);
print("PASS ",checks," checks");
