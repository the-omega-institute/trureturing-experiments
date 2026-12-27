\\ Frobenius polynomials of the two fourfolds in the Jacobian of the genus-nine
\\ anchor cover, geometric endomorphisms and torsion bounds (PARI/GP).
\\ See genus-nine-anchor-covers.md, Sections 2 and 3.
\\ Usage: gp -q genus-nine-frobenius.gp              (Section 2 and the case j=4 of Section 3)
\\        GENUS_NINE_FULL=1 gp -q genus-nine-frobenius.gp  (also j=2,3 of Section 3, prime 59)
default(parisizemax,1000000000);
FULL=(getenv("GENUS_NINE_FULL")=="1");
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];M=V~*matdiagonal([1,7,7])*V/7884;
checks=0;
ok(c,msg)=if(!c,error(msg));checks++;
setup(j)={my(s=setminus([1,2,3,4],[1,j]));a=M[1,s[1]];b=M[1,s[2]];c=M[j,s[1]];d=M[j,s[2]];
  A=a*c+b*d;B=a*b+c*d;N=a^2+b^2+c^2+d^2;C=a*d+b*c;
  F=(1-x^2)*(1-y^2)-N+2*(A*x+B*y-C*x*y)+(a*d-b*c)^2;
  g=25/27-(x^2+y^2+N)/3-2*(A*x+B*y);
  D1=1-x^2-a^2-c^2+2*a*c*x;D2=1-x^2-b^2-d^2+2*b*d*x;
  HH=poldisc(F,y)/4;el=polresultant(F,g,y);
  my(h=D1*D2,aa=polcoef(h,3)/2,bb=(polcoef(h,2)-aa^2)/2,q=x^2+aa*x+bb,ll=polcoef(h-q^2,1),mm=polcoef(h-q^2,0));
  ee=ellinit([0,aa^2-4*bb,0,2*aa*ll-4*mm,ll^2]);};
\\ good reduction of the anchor curve, of its eight branch points and of both covers
good(p)=p>=5&&7884%p&&HH==D1*D2&&poldegree(el)==8&&!valuation(poldisc(HH)*pollead(HH),p)&&!valuation(poldisc(el)*pollead(el),p)&&vecmin(apply(t->valuation(t,p),[a,b,c,d]))>=0;
\\ traces over F_q, q=p^k: [a_E, a_P1, a_P2] with P1 from z^2=g and P2 from z^2=g*D1
counts(p,k)={my(t=ffgen(ffinit(p,k),'t),un=t^0,gen=ffprimroot(t),chi=H->if(!H,0,if(issquare(H),1,-1)),
  NA=N*un,AX=A*un,BY=B*un,CC=C*un,d0=(a*d-b*c)^2*un,h1=(a^2+c^2)*un,h2=(b^2+d^2)*un,ac2=2*a*c*un,bd2=2*b*d*un,
  m3=chi(-un/3),p3=chi(un/3),k0=25/27*un,nE=2,t1=2*m3,t2=2*p3,X=0*un,q=p^k);
  \\ the two points x=oo, y=+-1: g ~ -x^2/3 and g*D1 ~ x^4/3
  for(i=0,q-1,
    my(u=1-X^2,yb=2*(BY-CC*X),yc=u-NA+2*AX*X+d0,us=u-h1+ac2*X,as=chi(if(us,us,u-h2+bd2*X)));
    if(!as,error("principal minors"));
    if(!u,
      \\ x=+-1: one point at y=oo, where g ~ -y^2/3, and the root of the linear equation
      nE++;t1+=m3;t2+=as*m3;
      if(yb,my(Y=-yc/yb,hv=chi(k0-(X^2+Y^2+NA)/3-2*(AX*X+BY*Y)));nE++;t1+=hv;t2+=as*hv,if(!yc,error("vertical component"))),
      my(ya=-u,di=yb^2-4*ya*yc);
      if(!di,my(Y=-yb/(2*ya),hv=chi(k0-(X^2+Y^2+NA)/3-2*(AX*X+BY*Y)));nE++;t1+=hv;t2+=as*hv,
        if(issquare(di),my(rt=sqrt(di));
          foreach([(-yb+rt)/(2*ya),(-yb-rt)/(2*ya)],Y,my(hv=chi(k0-(X^2+Y^2+NA)/3-2*(AX*X+BY*Y)));nE++;t1+=hv;t2+=as*hv))));
    X=if(i,X*gen,un));
  [q+1-nE,-t1,-t2]};
\\ Weil polynomial of degree 8 from the traces over F_p,...,F_{p^4}
weil(p,u)={my(c=[1,0,0,0,0]);for(i=1,4,c[i+1]=-sum(k=1,i,c[i-k+1]*u[k])/i);
  sum(i=0,4,c[i+1]*x^(8-i))+sum(i=0,3,p^(4-i)*c[i+1]*x^i)};
\\ factors of Res_x(f(x),h(xy)): roots are the ratios beta/alpha
cycs(f,h)={my(r=polresultant(f,subst(h,x,x*y),x));Set(apply(q->poliscyclo(q),Vec(factor(r)[,1])))};
cache=Map();
frob(j,p)={my(key=[j,p],v);if(mapisdefined(cache,key,&v),return(v));setup(j);ok(good(p),"bad reduction");
  my(D=vector(4,k,counts(p,k)),f1=weil(p,apply(r->r[2],D)),f2=weil(p,apply(r->r[3],D)));
  \\ Weil polynomials: integer coefficients, roots of absolute value sqrt(p)
  ok(denominator(content(f1))==1&&denominator(content(f2))==1,"integral coefficients");
  ok(vecmax(apply(z->abs(abs(z)^2-p),polroots(f1*f2)))<1e-20,"Weil numbers");
  \\ the count on the plane model agrees with the Weierstrass model of Section 1
  ok(D[1][1]==ellap(ee,p),"elliptic trace");
  v=[D[1][1],f1,f2];mapput(cache,key,v);print([j,p,"traces",D]);v};
\\ Section 2
fieldinfo(f)={Set(apply(v->[poldegree(v[1]),nfdisc(v[1])],nfsubfields(f)))};
endo(j,ps)={my(fl=vector(2),cm=vector(2));
  for(i=1,2,my(p=ps[i],v=frob(j,p),aE=v[1],f1=v[2],f2=v[3]);
    ok(polisirreducible(f1)&&polisirreducible(f2),"irreducible");
    ok(cycs(f1,f1)==[0,1]&&cycs(f2,f2)==[0,1],"no root ratio is a root of unity");
    ok(cycs(f1,f2)==[0],"no cross ratio is a root of unity");
    ok(aE%p!=0,"ordinary elliptic reduction");
    cm[i]=core(aE^2-4*p);fl[i]=[fieldinfo(f1),fieldinfo(f2)];
    print([j,p,"a_E",aE,"P1",f1,"P2",f2,"subfields",fl[i]]));
  for(k=1,2,ok(Set(apply(z->z[1],fl[1][k]))==[1,4,8]&&Set(apply(z->z[1],fl[2][k]))==[1,4,8],"subfield degrees");
    ok(setintersect(fl[1][k],fl[2][k])==[[1,1]],"common subfields"));
  ok(cm[1]!=cm[2],"distinct CM fields of the elliptic reductions");};
\\ Section 3: |P(Q)_tors| divides lcm(f(1),f(-1)) at each good prime p>=5
torsion(j,ps)={my(gg=[0,0]);
  foreach(ps,p,my(v=frob(j,p));
    for(i=1,2,my(f=v[i+1]);gg[i]=gcd(gg[i],lcm(subst(f,x,1),subst(f,x,-1))));
    print([j,p,"(f(1),f(-1)) for P1, P2",[subst(v[2],x,1),subst(v[2],x,-1)],[subst(v[3],x,1),subst(v[3],x,-1)]]));
  ok(gg==[2,2],"torsion bound");print([j,"gcd",gg]);};
endo(2,[23,31]);endo(3,[17,23]);endo(4,[19,29]);
torsion(4,[19,29,41]);
if(FULL,torsion(2,[23,59]);torsion(3,[31,59]));
print("PASS ",checks," checks");
