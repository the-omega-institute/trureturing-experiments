\\ Galois group of the sixteen branch points and a rational function of degree nine
\\ on the genus-nine anchor covers of the three original four-cycles (PARI/GP).
\\ See genus-nine-anchor-covers.md, Sections 10 and 11.
default(parisizemax,1000000000);
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];M=V~*matdiagonal([1,7,7])*V/7884;
checks=0;
ok(c,msg)=if(!c,error(msg));checks++;
setup(j)={my(s=setminus([1,2,3,4],[1,j]));a=M[1,s[1]];b=M[1,s[2]];c=M[j,s[1]];d=M[j,s[2]];
  A=a*c+b*d;B=a*b+c*d;N=a^2+b^2+c^2+d^2;C=a*d+b*c;
  F=(1-x^2)*(1-y^2)-N+2*(A*x+B*y-C*x*y)+(a*d-b*c)^2;
  g=25/27-(x^2+y^2+N)/3-2*(A*x+B*y);
  D1=1-x^2-a^2-c^2+2*a*c*x;D2=1-x^2-b^2-d^2+2*b*d*x;
  el=polresultant(F,g,y);f8=el/pollead(el);};
types(f,p)=vecsort(apply(poldegree,Vec(factormod(f,p)[,1])));
\\ Section 10: the eight branch points on E have group S_8; the sixteen on E' have group W(D_8).
branch(j)={setup(j);my(i7=0,i8=0,hb=D1/219,s=polresultant(f8,hb,x),w=0);
  ok(poldegree(el)==8&&polisirreducible(f8),"irreducible of degree eight");
  forprime(p=5,2000,if(valuation(content(f8),p)<0||valuation(poldisc(f8),p),next);
    my(t=types(f8,p));if(t==[1,7]&&!i7,i7=p);if(i7,break));
  ok(i7,"a 7-cycle fixing a point");
  \\ the product of the eight values of D1/219 is a nonzero rational square
  ok(s!=0&&issquare(s),"square product");
  \\ a Frobenius of type [1,2,5]: its 5th power is a transposition of the eight points,
  \\ its 10th power swaps the two lifts over each point of the 2-cycle and nothing else
  forprime(p=5,2000,if(valuation(content(f8),p)<0||valuation(poldisc(f8),p)||valuation(s,p)||valuation(content(hb),p)<0,next);
    if(types(f8,p)!=[1,2,5],next);
    my(z=select(r->poldegree(r)==2,Vec(factormod(f8,p)[,1]))[1],nm=lift(polresultant(z,Mod(1,p)*hb,x)));
    if(kronecker(nm,p)==-1,w=[p,lift(z),nm];break));
  ok(w&&w[1]==[103,59,41][j-1],"double swap");
  print([j,"7-cycle prime",i7,"[1,2,5] prime, quadratic factor, norm of D1/219",w]);};
\\ Section 11: the function (z-s)/h of degree nine, for b=d=219.
make(j)={setup(j);my(bx=219,s0=setminus([1,2,3,4],[1,j]),x0=M[1,j],y0=M[s0[1],s0[2]],xx=x0+t+O(t^12),
  uu=sqrt(subst(D1,x,xx)/bx),vv=sqrt(subst(D2,x,xx)/bx));
  if(polcoef(uu*vv*bx,0,t)!=(1-x0^2)*y0-B+C*x0,vv=-vv);
  ok(polcoef(uu*vv*bx,0,t)==(1-x0^2)*y0-B+C*x0,"branch through the anchor");
  my(yy=(B-C*xx+bx*uu*vv)/(1-xx^2),zz=sqrt(subst(subst(g,x,xx),y,yy)/bx),S=[1,xx,yy,xx*yy,uu,vv,uu*yy,vv*yy],
    jet=matrix(7,8,i,k,polcoef(S[k],i-1,t)),hk=matker(jet),co=matinverseimage(jet,vector(7,i,polcoef(zz,i-1,t))~));
  ok(polcoef(yy,0,t)==y0&&polcoef(zz,0,t)==22477/431649,"rational lift of the anchor");
  ok(matrank(jet)==7&&matsize(hk)[2]==1&&#co==8,"jets");
  [co,hk[,1],x0]};
prod4(U0,V0,du,dv)={my(z=vector(4));for(i=0,3,for(k=0,3,my(m=bitand(i,k));
  z[1+bitxor(i,k)]+=U0[i+1]*V0[k+1]*if(bitand(m,1),du,1)*if(bitand(m,2),dv,1)));z};
norm4(v,du,dv)={my(l=prod4(v,[v[1],-v[2],v[3],-v[4]],du,dv));ok(!l[2]&&!l[4],"norm");l[1]^2-dv*l[3]^2};
\\ the norm to F_p[x] of S^2(g-219(s+kh)^2), S=1-x^2, written in the basis 1,u,v,uv
fibre(coeff,p)={my(one=Mod(1,p),du=one*D1/219,dv=one*D2/219,S=one*(1-x^2),Y=[B-C*x,0,0,219]*one,v=one*coeff,
  base=S*[v[1]+v[2]*x,v[5],v[6],0]+prod4([v[3]+v[4]*x,v[7],v[8],0],Y,du,dv),
  eq=[S^2*(25/27-(x^2+N)/3-2*A*x),0,0,0]-prod4(Y,Y,du,dv)/3-2*B*Y*S-219*prod4(base,base,du,dv));norm4(eq,du,dv)};
clean(f,loc)={my(r=f);while(poldegree(gcd(r,loc),x)>0,r=r/gcd(r,loc));r/pollead(r)};
integral(v,p)=valuation(content(v[1]),p)>=0&&valuation(content(v[2]),p)>=0&&valuation(content([a,b,c,d,A,B,C,N]),p)>=0;
nine(j)={my(v=make(j),loc,k0=[0,2,2][j-1],y1,y2,e8=0,e2=0,signs=[-1,-1]);
  loc=(x^2-1)*(x-v[3])*D1*D2*x;
  \\ nine distinct roots modulo 101, none shared with the fibre over k0+1
  ok(integral(v,101),"integral at 101");
  y1=clean(fibre(v[1]+k0*v[2],101),loc);y2=fibre(v[1]+(k0+1)*v[2],101);
  ok(poldegree(y1)==9&&!poldegree(gcd(deriv(y1),y1))&&!poldegree(gcd(y2,y1)),"nine distinct points");
  \\ residual fibres of types [1,8] and [2,7]
  forprime(p=11,199,if(p==73||!integral(v,p),next);
    for(k=0,min(40,p-1),my(f=clean(fibre(v[1]+k*v[2],p),loc));
      if(poldegree(f)!=9||poldegree(gcd(f,deriv(f))),next);
      my(t=types(f,p));if(t==[1,8]&&!e8,e8=[p,k]);if(t==[2,7]&&!e2,e2=[p,k]));
    if(e2&&e8,break));
  ok(e2&&e8,"monodromy elements");
  \\ the discriminant takes both quadratic characters modulo 101
  for(k=0,100,my(f=clean(fibre(v[1]+k*v[2],101),loc));
    if(poldegree(f)!=9||poldegree(gcd(f,deriv(f))),next);
    signs[(3+kronecker(lift(poldisc(f)),101))/2]=k;if(vecmin(signs)>=0,break));
  ok(vecmin(signs)>=0,"both discriminant classes");
  print([j,"fibre mod 101 over",k0,lift(y1),"[1,8] at (p,k)",e8,"[2,7] at (p,k)",e2,"nonsquare, square disc at k",signs]);};
for(j=2,4,branch(j));
for(j=2,4,nine(j));
print("PASS ",checks," checks");
