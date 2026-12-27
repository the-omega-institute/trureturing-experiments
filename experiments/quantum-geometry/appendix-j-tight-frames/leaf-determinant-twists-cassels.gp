\\ Six determinant twists on the original leaf circle with leaf 3 and centre 4: the class of
\\ the twist lies outside the kernel of the Cassels-Tate pairing computed by PARI/GP 2.15.4.
\\ Needs cassker.so built by leaf-determinant-twists-cassels.sh.
default(recover,0);default(parisizemax,2000000000);
checks=0;ok(c,msg)=if(!c,print("FAIL ",msg);quit(1));checks++;
install("ellcassker","Gp",,"./cassker.so");
F=611229877633*x^4-3167197244*x^3+2550948590*x^2-14593900*x+10310521;
mm(d)=219*d/gcd(219,d)^2;
six=[5922522130534995,46418697034042517306715,46764363312813753979217424435,12536877187774609985058111521096547,366523039469217908571491301144948795,4187057287570048418060536504953758151699];
IJ(f)={my(a=polcoef(f,4),b=polcoef(f,3),c=polcoef(f,2),d=polcoef(f,1),e=polcoef(f,0));
  [12*a*e-3*b*d+c^2,72*a*c*e+9*b*c*d-27*a*d^2-27*b^2*e-2*c^3]};
g4(f)={my(a=polcoef(f,4),b=polcoef(f,3),c=polcoef(f,2),d=polcoef(f,1),e=polcoef(f,0));
  (3*b^2-8*a*c)*x^4+4*(b*c-6*a*d)*x^3+2*(2*c^2-24*a*e-3*b*d)*x^2+4*(c*d-6*b*e)*x+(3*d^2-8*c*e)};
\\ Legendre symbol of the residue at the degree-one prime (p, y - r) of an element of Q[y]/pol
res(z,p,r)={my(t=lift(z));if(denominator(content(t))%p==0,return(0));kronecker(lift(subst(t,variable(t),Mod(r,p))),p)};
\\ consistency: the vectors of characters at the first np degree-one primes above 10^6
chv(pol,els,np)={my(M=List(),p=10^6);
  while(#M<np,p=nextprime(p+1);if(poldisc(pol)%p==0,next);
    foreach(lift(polrootsmod(pol,p)),r,my(v=apply(z->res(z,p,r),els));
      if(vecmin(abs(v))==1,listput(M,apply(s->(1-s)/2,v)))));
  matconcat(Vec(M)~)};
inspan(M,cols,c)=matrank(Mod(matconcat([vecextract(M,cols),M[,c]]),2))==matrank(Mod(vecextract(M,cols),2));
{foreach(six,d,
  my(f=mm(d)*F,ij=IJ(f),a=polcoef(f,4),b=polcoef(f,3),c=polcoef(f,2),G4=g4(f),H,s6,E,Em,ch,K,ph,P,xi,m,q1,q0,pol,xip,o,R,ker,sel,nk,ns,cert,p);
  \\ the map x -> X = 3 g4/(4 f) sends a point (x,y) of y^2 = f(x) to a point of E: Y^2 = X^3-27IX-27J
  H=G4^3-48*ij[1]*f^2*G4-64*ij[2]*f^3;
  ok(H%27==0&&issquare(H/27,&s6),"X^3-27IX-27J = (27 g6/(8 y^3))^2 with g6 a polynomial");
  E=ellinit([0,0,0,-27*ij[1],-27*ij[2]]);Em=ellminimalmodel(E,&ch);
  ok(Em[1..5]==ellminimalmodel(ellinit(ellfromeqn(y^2-f)))[1..5],"E is the Jacobian of C_d");
  \\ X - phi = xi (q/(2y))^2 over Q(phi), phi a root of X^3-27IX-27J
  K=w^3-27*ij[1]*w-27*ij[2];ok(polisirreducible(K),"trivial rational 2-torsion");
  ph=Mod(w,K);P=3*G4-4*ph*f;xi=pollead(P);m=P/xi;q1=polcoef(m,3)/2;q0=(polcoef(m,2)-q1^2)/2;
  ok(m==(x^2+q1*x+q0)^2&&xi==3*(3*b^2-8*a*c)-4*a*ph,"3 g4 - 4 phi f = xi q^2");
  \\ the same root on the minimal model: phi = u^2 theta + r
  o=ellcassker(Em);R=o[1];ok(type(o[2])=="t_VEC","kernel computed");
  pol=o[2][1];ker=o[2][2];sel=o[2][3];nk=#ker;ns=#sel;
  ok(Em[1]==0&&Em[3]==0&&pol==subst(x^3+Em[2]*x^2+Em[4]*x+Em[5],x,variable(pol)),"descent on the cubic of the minimal model");
  ok(subst(pol,variable(pol),(ph-ch[2])/ch[1]^2)==0,"theta = (phi-r)/u^2 is a root of pol");
  xip=Mod(subst(3*(3*b^2-8*a*c)-4*a*(ch[1]^2*x+ch[2]),x,variable(pol)),pol);
  ok(R[2]==1&&ns==1+R[3]&&nk==1&&R[3]>=2,"rank at most one, Sel_2 of dimension 1+s, kernel of dimension one");
  \\ consistency of conventions: xi lies in the Selmer group returned by ellrank
  my(M=chv(pol,concat([xip],concat(ker,sel)),60));
  ok(inspan(M,[2+nk..1+nk+ns],1),"xi is in Sel_2 at sixty characters");
  \\ certificate: a character trivial on the kernel and nontrivial on xi
  cert=0;p=10^6;
  while(!cert,p=nextprime(p+1);if(poldisc(pol)%p==0,next);
    foreach(lift(polrootsmod(pol,p)),r,if(!cert&&res(ker[1],p,r)==1&&res(xip,p,r)==-1,cert=[p,r])));
  ok(res(ker[1],cert[1],cert[2])==1&&res(xip,cert[1],cert[2])==-1&&poldisc(pol)%cert[1]!=0,"separating character");
  print("  d = ",d,": rank at most 1, s = ",R[3],", class of C_d outside the kernel, character at (p, y - r) = ",cert));}
print("PASS ",checks," checks");
quit
