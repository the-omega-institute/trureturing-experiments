\\ One fixed reading 1/8 between anchor one and column five: the eight real tables,
\\ the degree of every reading and fixed-state coefficient, and the degree-32 field
\\ with its subfields (PARI/GP). See fixed-reading-degree-32-field.md.
default(parisizemax,1500000000);
checks=0;
ok(c,msg)=if(!c,error(msg));checks++;
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];
M=V~*matdiagonal([1,7,7])*V/7884;
\\ coordinates in the basis of the first three anchors: metric Q, fourth anchor v
Q=M[1..3,1..3];v=Q^-1*M[1..3,4];
D=7/3*Q^-1-matid(3)-v*v~;H=D^-1;U=Q-H;
ok(vecmin(vector(4,i,M[i,i]==1)),"unit anchors");
ok(trace(D*U)==0,"traceless conic relative to H");
ok(matdet(D)==(169/11)^2&&qfsign(D)==[3,0],"positive definite completion block");
\\ Section 1: the conic of first directions and its parametrization
l0=[-91313,-109047,131877]~/131877;s=[1,x,0]~;
ok(l0~*U*l0==0,"rational point of the conic");
l=(s~*U*s)*l0-2*(l0~*U*s)*s;
ok(l~*U*l==0,"parametrization");
f=(l~*Q[,1])^2-(l~*Q*l)/8;f=f/content(f);
ok(poldegree(f)==4&&polisirreducible(f)&&polsturm(f)==4,"four simple real first directions");
\\ the other two lines: U-isotropic in the H-orthogonal plane of l
hh=H*l;av=[hh[3],0,-hh[1]]~;bv=[0,hh[3],-hh[2]]~;
ok(hh~*av==0&&hh~*bv==0,"basis of the plane");
ab=av~*U*bv;bb=bv~*U*bv;Delta=ab^2-bb*(av~*U*av);
{foreach([-2534,-276,-170,-135],n,my(I=[n/100,(n+1)/100]);
  ok(polsturm(f,I)==1&&polsturm(Delta,I)==0&&subst(Delta,x,I[1])>0&&polsturm(bb,I)==0,"two real orderings"));}
\\ Section 2: Galois group of the ordered directions
spl(p)=vecsort(apply(poldegree,Vec(factormod(f,p)[,1])));
ok(spl(7)==[1,3]&&spl(11)==[4],"S4 on the first directions");
bits(p)=apply(t->kronecker(lift(subst(Delta,x,t)),p),Vec(polrootsmod(f,p)));
ok(poldisc(f)%397&&vecsort(bits(397))==[-1,1,1,1],"one swap of orderings");
\\ the field L=K(sqrt(Delta)) as an absolute octic
zz=varhigher("zz");a=varlower("a");
R8=rnfequation(subst(f,x,a),y^2-subst(Delta,x,a),1);P8=R8[1];
ok(poldegree(P8)==8&&polisirreducible(P8),"eight conjugate ordered completions");
X=R8[2];SD=Mod(y,P8)-R8[3]*X;
ok(SD^2==subst(lift(Delta),x,X),"square root of Delta");
ev(r)=subst(r,x,X);
ell=apply(ev,l);mv=apply(ev,av-bv*ab/bb);nv=apply(ev,bv/bb);
C6=mv+nv*SD;C7=mv-nv*SD;
ok(C6~*U*C6==0&&C7~*U*C7==0&&C6~*H*C7==0&&C6~*H*ell==0&&C7~*H*ell==0&&ell~*U*ell==0,"H-orthogonal isotropic triple");
anch=[matid(3)[,1],matid(3)[,2],matid(3)[,3],v];
C=concat(anch,[ell,C6,C7]);
nn=vector(7,i,C[i]~*Q*C[i]);
\\ on the conic Q-norms equal H-norms, so the normalized columns are H-orthonormal
ok(nn[5]!=0&&nn[6]!=0&&nn[7]!=0&&ell~*H*ell==nn[5]&&C6~*H*C6==nn[6]&&C7~*H*C7==nn[7],"Q-unit equals H-unit");
\\ Section 3: square classes of the three squared norms
ok(nn[5]==8*(Q[1,]*ell)^2,"first norm has class 2");
\\ the product of the other two norms lies in K=Q[x]/f; it is 2*Delta times a square of K
{my(mk=apply(r->Mod(r,f),av-bv*ab/bb),nk=apply(r->Mod(r,f),bv/bb),Dk=Mod(Delta,f),
   P=mk~*Q*mk,Rn=nk~*Q*nk,T=mk~*Q*nk,prodn=(P+Dk*Rn)^2-Dk*(2*T)^2,
   c=subst(lift(prodn/(2*Dk)),x,a),fa=factor(zz^2-Mod(c,subst(f,x,a))));
  ok(ev(lift(prodn))==nn[6]*nn[7],"norm product");
  ok(#fa[,1]==2,"product of the other two norms has class 2*Delta");}
\\ Section 4: degrees of the squared readings and of the signed unit entries
sq(i,k)=(C[i]~*Q*C[k])^2/(nn[i]*nn[k]);
degsq=matrix(7,7,i,k,if(i==k,0,poldegree(minpoly(sq(i,k),'z))));
degG=matrix(7,7,i,k,if(i==k,0,my(mp=minpoly(sq(i,k),'z));poldegree(factor(subst(mp,'z,'z^2))[1,1])));
print(["squared readings",degsq]);print(["signed unit entries",degG]);
ok(degsq==[0,1,1,1,1,8,8;1,0,1,1,4,8,8;1,1,0,1,4,8,8;1,1,1,0,4,8,8;1,4,4,4,0,8,8;8,8,8,8,8,0,4;8,8,8,8,8,4,0],"reading degrees");
ok(degG==[0,1,1,1,2,16,16;1,0,1,1,8,16,16;1,1,0,1,8,16,16;1,1,1,0,8,16,16;2,8,8,8,0,16,16;16,16,16,16,16,0,8;16,16,16,16,16,8,0],"entry degrees");
ok(sq(1,5)==1/8,"the prescribed reading");
\\ the 8x8 tables: diagonal and eighth slot rational
count(m,full)={my(c=Map());for(i=1,8,for(k=1,8,my(e=if(i==8||k==8||i==k,1,m[i,k]));
  mapput(c,e,if(mapisdefined(c,e),mapget(c,e),0)+1)));Mat(c)};
cr=count(degsq);cg=count(degG);print(["readings by degree",cr]);print(["fixed-state coefficients by degree",cg]);
ok(cr==[1,36;4,8;8,20],"36, 8, 20 readings");
ok(cg==[1,34;2,2;8,8;16,20],"34, 2, 8, 20 coefficients");
\\ Section 5: the field of the fixed-state coefficients
m16=minpoly(sq(1,6),'z);g16=subst(m16,'z,x^2);
ok(poldegree(g16)==16&&polisirreducible(g16),"entry of degree sixteen");
pc=polcompositum(g16,x^2-2);
ok(#pc==1&&poldegree(pc[1])==32,"sqrt(2) is not in its field");
P32=polredbest(pc[1]);
ok(polsturm(P32)==32,"totally real");
SF=nfsubfields(P32,0,1);
print(["subfield degrees",vecsort(apply(poldegree,SF))]);
ok(#SF==12&&vecsort(apply(poldegree,SF))==[1,2,4,8,8,8,16,16,16,16,16,32],"twelve subfields");
ok(apply(polredabs,select(t->poldegree(t)==2,SF))==[x^2-2],"unique quadratic subfield Q(sqrt 2)");
print("PASS ",checks," checks");
