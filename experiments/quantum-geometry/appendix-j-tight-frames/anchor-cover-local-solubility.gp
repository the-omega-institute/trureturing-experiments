\\ Local solubility of the genus-nine anchor covers u^2=D1/b, z^2=g/d over F=0 (PARI/GP 2.15.4).
\\ Run from this directory: gp -q anchor-cover-local-solubility.gp
default(parisizemax,2000000000);
default(recover,0);
checks=0;ok(c,msg)=if(!c,error(msg));checks++;
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];G=V~*matdiagonal([1,7,7])*V/7884;
setup(j,r)={my(s=setminus([1,2,3,4],[1,j]));ca=G[1,s[1]];cb=G[1,s[2]];cc=G[j,s[1]];cd=G[j,s[2]];rr=r;
 A=r*(ca*cc+cb*cd);B=r*(ca*cb+cc*cd);N=r*(ca^2+cb^2+cc^2+cd^2);C=r*(ca*cd+cb*cc);
 F=(1-x^2)*(1-y^2)-N+2*(A*x+B*y-C*x*y)+(r*(ca*cd-cb*cc))^2;g=25/27-(x^2+y^2+N)/3-2*(A*x+B*y);
 D1=1-x^2-r*(ca^2+cc^2)+2*r*ca*cc*x;D2=1-x^2-r*(cb^2+cd^2)+2*r*cb*cd*x;
 ok(poldisc(F,y)==4*D1*D2 && poldegree(D1*D2)==4 && poldisc(D1*D2)!=0,"smooth (2,2) curve");
 DEN=lcm(apply(denominator,concat(apply(f->concat(vector(3,i,vector(3,k,polcoef(polcoef(f,i-1,x),k-1,y)))),[F,g,D1,D2]))));res=polresultant(F,g,y);ok(poldegree(res)==8 && poldisc(res)!=0,"eight simple zeros of g");
 ok(polcoef(F,2,x)==y^2-1 && polcoef(F,2,y)==x^2-1 && polcoef(g,2,x)==-1/3 && polcoef(g,2,y)==-1/3 && polcoef(polcoef(g,1,x),1,y)==0,"double poles of g at the four points at infinity");
 my(f=res/pollead(res),Q=x^4);forstep(k=3,0,-1,Q+=polcoef(f-Q^2,4+k)*x^k/2);
 my(rem=content(f-Q^2));ok(rem!=0,"norm of g is not a square");
 my(raw=[rem,poldisc(D1*D2),pollead(res),r,ca,cb,cc,cd,A,B,C,N,(r*(ca*cd-cb*cc))^2]);
 my(S=Set(Vec(primes([2,457]))));foreach(raw,t,S=setunion(S,Set(Vec(factor(abs(numerator(t)*denominator(t)))[,1]))));
 S=setunion(S,[2,3,7,73]);S};
cl(t,p)={my(v=valuation(t,p),u=t/p^v);if(p==2,return(2^(v%2)*lift(Mod(numerator(u)*denominator(u),8))));my(n=2);while(kronecker(n,p)!=-1,n++);p^(v%2)*if(kronecker(numerator(u)*denominator(u),p)==1,1,n)};
\\ square class of a p-adic number known to its precision: 1 square, -1 nonsquare, 0 undetermined (or zero)
sqclass(v,p)={if(v==0,return(0));my(e=valuation(v,p),k=padicprec(v,p)-e);if(k<1,return(0));if(e%2,return(-1));if(k<if(p==2,3,1),return(0));if(issquare(v),1,-1)};
bform(f,X,Z)=sum(i=0,2,polcoef(f,i,x)*X^i*Z^(2-i));
brow(f,X,Z,k)=bform(polcoef(f,k,y),X,Z);
\\ one x-ball: x=t+O(p^n) (iv=0) or 1/x=t+O(p^n) (iv=1). Returns 1 if every x in the ball gives a point,
\\ -1 if no x in the ball gives a point, 0 if undetermined.
ball(t,iv,n,p,bc,dc)={my(v=t+O(p^n),X=if(iv,1,v),Z=if(iv,v,1),s1=sqclass(bform(D1,X,Z)*bc,p),s2=sqclass(bform(D2,X,Z)*bc,p));
 if(s1<0||s2<0,return(-1));
 my(a=brow(F,X,Z,2),b=brow(F,X,Z,1),c=brow(F,X,Z,0),dsc=b^2-4*a*c,t0=sqclass(dsc,p));
 if(t0<0,return(-1));
 my(rt=if(t0,sqrt(dsc),O(p^ceil(valuation(dsc,p)/2))),alive=0);
 forstep(sg=1,-1,-2,my(cls=[]);
  foreach([[-b+sg*rt,2*a],[2*c,-b-sg*rt]],YU,if(YU[1]==0&&YU[2]==0,next);
   cls=concat(cls,sqclass((brow(g,X,Z,0)*YU[2]^2+brow(g,X,Z,1)*YU[1]*YU[2]+brow(g,X,Z,2)*YU[1]^2)*dc,p)));
  if(vecmin(concat(cls,[1]))<0,next);
  if(vecmax(concat(cls,[0]))>0&&s1>0&&t0>0,return(1));alive=1);
 if(alive,0,-1)};
\\ subdivide x-balls until every ball is decided; returns [1,level] (a point), [-1,level] (no point) or [0,level]
ballsearch(p,bc,dc,cap,hmax)={my(L=List());for(t=0,p-1,listput(L,[t,0]));listput(L,[0,1]);
 for(n=1,hmax,my(keep=List(),m=p^n);foreach(L,c,my(w=ball(c[1],c[2],n,p,bc,dc));if(w>0,return([1,n]));if(!w,listput(keep,c)));
  if(!#keep,return([-1,n]));if(#keep*p>cap,return([0,n]));
  L=List();foreach(keep,c,for(k=0,p-1,listput(L,[c[1]+k*m,c[2]]))));[0,hmax]};
\\ a simple common zero of F and g modulo p with b D1 a nonzero square (p divides d to an odd power)
smoothzero(p,bc)={my(E0=Mod(1,p)*res);if(!E0,return(0));foreach(polrootsmod(E0,p),X,
  my(v=Mod(1,p)*subst(D1,x,X)*bc);if(v==0||!issquare(v),next);
  foreach(polrootsmod(gcd(Mod(1,p)*subst(F,x,X),Mod(1,p)*subst(g,x,X)),p),Y,
   my(jac=subst(subst(deriv(F,x)*deriv(g,y)-deriv(F,y)*deriv(g,x),x,X),y,Y));if(jac!=0,return([lift(X),lift(Y)]))));0};
\\ a point with x rational and y a simple root of F(x,y)=0 in Q_p
probe(X,p,bc,dc)={my(E=subst(F,x,X),a2=polcoef(E,2,y),dsc=poldisc(E,y),s);
 if(a2==0||sqclass(dsc+O(p^(valuation(dsc,p)+20)),p)<1||sqclass(subst(D1,x,X)*bc+O(p^(valuation(subst(D1,x,X),p)+20)),p)<1,return(0));
 s=sqrt(dsc+O(p^(valuation(dsc,p)+60)));
 forstep(sg=1,-1,-2,if(sqclass(subst(subst(g,x,X),y,(-polcoef(E,1,y)+sg*s)/(2*a2))*dc,p)>0,return([X,sg])));0};
decide(p,bc,dc)={my(w);
 if(valuation(dc,p)%2&&valuation(bc,p)%2==0&&p>3&&(DEN%p),w=smoothzero(p,bc);if(w,return([1,w])));
 if(valuation(dc,p)%2==0&&valuation(bc,p)%2==0,for(t=-60,60,w=probe(t,p,bc,dc);if(w,return([1,w]))));
 if(p>10^6,error(["no witness at a large prime",p]));
 w=ballsearch(p,bc,dc,200000,if(p==2,40,if(p<100,12,4)));if(!w[1],error(["undecided",p,bc,dc,w]));w};
\\ candidates: the everywhere locally soluble determinant covers
src=readstr("four-cycle-determinant-covers.gp");line=select(s->#s>5&&Vec(s)[1..5]==Vec("rows="),src);eval(line[1]);
BR=[[2,1,[219]],[3,1,[219]],[4,1,[219]],[3,773/507,[39,10049]]];
EXCL=[[17,17],0,0,[2,6]];
memo=Map();total=0;surv=List();
{for(i=1,4,my(j=BR[i][1],r=BR[i][2],S=setup(j,r),ds=rows[i][3]);
  if(EXCL[i],ds=select(d->cl(d,EXCL[i][1])!=cl(EXCL[i][2],EXCL[i][1]),ds));
  print("branch ",[j,r]," exceptional primes ",#S," classes ",#ds);
  foreach(BR[i][3],bb,my(kept=List());
   foreach(ds,d,my(Sd=setunion(S,Set(Vec(factor(d*bb)[,1]))),alive=1);
    foreach(Sd,p,my(key=[i,bb,p,cl(bb,p),cl(d,p)],res0);
      if(!mapisdefined(memo,key,&res0),
        my(w=decide(p,cl(bb,p),cl(d,p)));res0=(w[1]>0);print(if(res0,"point ","obstruction "),key," ",w[2]);
        mapput(memo,key,res0));
      if(!res0,alive=0;break));
    if(alive,listput(kept,d)));
   print("branch ",[j,r]," b=",bb," kept ",#kept);listput(surv,[i,bb,Vec(kept)])));}
K=Vec(surv);
ok(apply(v->#v[3],K)==[48,2,2,2,1],"48, 2, 2, 2, 1 covers are everywhere locally soluble");
L96=select(d->cl(d,17)!=cl(17,17),rows[1][3]);
ok(K[1][3]==select(d->d%73==0,L96),"on the first branch exactly the classes divisible by 73");
ok(K[4][2]==39 && K[4][3]==[2393202554205256225695283169644770068605324355155256997191639441837,151134229243258499965336863646111997175192111470165685307689047328652239917],"b=39 keeps two classes");
ok(K[5][2]==10049 && K[5][3]==[78],"b=10049 keeps only d=78");

print("kept ",apply(v->[v[1],v[2],v[3]],K));
print("PASS ",checks," checks");
