\\ Images of the completion curve under two readings (PARI/GP 2.15.4).
\\ Run: gp -q -s 100000000 two-reading-nodes.gp
default(parisizemax,2000000000);
checks=0;
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];M=V~*matdiagonal([1,7,7])*V/7884;
getraw(ii,r,si,X,Y)={my(a=M[ii[1],ii[3]],b=M[ii[1],ii[4]],c=M[ii[2],ii[3]],d=si*M[ii[2],ii[4]],Q=[1,X,a;X,1,c;a,c,1/r],v=Q^-1*[b,d,Y/r]~,D=(7/3)*Q^-1-matdiagonal([1,1,r])-r*v*v~,H=D^-1,U=Q-H);return([Q,H,U])};

impl(j,r,si,p,X,Y,t0,s0,rev=0)={
 my(ii=concat([ai0,j],setminus([1,2,3,4],[ai0,j])),mm=getraw(ii,r,si,Mod(X,p),Mod(Y,p)),Q=mm[1],H=mm[2],U=mm[3],l0=[Mod(t0,p),s0,1]~,v=[x,1,0]~,L=(v~*U*v)*l0-2*(l0~*U*v)*v,S=subst(L,x,y),B=L~*H*S,N=L~*Q*L,fn=(L~*Q[,1+rev])^2,gn=(L~*Q[,2-rev])^2,f1=fn-z*N,g1=subst(gn-w*N,x,y),R=polresultant(B,f1,x),T=polresultant(R,g1,y));
 if(poldegree(T,z)!=8||poldegree(T,w)!=8,error("degrees"));T;
};
sqfree(h,t)={my(g=gcd(h,deriv(h,t)));h/g};
profile(h,t)={my(A=factor(h),out=vector(10));for(i=1,matsize(A)[1],out[A[i,2]]+=poldegree(A[i,1],t));out};
boundary(T)={my(infz=polcoef(T,8,z),infw=polcoef(T,8,w),z0=subst(T,z,0),w0=subst(T,w,0),h=sum(i=0,8,sum(j=0,8,polcoef(polcoef(T,8-i,z),8-j,w)*x^i*y^j)),m0=100,tangent=0);
 for(k=0,8,my(c=polcoef(subst(subst(h,x,x*t),y,y*t),k,t));if(c,m0=k;tangent=c;break));
 my(delta=poldisc(T,w),lead=pollead(T,w),q=profile(delta,z));
 [poldegree(infz,w),profile(infz,w),poldegree(infw,z),profile(infw,z),profile(z0,w),profile(w0,z),m0,profile(subst(tangent,y,1),x),poldegree(delta,z),q]};

test(T)={
 my(bpol=[polcoef(T,8,z),polcoef(T,8,w),subst(T,z,0),subst(T,w,0)],vars=[w,z,w,z],N=0);
 for(i=1,4,my(v=vars[i],bd=bpol[i],ph=profile(bd,v));if(poldegree(bd,v)!=if(i<=2,4,8)||ph[if(i<=2,1,2)]!=4||!subst(bd,v,0),return([])));
 my(h=sum(i=0,8,sum(j=0,8,polcoef(polcoef(T,8-i,z),8-j,w)*x^i*y^j)),tang=polcoef(subst(subst(h,x,x*t),y,y*t),4,t));
 if(sum(k=0,3,polcoef(subst(subst(h,x,x*t),y,y*t),k,t)!=0),return([]));if(!tang||poldegree(subst(tang,y,1),x)!=4||!poldisc(subst(tang,y,1),x),return([]));
 my(A=deriv(T,z),B=deriv(T,w),d=poldisc(T,w),fs=factor(d)[,1],bad=List(),H=deriv(A,z)*deriv(B,w)-deriv(A,w)^2);
 for(i=1,#fs,my(X=ffgen(fs[i],'ii),f=subst(T,z,X),f1=subst(A,z,X),f2=subst(B,z,X),u=gcd(gcd(f,f1),f2));if(!poldegree(u,w),next);if(X==0||!subst(u,w,0),return([]));
   if(checkProjection&&poldegree(u,w)!=1,return([]));if(poldegree(gcd(u,subst(H,z,X)),w)||poldegree(gcd(u,deriv(u,w)),w),listput(bad,[poldegree(fs[i],z),poldegree(u,w)]));N+=poldegree(fs[i],z)*poldegree(u,w));
 [N,Vec(bad)]
};
\\ the lines <l,Q e_1>=0 and <l,Q e_2>=0 miss the four common points of the conics U=0 and H=0
res2(A,B)={my(a=A[1,1],b=2*A[1,2],c=A[2,2],a1=B[1,1],b1=2*B[1,2],c1=B[2,2]);(a*c1-a1*c)^2-(a*b1-a1*b)*(b*c1-b1*c)};
cornerok(dat)={for(c=1,2,my(K=matker(Mat(dat[1][,c]~)));if(#K!=2||!res2(K~*dat[3]*K,K~*dat[2]*K),return(0)));1};
one(j,r,si,p,x0=-1,y0=-1,rev=0)={my(ii=concat([ai0,j],setminus([1,2,3,4],[ai0,j])),a=M[ii[1],ii[3]],b=M[ii[1],ii[4]],c=M[ii[2],ii[3]],d=si*M[ii[2],ii[4]]);
 for(i=if(x0==-1,0,x0),if(x0==-1,12,x0),my(X=Mod(i,p),Q=[1,X,a;X,1,c;a,c,1/r],Z=[b,d,y/r]~,F=matdet(Q)/r-Z~*matadjoint(Q)*Z);if(!matdet(Q)||!poldegree(F),next);
 foreach(Vec(polrootsmod(F,p)),Y,if(!subst(deriv(F,y),y,Y)||(y0!=-1&&Y!=Mod(y0,p)),next);my(dat=[]);iferr(dat=getraw(ii,r,si,X,Y),E,next);if(!matdet(dat[3])||!poldisc(matdet(dat[2]*matadjoint(dat[3])*dat[2]-x*dat[3]),x),next);if(!cornerok(dat),next);
 my(U=dat[3],pt=[]);for(k=0,p-1,my(t=Mod(k,p),l=[t,y,1]~,fr=l~*U*l);if(!poldegree(fr),next);my(roots=polrootsmod(fr,p));if(#roots,pt=[t,roots[1]];break));if(!#pt,next);my(T=impl(j,r,si,p,X,Y,pt[1],pt[2],rev),val=test(T));if(#val,return([j,r,si,p,lift(X),lift(Y),lift(pt),rev,val]))));[]};
ai0=1;checkProjection=0;
for(j=2,4,foreach([1,772/675,4/3,773/507],r,forstep(si=-1,1,2,my(v=one(j,r,si,2003));if(!#v||v[9]!=[42,[]],error("generic"));checks++;print(["generic",v[1..8]]))));

checkProjection=1;
fixed(i,j,rev)={ai0=i;my(ii=concat([i,j],setminus([1,2,3,4],[i,j])));forprime(p=2003,2200,my(X=lift(Mod(M[i,j],p)),Y=lift(Mod(M[ii[3],ii[4]],p)),v=one(j,1,1,p,X,Y,rev));if(#v&&v[9]==[42,[]],checks++;print(["fixed",i,v[1..8]]);return));error("fixed",i,j,rev)};
for(i=1,3,for(j=i+1,4,for(rev=0,1,fixed(i,j,rev))));

ratmodel(i,j)={my(ii=concat([i,j],setminus([1,2,3,4],[i,j])),mm=getraw(ii,1,1,M[i,j],M[ii[3],ii[4]]),Q=mm[1],H=mm[2],U=mm[3],l0=qfsolve(U));if(type(l0)!="t_COL"||!l0[3],error("conic",l0));l0/=l0[3];my(v=[x,1,0]~,L=(v~*U*v)*l0-2*(l0~*U*v)*v,S=subst(L,x,y),B=L~*H*S,N=L~*Q*L,fn=(L~*Q[,1])^2,gn=(L~*Q[,2])^2,f1=fn-z*N,g1=subst(gn-w*N,x,y),R=polresultant(B/content(B),f1/content(f1),x),T=polresultant(R/content(R),g1/content(g1),y));T/content(T)};


sumv(A,B)=A+B;
mulv(A,B)={my(C=[A[1]*B[1],A[1]*B[2],A[2]*B[1],A[2]*B[2]]);[vecmin(C),vecmax(C)]};
invert(A)={if(A[1]*A[2]<=0,error("division interval"));[1/A[2],1/A[1]]};
evalp(P,v,t)={my(ans=[0,0]);forstep(i=poldegree(P,t),0,-1,my(c=polcoef(P,i,t));ans=mulv(ans,v)+[c,c]);ans};
classifyreal(i,j)={my(plane=ratmodel(i,j),ex=poldisc(plane,w),ey=polresultant(plane,deriv(plane,z),w),sg=gcd(ex,ey));sg=sg/gcd(sg,deriv(sg,z));if(poldegree(sg,z)!=42,error("node projection"));my(A=deriv(plane,z),B=deriv(plane,w),H=deriv(A,w)^2-deriv(A,z)*deriv(B,w),fs=factor(sg)[,1],N=0,D=0);
 for(k=0,7,my(c=polcoef(deriv(prod(l=0,7,if(l==k,1,(t-l)/(k-l))),t),0,t));if(c,D+=c*polresultant(B,plane+k,w);N+=c*polresultant(B,plane+k*w,w)));
 if(Vec(apply(poldegree,fs))!=[6,6,30],error("orbits"));my(lw=polcoef(plane,8,w),lf=factor(lw)[,1]);if(poldegree(lw,z)!=4||#select(f->poldegree(f,z)==1,lf),error("rational point over w=oo"));checks++;if(poldegree(gcd(sg,D)),error("singular root ambiguity"));my(cnt=[0,0]);
 for(k=1,#fs,my(rr=polrootsreal(fs[k]),co=10^120);for(h=1,#rr,my(s=floor(rr[h]*co),box=[s/co,(s+1)/co],wd=mulv(evalp(N,box,z),invert(evalp(D,box,z))),val=[0,0]);if(polsturm(fs[k],box)!=1,error("isolation"));
 forstep(n=poldegree(H,w),0,-1,val=mulv(val,wd)+evalp(polcoef(H,n,w),box,z));
 if(val[1]*val[2]<=0,error("Hessian interval"));cnt[if(val[1]>0,1,2)]++));
 checks++;print(["real types",i,j,cnt]);
};
default(realprecision,150);
for(i=1,3,for(j=i+1,4,classifyreal(i,j)));
print("PASS ",checks," checks");
