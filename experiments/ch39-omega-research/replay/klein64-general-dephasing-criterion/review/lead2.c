/* Own program: largest losing lead a/G(R)-1 inside the family
   others = slot 2 (+) clump of m slots, R = X* = 1 (+) rhohat, rhohat the coherent closed frame of
   the clump (retention c); C_2B = g, C_12 = p, C_1B = q; v = (v2, vB,...,vB); rho_11 = 1+lam.
   Deviations from the closed frame are iterated (long double), so tiny leads are resolved.
   The difference between the weights of slots 1 and 2 is iterated on its own (see loses), so
   this also holds when v2 is not small.
   usage: lead m seed seconds [quiet]                                                      */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
typedef long double L;
static L m; 
static int frame(L c, L *d, L *e){ /* rhohat = d I-ish: diag d, offdiag e */
  L disc=(m-2)*(m-2)*c*c-4*(m-1)*(1-2*c);
  if(disc<0) return 0;
  L x=((m-2)*c+sqrtl(disc))/(2*(m-1)*c);
  if(!(x>0)||x>1) return 0;
  *d=1/(1+(m-1)*c*c*x*x); *e=x*(*d); return 1;
}
/* returns 1 if slot 1 loses, 0 if it wins, -1 undecided.
   dl = (weight of slot 1) - (weight of slot 2) is iterated on its own, with
   dl' = dl (a + al) + m (wB^2 - g^2 y^2).  Both slots receive the same term w2*w2 each beat;
   when v2 is not tiny that term is far larger than the lead, and the lead would be lost to
   rounding if it were read off as a - al.                                               */
static int loses(L c,L g,L p,L q,L v2,L vB,L lam,int *beats){
  L d0,e0; if(!frame(c,&d0,&e0)) return -1;
  L da=lam, dal=0, dl=lam, dd=0, de=0, y=0;
  int n;
  for(n=0;n<20000;n++){
    if(fabsl(da)>0.5L||fabsl(dal)>0.5L||fabsl(dd)>0.5L) break;
    L w2=p*v2, wB=q*vB, d=d0+dd, e=e0+de, a=1+da, al=1+dal;
    L sB=d+(m-1)*c*e;
    L ndal=2*dal+dal*dal+w2*w2+m*g*g*y*y;
    L ndl=dl*(2+da+dal)+m*(wB*wB-g*g*y*y);
    L nda=ndal+ndl;
    L cm=wB*wB+g*g*y*y;
    L ndd=2*d0*dd+dd*dd+(m-1)*c*c*(2*e0*de+de*de)+cm;
    L nde=2*c*(d0*de+e0*dd+dd*de)+(m-2)*c*c*(2*e0*de+de*de)+cm;
    L ny=g*y*(al+sB)+w2*wB;
    L nv2=w2*(a+al)+m*wB*g*y;
    L nvB=wB*(a+sB)+w2*g*y;
    da=nda;dal=ndal;dl=ndl;dd=ndd;de=nde;y=ny;v2=nv2;vB=nvB;
  }
  L al=1+dal, a=al+dl, d=d0+dd, e=e0+de;
  int k;
  for(k=0;k<4000;k++){
    L tr=a+al+m*d;
    if(a>0.5000001L*tr){ if(beats)*beats=n+k; return 0;}
    if(al>0.5000001L*tr|| a<1e-7L*(al>d?al:d)){ if(beats)*beats=n+k; return 1;}
    a/=tr;al/=tr;dl/=tr;d/=tr;e/=tr;y/=tr;v2/=tr;vB/=tr;
    L w2=p*v2, wB=q*vB, sB=d+(m-1)*c*e;
    L nal=al*al+w2*w2+m*g*g*y*y, ndl=dl*(a+al)+m*(wB*wB-g*g*y*y), na=nal+ndl;
    L cm=wB*wB+g*g*y*y;
    L nd=d*d+(m-1)*c*c*e*e+cm, ne=2*c*d*e+(m-2)*c*c*e*e+cm;
    L ny=g*y*(al+sB)+w2*wB, nv2=w2*(a+al)+m*wB*g*y, nvB=wB*(a+sB)+w2*g*y;
    a=na;al=nal;dl=ndl;d=nd;e=ne;y=ny;v2=nv2;vB=nvB;
  }
  return -1;
}
static int validL(L c,L g,L p,L q,L v2,L vB,L lam){
  L d,e; if(!frame(c,&d,&e)) return 0;
  if(!(c>0&&c<1&&g>0&&g<1&&p>0&&p<1&&q>0&&q<1)) return 0;
  /* C psd: Schur on (slot1, slot2, clump-average): matrix [[1,p,q],[p,1,g],[q,g,(1+(m-1)c)/m]] */
  L s=(1+(m-1)*c)/m;
  L D2=s-g*g; if(D2<=0) return 0;
  L D3=1*(s-g*g)-p*(p*s-g*q)+q*(p*g-q); if(D3<=0) return 0;
  /* rho psd: v2^2 + m vB^2/(d+(m-1)e) <= a = 1+lam */
  if(v2*v2+m*vB*vB/(d+(m-1)*e)>=1+lam) return 0;
  return 1;
}
static int valid(L c,L g,L p,L q,L v2,L vB){ return validL(c,g,p,q,v2,vB,1); }
static L best_lead(L c,L g,L p,L q,L v2,L vB){
  /* largest lam (to 1e-4 relative) for which slot 1 loses and rho is positive semidefinite; 0 if none.
     lam must be at least lmin = v2^2 + m vB^2/(d+(m-1)e) - 1 */
  if(!validL(c,g,p,q,v2,vB,2)) return 0;
  L d,e; frame(c,&d,&e);
  L lmin=v2*v2+m*vB*vB/(d+(m-1)*e)-1;
  L a=-1200*log(2.0), b=logl(2.0L);
  if(lmin>0){ L l0=logl(lmin*(1+1e-9L)); if(l0>a) a=l0; }
  if(a>=b) return 0;
  if(loses(c,g,p,q,v2,vB,expl(a),0)!=1) return 0;
  while(b-a>1e-4L){ L t=(a+b)/2; if(loses(c,g,p,q,v2,vB,expl(t),0)==1) a=t; else b=t; }
  return expl(a);
}
static double U(void){return (rand()+0.5)/(RAND_MAX+1.0);} 
static double N01(void){return sqrt(-2*log(U()))*cos(6.283185307179586*U());}
int main(int ac,char**av){
  if(ac==6){ /* fixed c,g : lead m seed seconds c g  -> optimise p,q,v2,vB */
    m=atof(av[1]); srand(atoi(av[2])); double T=atof(av[3]); L c=strtold(av[4],0), g=strtold(av[5],0);
    time_t t0=time(0); L B=0;
    while(difftime(time(0),t0)<T){
      L z[4],cur=0; int tries=0;
      do{ z[0]=pow(10,-3*U()); z[1]=z[0]*g*pow(10,0.6*(U()-.5)); z[2]=pow(10,-0.3-U()*(m<4?60:m<8?20:8)); z[3]=z[2]*pow(10,1.5*(U()-.7));
        cur=best_lead(c,g,z[0],z[1],z[2],z[3]); tries++; }while(cur<=0&&tries<20000&&difftime(time(0),t0)<T);
      if(cur<=0) continue; L st=.5;
      for(int it=0;it<3000&&difftime(time(0),t0)<T;it++){ L y[4]; for(int i=0;i<4;i++) y[i]=z[i];
        for(int i=0;i<4;i++) if(U()<.6) y[i]*=expl(st*(i>1&&m<8?3:1)*N01());
        if(U()<.4){L k=expl(st*(m<8?6:2)*N01()); y[2]*=k; y[3]*=k;}
        L v=best_lead(c,g,y[0],y[1],y[2],y[3]); if(v>cur){cur=v; for(int i=0;i<4;i++) z[i]=y[i]; st*=1.2; if(st>1)st=1;} else {st*=0.985; if(st<1e-4)break;} }
      if(cur>B){B=cur; int bt=0; loses(c,g,z[0],z[1],z[2],z[3],B*0.999,&bt);
        printf("m=%.0Lf c=%.6Lf g=%.6Lf (limit %.6Lf): lead %.5Lg (2^%.3Lf) p=%.5Lf q=%.5Lf v2=%.6Lg vB=%.6Lg beats %d\n",m,c,g,sqrtl((1+(m-1)*c)/m),B,log2l(B),z[0],z[1],z[2],z[3],bt); fflush(stdout);} }
    return 0; }
  if(ac>9){ /* evaluate: lead m x x x c g p q v2 vB */
    m=atof(av[1]); L z[6]; for(int i=0;i<6;i++) z[i]=strtold(av[5+i-1+0],0);
    printf("valid %d  max losing lead %.6Lg (log2 %.4Lf)\n",valid(z[0],z[1],z[2],z[3],z[4],z[5]),best_lead(z[0],z[1],z[2],z[3],z[4],z[5]),log2l(best_lead(z[0],z[1],z[2],z[3],z[4],z[5])));
    return 0; }
  m=atof(av[1]); srand(atoi(av[2])); double T=atof(av[3]);
  time_t t0=time(0);
  L B=0,Z[6]={0};
  /* parameters: logit c, g as fraction f of the psd limit, log p, log(q/(p g)), log v2, log vB */
  while(difftime(time(0),t0)<T){
    double c0; L z[6],cur=0;
    int tries=0;
    do{
      c0=0.02+0.95*U(); L s=(1+(m-1)*c0)/m; 
      z[0]=c0; z[1]=sqrtl(s)*(1-pow(10,-1-4*U())); z[2]=pow(10,-3*U()); z[3]=z[2]*z[1]*pow(10,0.6*(U()-.5));
      z[4]=pow(10,-0.3-U()*(m<4?60:m<8?20:8)); z[5]=z[4]*pow(10,1.5*(U()-.7));
      cur=best_lead(z[0],z[1],z[2],z[3],z[4],z[5]); tries++;
    }while(cur<=0&&tries<20000&&difftime(time(0),t0)<T);
    if(cur<=0) continue;
    L st=0.3; int fail=0;
    for(int it=0;it<4000&&difftime(time(0),t0)<T;it++){
      L y[6]; 
      for(int i=0;i<6;i++) y[i]=z[i];
      if(U()<.6) {L s=(1+(m-1)*z[0])/m; L f=1-z[1]/sqrtl(s); L lc=logl(z[0]/(1-z[0]))+st*0.3*N01(); y[0]=1/(1+expl(-lc)); f=f*expl(st*N01()); if(f>0.5)f=0.5; L s2=(1+(m-1)*y[0])/m; y[1]=sqrtl(s2)*(1-f);} 
      if(U()<.6) y[2]*=expl(st*N01());
      if(U()<.6) y[3]*=expl(st*N01());
      if(U()<.6) y[4]*=expl(st*(m<8?3:1)*N01());
      if(U()<.6) y[5]*=expl(st*(m<8?3:1)*N01());
      if(U()<.4) {L k=expl(st*(m<8?6:2)*N01()); y[4]*=k; y[5]*=k;}
      L v=best_lead(y[0],y[1],y[2],y[3],y[4],y[5]);
      if(v>cur){cur=v; for(int i=0;i<6;i++)z[i]=y[i]; st*=1.2; if(st>1)st=1; fail=0;} else {fail++; st*=0.985; if(st<1e-4) break;}
    }
    if(cur>B){B=cur; for(int i=0;i<6;i++)Z[i]=z[i];
      int bt=0; loses(Z[0],Z[1],Z[2],Z[3],Z[4],Z[5],B*0.999,&bt);
      printf("m=%.0Lf slots %.0Lf: lead %.5Lg (2^%.3Lf) c=%.5Lf g=%.6Lf (limit %.6Lf) p=%.5Lf q=%.5Lf v2=%.5Lg vB=%.5Lg beats %d\n",m,m+2,B,log2l(B),Z[0],Z[1],sqrtl((1+(m-1)*Z[0])/m),Z[2],Z[3],Z[4],Z[5],bt); fflush(stdout);} 
  }
  return 0;
}
