// geometry of one four-simplex in the frame of the valence-four hinge P=1,Q=3,R=4 with apexes A=0,B=2 ; edge order 01 02 03 04 12 13 14 23 24 34
#pragma once
#include "../env/simplex.h"
struct Rng{ uint64_t s[4]; static uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));} explicit Rng(uint64_t seed){ for(int i=0;i<4;i++){ seed+=0x9e3779b97f4a7c15ULL; uint64_t z=seed; z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL; z=(z^(z>>27))*0x94d049bb133111ebULL; s[i]=z^(z>>31);} } uint64_t next(){ uint64_t r=rotl(s[0]+s[3],23)+s[0], t=s[1]<<17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rotl(s[3],45); return r; } double u(){ return (next()>>11)*0x1.0p-53 + 0x1.0p-54; } double n(){ double a=u(), b=u(); return std::sqrt(-2*std::log(a))*std::cos(2*PI*b); } };
static inline double mx(double a,double b){ return a>b?a:b; }
// minimal enclosing circle radius squared of a triangle with squared sides a,b,c ; t = (2 area)^2
static inline double rme2(double a,double b,double c,double t){ double m=mx(a,mx(b,c)),s=a+b+c-m; return s<=m?.25*m:.25*a*b*c/t; } // R^2 = abc/(16 area^2) = abc/(4 t)
// spoke interval : apex with squared distances d1,d2 to the ends of the axis (axis squared length e), third vertex of the hinge at squared distances e1,e2 from the same ends ; returns length and centre of the interval of the third squared distance
struct Iv{ double c,len; };
static inline Iv spoke(double e,double d1,double d2,double e1,double e2,double t,double R2){ double le=std::sqrt(e),u=(e+d1-d2)/(2*le),r2=d1-u*u,v=(e+e1-e2)/(2*le),s2=t/e; Iv r; r.len=0; r.c=0; if(!(r2>0)) return r; double Qx=mx(mx(e,mx(e1,e2)),mx(d1,d2)); double h2=Qx-R2; if(!(h2>0)) return r; double m2=Qx*Qx*Qx*Qx/(16*t*h2); if(!(m2<r2)) return r; r.c=(u-v)*(u-v)+r2+s2; r.len=4*std::sqrt(s2)*std::sqrt(r2-m2); return r; }
// link interval : length 4 r0 r2 sqrt(1-k^2) , k = Qrest^2/(4 sqrt(t) r0 r2)
struct Hinge{ double t,R2; }; // t=(2 area)^2
static inline Hinge hinge(double q13,double q14,double q34){ Hinge h; h.t=tri4(q13,q14,q34); h.R2=h.t>0?rme2(q13,q14,q34,h.t):0; return h; }
struct Apex{ double x,y,r2; }; // planar coordinates with P at the origin, Q=(sqrt q13,0), and the squared height
static inline Apex apex(double q13,double rx,double ry,double dP,double dQ,double dR){ double lq=std::sqrt(q13); Apex a; a.x=(q13+dP-dQ)/(2*lq); a.y=(dP-dR+rx*rx+ry*ry-2*a.x*rx)/(2*ry); a.r2=dP-a.x*a.x-a.y*a.y; return a; }
struct Link{ double c,len; }; static inline Link link(const Apex&a,const Apex&b,double t,double Qr){ Link l; l.len=0; l.c=0; if(!(a.r2>0&&b.r2>0)) return l; double p=a.r2*b.r2,k2=Qr*Qr*Qr*Qr/(16*t*p); if(!(k2<1)) return l; l.c=(a.x-b.x)*(a.x-b.x)+(a.y-b.y)*(a.y-b.y)+a.r2+b.r2; l.len=4*std::sqrt(p*(1-k2)); return l; }
static inline double max9(const double*q){ double m=q[0]; for(int i=2;i<10;i++) m=mx(m,q[i]); return m; } // all but the link edge 02
static inline double max10(const double*q){ return mx(max9(q),q[1]); }
// log of the weight omega = L^3 RA RB for the simplex q ; -1e300 outside of the supersets
static inline double lomega(const double*q,double*Lo=0,double*RAo=0,double*RBo=0){ Hinge h=hinge(q[5],q[6],q[9]); if(!(h.t>0)) return -1e300; Iv ra=spoke(q[6],q[0],q[3],q[5],q[9],h.t,h.R2),rb=spoke(q[5],q[4],q[7],q[6],q[9],h.t,h.R2); if(!(ra.len>0&&rb.len>0)) return -1e300; double lq=std::sqrt(q[5]),rx=(q[5]+q[6]-q[9])/(2*lq),ry=std::sqrt(h.t/q[5]); Apex A=apex(q[5],rx,ry,q[0],q[2],q[3]),B=apex(q[5],rx,ry,q[4],q[7],q[8]); Link l=link(A,B,h.t,max9(q)); if(!(l.len>0)) return -1e300; if(Lo)*Lo=l.len; if(RAo)*RAo=ra.len; if(RBo)*RBo=rb.len; return 3*std::log(l.len)+std::log(ra.len)+std::log(rb.len); }
// 1_C (-V+lam F) ; returns false outside of C
static inline bool energy(const double*q,double lam,double&E){ Full f; if(!full(q,f)) return false; double Q=max10(q); if(!(16*f.D>=Q*Q*Q*Q)) return false; E=-f.V+lam*f.F; return true; }
