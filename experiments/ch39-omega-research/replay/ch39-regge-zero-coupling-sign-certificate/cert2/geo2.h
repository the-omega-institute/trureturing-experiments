// second version of the explicit fill-in : exact link fibre , parabolic spoke densities conditioned on the opposite apex
#pragma once
#include "geo.h"
struct Fr{ double t,st,lq,rx,ry,q5,q6,q9; double vA,s2A,vB,s2B,l6,l5; }; // frame of one replica
static inline bool frame(double q5,double q6,double q9,Fr&f){ f.q5=q5; f.q6=q6; f.q9=q9; f.t=tri4(q5,q6,q9); if(!(f.t>0)) return false; f.st=std::sqrt(f.t); f.l5=std::sqrt(q5); f.l6=std::sqrt(q6); f.rx=(q5+q6-q9)/(2*f.l5); f.ry=std::sqrt(f.t/q5); f.vA=(q6+q5-q9)/(2*f.l6); f.s2A=f.t/q6; f.vB=(q5+q6-q9)/(2*f.l5); f.s2B=f.t/q5; return true; }
struct Ax{ double c,rho2; }; // spoke : l = c -+ ... , height^2 = rho2-(l-c)^2/(4 s2)
static inline Ax axA(const Fr&f,double d1,double d2){ double u=(f.q6+d1-d2)/(2*f.l6); Ax a; a.rho2=d1-u*u; a.c=(u-f.vA)*(u-f.vA)+a.rho2+f.s2A; return a; }
static inline Ax axB(const Fr&f,double d1,double d2){ double u=(f.q5+d1-d2)/(2*f.l5); Ax a; a.rho2=d1-u*u; a.c=(u-f.vB)*(u-f.vB)+a.rho2+f.s2B; return a; }
static inline double hgt2(const Ax&a,double s2,double l){ double d=l-a.c; return a.rho2-d*d/(4*s2); }
// half width squared of the admissible spokes given the height^2 of the opposite apex and the maximum of the other eight edges
static inline double hw2(const Ax&a,double s2,double t,double r2opp,double Q8){ double Q2=Q8*Q8; return 4*s2*(a.rho2-Q2*Q2/(16*t*r2opp)); }
static inline double lgam(double w2,double x){ double y=w2-x*x; if(!(y>0)) return -1e300; return std::log(.75*y/(w2*std::sqrt(w2))); }
// exact link fibre { l : K sqrt(1-((c-l)/2p)^2) >= max(Q9,l)^2 } , Newton steps stay outside
static inline bool fib(double p,double c,double K,double Q9,double&lo,double&hi){ double k=Q9*Q9/K; if(!(k<1)) return false; double w=2*p*std::sqrt(1-k*k); lo=c-w; hi=c+w; if(hi>Q9){ for(int it=0;it<30;it++){ double y=(hi-c)/(2*p),s=std::sqrt(1-y*y),m=mx(Q9,hi),G=K*s-m*m; if(G>=-1e-13*K) break; double dG=-K*y/(2*p*s)-(hi>Q9?2*hi:0); if(!(dG<0)) return false; double h2=hi-G/dG; if(h2<Q9) h2=mx(h2,-1e300); hi=h2; if(hi<lo) return false; } } if(lo>Q9){ for(int it=0;it<30;it++){ double y=(lo-c)/(2*p),s=std::sqrt(1-y*y),G=K*s-lo*lo; if(G>=-1e-13*K) break; double dG=-K*y/(2*p*s)-2*lo; if(!(dG>0)) return false; lo-=G/dG; if(lo>hi) return false; } } return hi>lo; }
static inline double med3(Rng&R){ double a=2*R.u()-1,b=2*R.u()-1,c=2*R.u()-1; return std::max(std::min(a,b),std::min(std::max(a,b),c)); }
