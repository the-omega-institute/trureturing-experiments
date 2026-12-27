// cells in squared edge lengths normalised by q_PQ = 1 ; labels 0=A 1=P 2=B 3=Q 4=R ; edge order 01 02 03 04 12 13 14 23 24 34
// 0 AP , 1 AB (link) , 2 AQ (l_A) , 3 AR , 4 PB , 5 PQ , 6 PR , 7 BQ , 8 BR (l_B) , 9 QR
#pragma once
#include "../cert2/geo2.h"
static inline double sq(double x){ return x*x; }
static const double KAP[10]={2*PI/3,PI/2,PI/2,2*PI/3,2*PI/3,PI/2,PI/2,2*PI/3,PI/2,2*PI/3};
// full data of one simplex : b matrix (inverse Gram , symmetric extension) , angles , F , gradient of F
struct Dat{ double D,b[5][5],th[10],F,g[10],t2[10]; };
static inline bool dat(const double*q,Dat&f){ double a=q[0],b=q[1],c=q[2],d=q[3]; double g12=.5*(a+b-q[4]),g13=.5*(a+c-q[5]),g14=.5*(a+d-q[6]),g23=.5*(b+c-q[7]),g24=.5*(b+d-q[8]),g34=.5*(c+d-q[9]);
  double s0=a*b-g12*g12,s1=a*g23-g12*g13,s2=a*g24-g12*g14,s3=g12*g23-b*g13,s4=g12*g24-b*g14,s5=g13*g24-g23*g14; double c5=c*d-g34*g34,c4=g23*d-g34*g24,c3=g23*g34-c*g24,c2=g13*d-g34*g14,c1=g13*g34-c*g14; double D=s0*c5-s1*c4+s2*c3+s3*c2-s4*c1+s5*s5; f.D=D; if(!(D>0&&s0>0)) return false; double iD=1/D;
  double i11=(b*c5-g23*c4+g24*c3)*iD,i12=(-g12*c5+g13*c4-g14*c3)*iD,i22=(a*c5-g13*c2+g14*c1)*iD,i13=(g24*s5-g34*s4+d*s3)*iD,i23=(-g14*s5+g34*s2-d*s1)*iD,i33=(g14*s4-g24*s2+d*s0)*iD,i14=(-g23*s5+c*s4-g34*s3)*iD,i24=(g13*s5-c*s2+g34*s1)*iD,i34=(-g13*s4+g23*s2-g34*s0)*iD,i44=(g13*s3-g23*s1+c*s0)*iD;
  double m[5][5]; m[1][1]=i11; m[2][2]=i22; m[3][3]=i33; m[4][4]=i44; m[1][2]=m[2][1]=i12; m[1][3]=m[3][1]=i13; m[1][4]=m[4][1]=i14; m[2][3]=m[3][2]=i23; m[2][4]=m[4][2]=i24; m[3][4]=m[4][3]=i34; double s=0; for(int i=1;i<5;i++){ double r=0; for(int j=1;j<5;j++) r+=m[i][j]; m[0][i]=m[i][0]=-r; s+=r; } m[0][0]=s; std::memcpy(f.b,m,sizeof m); for(int i=0;i<5;i++) if(!(m[i][i]>0)) return false;
  f.F=0; for(int k=0;k<10;k++){ int i=PA[k],j=PB[k]; double co=-m[i][j]/std::sqrt(m[i][i]*m[j][j]); co=co>1?1:(co<-1?-1:co); f.th[k]=std::acos(co); f.t2[k]=tri4(q[TRI[k][0]],q[TRI[k][1]],q[TRI[k][2]]); f.F+=.5*std::sqrt(mx(f.t2[k],0))*(DEL[k]-f.th[k]); }
  for(int e=0;e<10;e++) f.g[e]=0; for(int k=0;k<10;k++){ double u=(DEL[k]-f.th[k])/(8*std::sqrt(f.t2[k])); const int*T=TRI[k]; double x=q[T[0]],y=q[T[1]],z=q[T[2]]; f.g[T[0]]+=u*(y+z-x); f.g[T[1]]+=u*(x+z-y); f.g[T[2]]+=u*(x+y-z); } return true; }
// vector evaluation on N lanes : F , D (negative if not realisable) , b_ii , angles
template<int N> struct VO{ alignas(64) double F[N],D[N],bi[5][N],th[10][N]; };
template<int N> __attribute__((always_inline)) static inline void ev(const double*__restrict q,VO<N>&o){
  #pragma GCC ivdep
  for(int l=0;l<N;l++){ double a=q[l],b=q[N+l],c=q[2*N+l],d=q[3*N+l]; double g12=.5*(a+b-q[4*N+l]),g13=.5*(a+c-q[5*N+l]),g14=.5*(a+d-q[6*N+l]),g23=.5*(b+c-q[7*N+l]),g24=.5*(b+d-q[8*N+l]),g34=.5*(c+d-q[9*N+l]);
  double s0=a*b-g12*g12,s1=a*g23-g12*g13,s2=a*g24-g12*g14,s3=g12*g23-b*g13,s4=g12*g24-b*g14,s5=g13*g24-g23*g14; double c5=c*d-g34*g34,c4=g23*d-g34*g24,c3=g23*g34-c*g24,c2=g13*d-g34*g14,c1=g13*g34-c*g14;
  double D=s0*c5-s1*c4+s2*c3+s3*c2-s4*c1+s5*s5;
  double i11=b*c5-g23*c4+g24*c3,i12=-g12*c5+g13*c4-g14*c3,i22=a*c5-g13*c2+g14*c1,i13=g24*s5-g34*s4+d*s3,i23=-g14*s5+g34*s2-d*s1,i33=g14*s4-g24*s2+d*s0,i14=-g23*s5+c*s4-g34*s3,i24=g13*s5-c*s2+g34*s1,i34=-g13*s4+g23*s2-g34*s0,i44=g13*s3-g23*s1+c*s0;
  double i01=-(i11+i12+i13+i14),i02=-(i12+i22+i23+i24),i03=-(i13+i23+i33+i34),i04=-(i14+i24+i34+i44),i00=-(i01+i02+i03+i04);
  double r0=1/std::sqrt(i00>1e-300?i00:1e-300),r1=1/std::sqrt(i11>1e-300?i11:1e-300),r2=1/std::sqrt(i22>1e-300?i22:1e-300),r3=1/std::sqrt(i33>1e-300?i33:1e-300),r4=1/std::sqrt(i44>1e-300?i44:1e-300);
  double e4=q[4*N+l],e5=q[5*N+l],e6=q[6*N+l],e7=q[7*N+l],e8=q[8*N+l],e9=q[9*N+l];
  auto cl=[](double x){ x=x>1?1:x; return x<-1?-1:x; }; auto ar=[](double a,double b,double c){ double s=a+b-c; double t=a*b-.25*s*s; return .5*std::sqrt(t>0?t:0); };
  double t0=std::acos(cl(-i01*r0*r1)),t1=std::acos(cl(-i02*r0*r2)),t2=std::acos(cl(-i03*r0*r3)),t3=std::acos(cl(-i04*r0*r4)),t4=std::acos(cl(-i12*r1*r2)),t5=std::acos(cl(-i13*r1*r3)),t6=std::acos(cl(-i14*r1*r4)),t7=std::acos(cl(-i23*r2*r3)),t8=std::acos(cl(-i24*r2*r4)),t9=std::acos(cl(-i34*r3*r4));
  o.th[0][l]=t0; o.th[1][l]=t1; o.th[2][l]=t2; o.th[3][l]=t3; o.th[4][l]=t4; o.th[5][l]=t5; o.th[6][l]=t6; o.th[7][l]=t7; o.th[8][l]=t8; o.th[9][l]=t9;
  o.F[l]=ar(e7,e8,e9)*(PI/3-t0)+ar(e5,e6,e9)*(PI/2-t1)+ar(e4,e6,e8)*(PI/2-t2)+ar(e4,e5,e7)*(PI/3-t3)+ar(c,d,e9)*(PI/3-t4)+ar(b,d,e8)*(PI/2-t5)+ar(b,c,e7)*(PI/2-t6)+ar(a,d,e6)*(PI/3-t7)+ar(a,c,e5)*(PI/2-t8)+ar(a,b,e4)*(PI/3-t9);
  bool ok=(a>0)&(D>0)&(s0>0)&(i00>0)&(i11>0)&(i22>0)&(i33>0)&(i44>0); double iD=1/(D>1e-300?D:1e-300); o.D[l]=ok?D:-1; o.bi[0][l]=i00*iD; o.bi[1][l]=i11*iD; o.bi[2][l]=i22*iD; o.bi[3][l]=i33*iD; o.bi[4][l]=i44*iD; } }
struct Box{ double lo[10],hi[10]; }; // entry 5 is 1 , entry 1 is set by linkrange
// range of the link edge over the cone inside the box , from tangent planes of the concave function D^{1/4} : D^{1/4}(m)+grad(q-m) >= max(Qlow,q1)/2
static inline bool linkrange(Box&B,double&l0,double&l1){ double c[10],Ql=1; for(int k=0;k<10;k++) if(k!=1){ c[k]=.5*(B.lo[k]+B.hi[k]); Ql=mx(Ql,B.lo[k]); }
  Fr f; if(!frame(c[5],c[6],c[9],f)) return true; Ax A=axA(f,c[0],c[3]),C=axB(f,c[4],c[7]); double ra=hgt2(A,f.s2A,c[2]),rb=hgt2(C,f.s2B,c[8]); if(!(ra>0&&rb>0)){ l0=-1; l1=-1; return true; } Apex a=apex(f.q5,f.rx,f.ry,c[0],c[2],c[3]),b=apex(f.q5,f.rx,f.ry,c[4],c[7],c[8]); double p=std::sqrt(ra*rb),c0=sq(a.x-b.x)+sq(a.y-b.y)+ra+rb; 
  l0=0; l1=1e9; static const double AN[]={90,75,60,50,40,30,105,120,130,140,150}; for(double an:AN){ c[1]=c0-2*p*std::cos(an*PI/180); Dat d; if(!(c[1]>0)||!dat(c,d)) continue; double r=std::sqrt(std::sqrt(d.D)),S=r,g1=-.25*r*d.b[0][2]; for(int k=0;k<10;k++) if(k!=1&&k!=5) S+=std::fabs(.25*r*d.b[PA[k]][PB[k]])*.5*(B.hi[k]-B.lo[k]); // S + g1 (l-c1) >= max(Ql,l)/2
    double rhs=.5*Ql-S; if(g1>1e-9) l0=mx(l0,c[1]+rhs/g1); else if(g1<-1e-9) l1=std::min(l1,c[1]+rhs/g1); else if(rhs>0) return false; if(g1<.5-1e-9) l1=std::min(l1,(S-g1*c[1])/(.5-g1)); if(g1>.5+1e-9) l0=mx(l0,(S-g1*c[1])/(.5-g1)); }
  return l1>l0; }
