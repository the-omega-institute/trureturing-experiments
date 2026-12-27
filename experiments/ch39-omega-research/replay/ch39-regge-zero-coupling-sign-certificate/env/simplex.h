// one four-simplex, structure of arrays ; edge order 01 02 03 04 12 13 14 23 24 34 ; short edges 0 3 4 7 9 (cycle 0-1-2-3-4-0)
#pragma once
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <array>
#include <algorithm>
#include <string>
#include <cstdint>
static const int PA[10]={0,0,0,0,1,1,1,2,2,3},PB[10]={1,2,3,4,2,3,4,3,4,4};
static const int EI[5][5]={{-1,0,1,2,3},{0,-1,4,5,6},{1,4,-1,7,8},{2,5,7,-1,9},{3,6,8,9,-1}};
static const bool SHORT[10]={1,0,0,1,1,0,0,1,0,1};
// complement triangle of the pair k : three edges
static const int TRI[10][3]={{7,8,9},{5,6,9},{4,6,8},{4,5,7},{2,3,9},{1,3,8},{1,2,7},{0,3,6},{0,2,5},{0,1,4}};
static const double PI=3.14159265358979323846;
static const double DEL[10]={PI/3,PI/2,PI/2,PI/3,PI/3,PI/2,PI/2,PI/3,PI/2,PI/3}; // pair short -> hinge of valence six
struct Full{ double D,V,F,th[10],g[5],A2[10]; }; // A2 : 4 area^2 of the triangle opposite to the pair
static inline double tri4(double a,double b,double c){ double s=a+b-c; return a*b-.25*s*s; } // (2A)^2
static inline bool full(const double*q,Full&f){
  double a=q[0],b=q[1],c=q[2],d=q[3]; double g12=.5*(a+b-q[4]),g13=.5*(a+c-q[5]),g14=.5*(a+d-q[6]),g23=.5*(b+c-q[7]),g24=.5*(b+d-q[8]),g34=.5*(c+d-q[9]);
  double s0=a*b-g12*g12,s1=a*g23-g12*g13,s2=a*g24-g12*g14,s3=g12*g23-b*g13,s4=g12*g24-b*g14,s5=g13*g24-g23*g14; double c5=c*d-g34*g34,c4=g23*d-g34*g24,c3=g23*g34-c*g24,c2=g13*d-g34*g14,c1=g13*g34-c*g14,c0=g13*g24-g23*g14;
  double D=s0*c5-s1*c4+s2*c3+s3*c2-s4*c1+s5*c0; f.D=D; if(!(D>0)||!(s0>0)) return false;
  double i11=b*c5-g23*c4+g24*c3,i12=-g12*c5+g13*c4-g14*c3,i22=a*c5-g13*c2+g14*c1,i13=g24*s5-g34*s4+d*s3,i23=-g14*s5+g34*s2-d*s1,i33=g14*s4-g24*s2+d*s0,i14=-g23*s5+c*s4-g34*s3,i24=g13*s5-c*s2+g34*s1,i34=-g13*s4+g23*s2-g34*s0,i44=g13*s3-g23*s1+c*s0;
  double i01=-(i11+i12+i13+i14),i02=-(i12+i22+i23+i24),i03=-(i13+i23+i33+i34),i04=-(i14+i24+i34+i44),i00=-(i01+i02+i03+i04);
  if(!(i00>0&&i11>0&&i22>0&&i33>0&&i44>0)) return false;
  double dg[5]={i00,i11,i22,i33,i44},of[10]={i01,i02,i03,i04,i12,i13,i14,i23,i24,i34}; f.V=std::sqrt(D)/24; double F=0; for(int k=0;k<10;k++){ double co=-of[k]/std::sqrt(dg[PA[k]]*dg[PB[k]]); co=co>1?1:(co<-1?-1:co); f.th[k]=std::acos(co); f.A2[k]=tri4(q[TRI[k][0]],q[TRI[k][1]],q[TRI[k][2]]); F+=.5*std::sqrt(f.A2[k]>0?f.A2[k]:0)*(DEL[k]-f.th[k]); } f.F=F; for(int i=0;i<5;i++) f.g[i]=dg[i]/D; return true; }
// vector version : n lanes, q[e*n+l] ; returns V (negative if not positive definite) and F
template<int N> __attribute__((always_inline)) static inline void vf(const double*__restrict q,double*__restrict V,double*__restrict F){
  #pragma GCC ivdep
  for(int l=0;l<N;l++){ double a=q[l],b=q[N+l],c=q[2*N+l],d=q[3*N+l]; double g12=.5*(a+b-q[4*N+l]),g13=.5*(a+c-q[5*N+l]),g14=.5*(a+d-q[6*N+l]),g23=.5*(b+c-q[7*N+l]),g24=.5*(b+d-q[8*N+l]),g34=.5*(c+d-q[9*N+l]);
  double s0=a*b-g12*g12,s1=a*g23-g12*g13,s2=a*g24-g12*g14,s3=g12*g23-b*g13,s4=g12*g24-b*g14,s5=g13*g24-g23*g14; double c5=c*d-g34*g34,c4=g23*d-g34*g24,c3=g23*g34-c*g24,c2=g13*d-g34*g14,c1=g13*g34-c*g14;
  double D=s0*c5-s1*c4+s2*c3+s3*c2-s4*c1+s5*s5;
  double i11=b*c5-g23*c4+g24*c3,i12=-g12*c5+g13*c4-g14*c3,i22=a*c5-g13*c2+g14*c1,i13=g24*s5-g34*s4+d*s3,i23=-g14*s5+g34*s2-d*s1,i33=g14*s4-g24*s2+d*s0,i14=-g23*s5+c*s4-g34*s3,i24=g13*s5-c*s2+g34*s1,i34=-g13*s4+g23*s2-g34*s0,i44=g13*s3-g23*s1+c*s0;
  double i01=-(i11+i12+i13+i14),i02=-(i12+i22+i23+i24),i03=-(i13+i23+i33+i34),i04=-(i14+i24+i34+i44),i00=-(i01+i02+i03+i04);
  double r0=1/std::sqrt(i00>1e-300?i00:1e-300),r1=1/std::sqrt(i11>1e-300?i11:1e-300),r2=1/std::sqrt(i22>1e-300?i22:1e-300),r3=1/std::sqrt(i33>1e-300?i33:1e-300),r4=1/std::sqrt(i44>1e-300?i44:1e-300);
  double e4=q[4*N+l],e5=q[5*N+l],e6=q[6*N+l],e7=q[7*N+l],e8=q[8*N+l],e9=q[9*N+l];
  auto cl=[](double x){ x=x>1?1:x; return x<-1?-1:x; }; auto ar=[](double a,double b,double c){ double s=a+b-c; double t=a*b-.25*s*s; return .5*std::sqrt(t>0?t:0); };
  double f=ar(e7,e8,e9)*(PI/3-std::acos(cl(-i01*r0*r1)))+ar(e5,e6,e9)*(PI/2-std::acos(cl(-i02*r0*r2)))+ar(e4,e6,e8)*(PI/2-std::acos(cl(-i03*r0*r3)))+ar(e4,e5,e7)*(PI/3-std::acos(cl(-i04*r0*r4)))+ar(c,d,e9)*(PI/3-std::acos(cl(-i12*r1*r2)))+ar(b,d,e8)*(PI/2-std::acos(cl(-i13*r1*r3)))+ar(b,c,e7)*(PI/2-std::acos(cl(-i14*r1*r4)))+ar(a,d,e6)*(PI/3-std::acos(cl(-i23*r2*r3)))+ar(a,c,e5)*(PI/2-std::acos(cl(-i24*r2*r4)))+ar(a,b,e4)*(PI/3-std::acos(cl(-i34*r3*r4)));
  bool ok=(D>0)&(s0>0)&(i00>0)&(i11>0)&(i22>0)&(i33>0)&(i44>0); V[l]=ok?std::sqrt(D>0?D:0)/24:-1; F[l]=ok?f:0; } }
