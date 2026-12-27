// fast local functions of the periodic 4^4 Regge lattice (floating point exploration only)
#pragma once
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <cstring>
static const int NE = 3840, NS = 6144;
static const int PI_[10] = {0,0,0,0,1,1,1,2,2,3};
static const int PJ_[10] = {1,2,3,4,2,3,4,3,4,4};
static int PIDX[5][5];
static int32_t SE[NS][10];
static int32_t VAL[10];
static std::vector<int> INC[NE];      // simplices containing the edge
static std::vector<int> INCP[NE];     // position inside the simplex
static bool SHORTE[NE];
static double DEF[10];                // 2 pi / n
static int HA[10], HB[10], HC[10];    // pair indices of the three edges of the hinge opposite pair k
struct Rng { uint64_t s[4];
  static uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
  explicit Rng(uint64_t seed){ for(int i=0;i<4;i++){ seed+=0x9e3779b97f4a7c15ULL; uint64_t z=seed; z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL; z=(z^(z>>27))*0x94d049bb133111ebULL; s[i]=z^(z>>31);} }
  uint64_t next(){ uint64_t r=rotl(s[0]+s[3],23)+s[0], t=s[1]<<17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rotl(s[3],45); return r; }
  double u(){ return (next()>>11)*0x1.0p-53 + 0x1.0p-54; }
  double n(){ double a=u(), b=u(); return std::sqrt(-2*std::log(a))*std::cos(2*M_PI*b); }
};
static void init_tables(const char* dir){
  std::string d(dir); FILE*f=fopen((d+"/simp.i32").c_str(),"rb"); if(!f||fread(SE,4,NS*10,f)!=(size_t)NS*10){fprintf(stderr,"simp\n");exit(2);} fclose(f);
  f=fopen((d+"/val.i32").c_str(),"rb"); if(!f||fread(VAL,4,10,f)!=10){fprintf(stderr,"val\n");exit(2);} fclose(f);
  for(int k=0;k<10;k++){ PIDX[PI_[k]][PJ_[k]]=PIDX[PJ_[k]][PI_[k]]=k; DEF[k]=2*M_PI/VAL[k]; }
  for(int k=0;k<10;k++){ int r[3],c=0; for(int v=0;v<5;v++) if(v!=PI_[k]&&v!=PJ_[k]) r[c++]=v; HA[k]=PIDX[r[0]][r[1]]; HB[k]=PIDX[r[0]][r[2]]; HC[k]=PIDX[r[1]][r[2]]; }
  for(int s=0;s<NS;s++) for(int k=0;k<10;k++){ INC[SE[s][k]].push_back(s); INCP[SE[s][k]].push_back(k); }
  for(int e=0;e<NE;e++){ int m=e/256+1; SHORTE[e]=(m==1||m==2||m==4||m==8||m==15); }
}
// Gram matrix from ten squared lengths; order 01 02 03 04 12 13 14 23 24 34
static inline void gram(const double*q,double G[4][4]){
  G[0][0]=q[0];G[1][1]=q[1];G[2][2]=q[2];G[3][3]=q[3];
  G[0][1]=G[1][0]=.5*(q[0]+q[1]-q[4]);G[0][2]=G[2][0]=.5*(q[0]+q[2]-q[5]);G[0][3]=G[3][0]=.5*(q[0]+q[3]-q[6]);
  G[1][2]=G[2][1]=.5*(q[1]+q[2]-q[7]);G[1][3]=G[3][1]=.5*(q[1]+q[3]-q[8]);G[2][3]=G[3][2]=.5*(q[2]+q[3]-q[9]);
}
static inline double maxq(const double*q){ double m=q[0]; for(int i=1;i<10;i++) m=q[i]>m?q[i]:m; return m; }
// returns determinant if admissible, -1 otherwise
static inline double detfat(const double*q){
  double G[4][4]; gram(q,G);
  double l00=G[0][0]; if(!(l00>0)) return -1;
  double a=G[1][0]/l00,b=G[2][0]/l00,c=G[3][0]/l00;
  double g11=G[1][1]-a*G[1][0]; if(!(g11>0)) return -1;
  double g21=G[2][1]-b*G[1][0], g31=G[3][1]-c*G[1][0];
  double g22=G[2][2]-b*G[2][0], g32=G[3][2]-c*G[2][0], g33=G[3][3]-c*G[3][0];
  double d=g21/g11,e=g31/g11;
  double h22=g22-d*g21; if(!(h22>0)) return -1;
  double h32=g32-e*g21, h33=g33-e*g31;
  double k33=h33-h32*h32/h22; if(!(k33>0)) return -1;
  double det=l00*g11*h22*k33; double m=maxq(q); m*=m; m*=m;
  return det>=m/16 ? det : -1;
}
static inline double Fsig(const double*q){
  double G[4][4]; gram(q,G);
  // adjugate of the symmetric 4x4 matrix through 2x2 minors
  double s0=G[0][0]*G[1][1]-G[1][0]*G[0][1], s1=G[0][0]*G[1][2]-G[1][0]*G[0][2], s2=G[0][0]*G[1][3]-G[1][0]*G[0][3],
         s3=G[0][1]*G[1][2]-G[1][1]*G[0][2], s4=G[0][1]*G[1][3]-G[1][1]*G[0][3], s5=G[0][2]*G[1][3]-G[1][2]*G[0][3];
  double c5=G[2][2]*G[3][3]-G[3][2]*G[2][3], c4=G[2][1]*G[3][3]-G[3][1]*G[2][3], c3=G[2][1]*G[3][2]-G[3][1]*G[2][2],
         c2=G[2][0]*G[3][3]-G[3][0]*G[2][3], c1=G[2][0]*G[3][2]-G[3][0]*G[2][2], c0=G[2][0]*G[3][1]-G[3][0]*G[2][1];
  double A[5][5];
  A[1][1]= G[1][1]*c5-G[1][2]*c4+G[1][3]*c3;
  A[1][2]=-G[0][1]*c5+G[0][2]*c4-G[0][3]*c3;
  A[1][3]= G[3][1]*s5-G[3][2]*s4+G[3][3]*s3;
  A[1][4]=-G[2][1]*s5+G[2][2]*s4-G[2][3]*s3;
  A[2][2]= G[0][0]*c5-G[0][2]*c2+G[0][3]*c1;
  A[2][3]=-G[3][0]*s5+G[3][2]*s2-G[3][3]*s1;
  A[2][4]= G[2][0]*s5-G[2][2]*s2+G[2][3]*s1;
  A[3][3]= G[3][0]*s4-G[3][1]*s2+G[3][3]*s0;
  A[3][4]=-G[2][0]*s4+G[2][1]*s2-G[2][3]*s0;
  A[4][4]= G[2][0]*s3-G[2][1]*s1+G[2][2]*s0;
  A[0][1]=-(A[1][1]+A[1][2]+A[1][3]+A[1][4]);
  A[0][2]=-(A[1][2]+A[2][2]+A[2][3]+A[2][4]);
  A[0][3]=-(A[1][3]+A[2][3]+A[3][3]+A[3][4]);
  A[0][4]=-(A[1][4]+A[2][4]+A[3][4]+A[4][4]);
  A[0][0]=-(A[0][1]+A[0][2]+A[0][3]+A[0][4]);
  double F=0;
  for(int k=0;k<10;k++){
    int i=PI_[k],j=PJ_[k]; double x=q[HA[k]],y=q[HB[k]],z=q[HC[k]];
    double w=x+y-z; double ar=std::sqrt(4*x*y-w*w)*.25;
    double c=-A[i][j]/std::sqrt(A[i][i]*A[j][j]); c=c>1?1:(c<-1?-1:c);
    F+=ar*(DEF[k]-std::acos(c));
  }
  return F;
}
struct Sys {
  std::vector<double> q, v, f; double V,S;
  Sys():q(NE),v(NS),f(NS),V(0),S(0){}
  bool recompute(){ V=S=0; double t[10]; for(int s=0;s<NS;s++){ for(int k=0;k<10;k++) t[k]=q[SE[s][k]]; double d=detfat(t); if(d<0) return false; v[s]=std::sqrt(d)/24; f[s]=Fsig(t); V+=v[s]; S+=f[s]; } return true; }
  double T()const{return S/std::sqrt(V);}
};
