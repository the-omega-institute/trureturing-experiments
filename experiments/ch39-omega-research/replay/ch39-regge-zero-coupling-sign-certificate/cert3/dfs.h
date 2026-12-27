// adaptive subdivision of the cone (q_PQ = 1 , q_PR <= 1)
#pragma once
#include "leaf.h"
static inline Box root(){ Box B; for(int k=0;k<10;k++){ B.lo[k]=1./16; B.hi[k]=16; } B.lo[5]=B.hi[5]=1; B.hi[6]=1; return B; } // Hadamard : D <= q_e Q^3 , so q_e >= Q/16 on the cone
static const double CW[10]={1,.75,1,1,1,0,1,1,1,1};
static inline int splitdim(const Box&B){ int b=-1; double m=-1; for(int k:E9){ double u=CW[k]*std::log(B.hi[k]/B.lo[k]); if(u>m){ m=u; b=k; } } return b; }
static inline void halves(const Box&B,int k,Box&a,Box&b){ double mid=std::sqrt(B.lo[k]*B.hi[k]); a=B; b=B; a.hi[k]=mid; b.lo[k]=mid; }
static inline double width(const Box&B){ double m=0; for(int k:E9) m=std::max(m,CW[k]*std::log(B.hi[k]/B.lo[k])); return m; }
