// unbiased estimate of Z_0 = int_C exp(-V) dq on the periodic 4^4 lattice by annealed importance sampling.
// path: 1_C exp( -V - beta sum (log q_e - c_e)^2 ) dq ;  beta from B0 to 0.   E[w] = Z_0 for every choice of the schedule.
#include "reg.h"
#include <thread>
#include <atomic>
#include <ctime>
static double cS=1.247,cL=1.42; static double B0=600;
struct Lat{ std::vector<double> q,x,V; double sV,Phi,sx; };
static double detS(const Lat&L,int s,int pos,double val){ double q[10]; for(int k=0;k<10;k++) q[k]=L.q[SE[s][k]]; if(pos>=0) q[pos]=val; return detfat(q); }
int main(int argc,char**argv){ init_tables("."); int runs=atoi(argv[1]); long K=atol(argv[2]); uint64_t seed=strtoull(argv[3],0,10); int NT=atoi(argv[4]); if(argc>6){ cS=atof(argv[5]); cL=atof(argv[6]); }
  const int n=NE; std::vector<double> beta(K+1); // schedule: geometric from B0 to b1, then linear in u with density ~ to 0
  double b1=1.2; long K1=long(K*.6); for(long k=0;k<=K1;k++) beta[k]=B0*std::pow(b1/B0,double(k)/K1); for(long k=K1+1;k<=K;k++) beta[k]=b1*(1-double(k-K1)/(K-K1)); beta[K]=0;
  std::atomic<int> nx(0); std::vector<std::thread> th; std::vector<double> W(runs,-1e300); for(int t=0;t<NT;t++) th.emplace_back([&]{ int r; while((r=nx++)<runs){ Rng R(seed+1000003ull*r); Lat L; L.q.resize(n); L.x.resize(n); L.V.resize(NS); std::vector<double> c(n); for(int e=0;e<n;e++) c[e]=SHORTE[e]?cS:cL; double sd=1/std::sqrt(2*B0); L.Phi=0; L.sx=0; for(int e=0;e<n;e++){ double z=sd*R.n(); L.x[e]=c[e]+z; L.q[e]=std::exp(L.x[e]); L.Phi+=z*z; L.sx+=L.x[e]; } L.sV=0; bool ok=true; for(int s=0;s<NS;s++){ double d=detS(L,s,-1,0); if(d<0){ ok=false; break; } L.V[s]=std::sqrt(d)/24; L.sV+=L.V[s]; } if(!ok){ printf("run %d: start outside, weight 0\n",r); continue; }
      double lw=-L.sV+L.sx+.5*n*std::log(M_PI/B0); double nv[24]; for(long k=0;k<K;k++){ lw+=(beta[k]-beta[k+1])*L.Phi; double b=beta[k+1]; double step=std::min(.42,2.1/std::sqrt(2*b+18)); 
        for(int e=0;e<n;e++){ double g=step*(2*R.u()-1); double x2=L.x[e]+g,q2=std::exp(x2); double dP=(x2-c[e])*(x2-c[e])-(L.x[e]-c[e])*(L.x[e]-c[e]); double lim=std::log(R.u())-g+b*dP; const auto&I=INC[e]; const auto&P=INCP[e]; double dV=0; bool good=true; int m=I.size(); for(int i=0;i<m;i++){ double d=detS(L,I[i],P[i],q2); if(d<0){ good=false; break; } nv[i]=std::sqrt(d)/24; dV+=nv[i]-L.V[I[i]]; } if(!good||-dV<lim) continue; for(int i=0;i<m;i++) L.V[I[i]]=nv[i]; L.sV+=dV; L.Phi+=dP; L.sx+=g; L.x[e]=x2; L.q[e]=q2; }
        { // scale move
          double g=.05*(2*R.u()-1),s=std::exp(g); double P1=0,P2=0; for(int e=0;e<n;e++){ double a=L.x[e]-c[e]; P1+=a; } P2=L.Phi+2*g*P1+n*g*g; double nV=L.sV*s*s; if(std::log(R.u())<n*g-(nV-L.sV)-b*(P2-L.Phi)){ for(int e=0;e<n;e++){ L.x[e]+=g; L.q[e]=std::exp(L.x[e]); } for(double&v:L.V) v*=s*s; L.sV=nV; L.Phi=P2; L.sx+=n*g; } }
        if(k%512==0){ L.Phi=0; L.sx=0; for(int e=0;e<n;e++){ L.Phi+=(L.x[e]-c[e])*(L.x[e]-c[e]); L.sx+=L.x[e]; } L.sV=0; for(int s=0;s<NS;s++){ L.V[s]=std::sqrt(detS(L,s,-1,0))/24; L.sV+=L.V[s]; } }
        if(r==0&&k%(K/12)==0){ printf("  k %ld beta %.3f lw %.2f V %.1f Phi/n %.4f\n",k,b,lw,L.sV,L.Phi/n); fflush(stdout); } }
      W[r]=lw; double SR=0,mS=0,mL=0; for(int s=0;s<NS;s++){ double q[10]; for(int k=0;k<10;k++) q[k]=L.q[SE[s][k]]; SR+=Fsig(q); } for(int e=0;e<n;e++) (SHORTE[e]?mS:mL)+=L.x[e]; printf("run %d log w %.3f | final V %.1f S_R %.1f T %.3f mean x short %.4f long %.4f Phi/n %.4f\n",r,lw,L.sV,SR,SR/std::sqrt(L.sV),mS/1280,mL/2560,L.Phi/n); fflush(stdout); } }); for(auto&t:th) t.join();
  double mx=-1e300,mn=1e300; for(double w:W){ mx=std::max(mx,w); mn=std::min(mn,w); } printf("runs %d K %ld: log w min %.2f max %.2f\n",runs,K,mn,mx); }
