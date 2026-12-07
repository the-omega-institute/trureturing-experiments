// Exact finite block-Toeplitz square, with noncommuting 11x11 endpoint products.
// Binary stdin: int64 count, N; for each block int64 carrier, real[11][11][N],
// imag[11][11][N]. stdout: one JSON receipt per block. No floating arithmetic.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
using Z=std::int64_t; using Big=__int128_t;
struct C { Z r=0,i=0; C operator+(C b)const{return {r+b.r,i+b.i};}
 C operator-(C b)const{return {r-b.r,i-b.i};}
 C operator*(C b)const{return {r*b.r-i*b.i,r*b.i+i*b.r};}
 C conj()const{return {r,-i};} };
constexpr int L=11;
using Mat=std::array<std::array<C,L>,L>;
Z ab(Z x){return x<0?-x:x;}
Mat adj(Mat a){Mat b;for(int s=0;s<L;s++)for(int t=0;t<L;t++)b[s][t]=a[t][s].conj();return b;}
Mat mul(Mat a,Mat b){Mat c{};for(int s=0;s<L;s++)for(int t=0;t<L;t++)for(int k=0;k<L;k++)c[s][t]=c[s][t]+a[s][k]*b[k][t];return c;}
std::string dec(Big a){if(a==0)return "0";bool neg=a<0;if(neg)a=-a;std::string s;while(a){s.push_back('0'+a%10);a/=10;}if(neg)s.push_back('-');std::reverse(s.begin(),s.end());return s;}
Z rootup(Z a){Z l=0,u=1;while(u*u<a)u*=2;while(l<u){Z d=(l+u)/2;if(d*d>=a)u=d;else l=d+1;}return u;}
void read(void* p,std::size_t n){std::cin.read(static_cast<char*>(p),n);if(!std::cin){std::cerr<<"truncated input\n";std::exit(2);}}
int main(int argc,char** argv){if(argc!=2)return 2; std::ios::sync_with_stdio(false);std::int64_t count,nn;read(&count,8);read(&nn,8);if(count<1||count>1||nn!=512)return 2;int n=nn;
for(int block=0;block<count;block++){
 std::int64_t carrier;read(&carrier,8);if(carrier<1137||carrier>1152)return 2;
 std::vector<std::int64_t> r(L*L*n),im(L*L*n);read(r.data(),r.size()*8);read(im.data(),im.size()*8);
 std::vector<Mat> q(n);Z maxq=0;
 for(int s=0;s<L;s++)for(int t=0;t<L;t++)for(int d=0;d<n;d++){
   int at=(L*s+t)*n+d;q[d][s][t]={r[at],im[at]};maxq=std::max({maxq,ab(r[at]),ab(im[at])});}
 // Check before multiplication that ordered sector products, running sums,
 // endpoint updates and rational-chord numerators fit in signed 64 bits.
 if(maxq>=Z(2)*(1<<20)||Big(512)*n*L*maxq*maxq>=(Big(1)<<62))return 3;
 auto at=[&](int d)->Mat{return d>=0?q[d]:adj(q[-d]);};
 const int dim=L*n; const Z scale=4096; const Z divisor=Z(1)<<28;
 std::vector<std::int32_t> rr(dim*dim),ii(dim*dim);
 std::vector<Big> rows(L*n,0);Big largest=0;
 std::vector<Z> residue_rows(dim,0);Z residue_max=0;
 const int checks[5][2]={{0,0},{0,511},{1,7},{173,410},{511,511}};
 std::array<Mat,5> saved{};
 for(int lag=0;lag<n;lag++){
   Mat b{};
   for(int k=0;k<n;k++){Mat v=mul(q[k],at(lag-k));for(int s=0;s<L;s++)for(int t=0;t<L;t++)b[s][t]=b[s][t]+v[s][t];}
   for(int i=0;i+lag<n;i++){
     int j=i+lag;
     for(int z=0;z<5;z++)if(i==checks[z][0]&&j==checks[z][1])saved[z]=b;
     for(int s=0;s<L;s++)for(int t=0;t<L;t++){
       C v=b[s][t];
       // Q has denominator 2^20; Q^2 / 2^28 rounds to denominator 4096.
       Z vr=v.r/divisor,vi=v.i/divisor;
       if(ab(vr)>=(Z(1)<<30)||ab(vi)>=(Z(1)<<30))return 5;
       rr[(L*i+s)*dim+L*j+t]=vr; ii[(L*i+s)*dim+L*j+t]=vi;
       rr[(L*j+t)*dim+L*i+s]=vr; ii[(L*j+t)*dim+L*i+s]=-vi;
       Z x=std::max(ab(v.r),ab(v.i)),y=std::min(ab(v.r),ab(v.i));
       // Convex chords at y/x=0,5/12,3/4,1 with rational sqrt endpoints
       // 1,13/12,5/4,99/70 bound twice the full complex modulus.
       Z upper;
       if(12*y<=5*x)upper=2*x+(2*y+4)/5;
       else if(4*y<=3*x)upper=(7*x+4*y+3)/4;
       else upper=(53*x+46*y+34)/35;
       rows[L*i+s]+=upper;if(i!=j)rows[L*j+t]+=upper;
       Z er=v.r-divisor*vr,ei=v.i-divisor*vi;
       if(ab(er)>=divisor||ab(ei)>=divisor)return 9;
       if(i==j&&s==t&&ei!=0)return 10;
       Z rx=std::max(ab(er),ab(ei)),ry=std::min(ab(er),ab(ei)),ru;
       if(12*ry<=5*rx)ru=2*rx+(2*ry+4)/5;
       else if(4*ry<=3*rx)ru=(7*rx+4*ry+3)/4;
       else ru=(53*rx+46*ry+34)/35;
       residue_rows[L*i+s]+=ru;if(i!=j)residue_rows[L*j+t]+=ru;
     }
     if(i+1+lag<n){
       // (Q^2)_(i+1,j+1)-(Q^2)_ij = q_(-i-1)q_(j+1)
       //                              -q_(n-1-i)q_(-(n-1-j)).
       Mat a=mul(adj(q[i+1]),q[j+1]);Mat z=mul(q[n-1-i],adj(q[n-1-j]));
       for(int s=0;s<L;s++)for(int t=0;t<L;t++)b[s][t]=b[s][t]+a[s][t]-z[s][t];
     }
   }
 }
 for(Z v:residue_rows)residue_max=std::max(residue_max,v);
 Z maxr=0;
 for(int i=0;i<dim;i++)for(int j=0;j<dim;j++){
   if(rr[i*dim+j]!=rr[j*dim+i]||ii[i*dim+j]!=-ii[j*dim+i])return 6;
   maxr=std::max({maxr,ab(rr[i*dim+j]),ab(ii[i*dim+j])});
 }
 if(Big(8)*dim*dim*maxr*maxr>=(Big(1)<<61))return 7;
 std::ofstream output(argv[1],std::ios::binary);if(!output)return 8;
 output.write(reinterpret_cast<const char*>(rr.data()),rr.size()*sizeof(std::int32_t));
 output.write(reinterpret_cast<const char*>(ii.data()),ii.size()*sizeof(std::int32_t));output.close();if(!output)return 8;
 // Positive integer diagonal weights, computed before the fourth-power pass.
 // All original unweighted rows and products are retained independently.
 std::vector<Z> weights(dim,1);Z maxw=1;
 for(int i=0;i<dim;i++){
   Z diag=0;for(int k=0;k<dim;k++){
     Z re=rr[i*dim+k],im=ii[i*dim+k];diag+=re*re+im*im;
   }
   weights[i]=std::max<Z>(1,rootup(diag));maxw=std::max(maxw,weights[i]);
 }
 // Each chord is at most 6*dim*maxr^2. Guard the entire weighted row sum.
 if(Big(6)*dim*dim*maxr*maxr*maxw>=(Big(1)<<126))return 12;
 std::vector<Big> weighted(dim,0);
 const int finalchecks[5][2]={{0,0},{0,5631},{511,1001},{2000,1408},{5631,5631}};
 std::array<C,5> finalsaved{};
 std::vector<Z> finalrows(dim,0);Z finalmax=0;
 for(int i=0;i<dim;i++){
   for(int j=i;j<dim;j++){
     const std::int32_t *ar=&rr[i*dim],*ai=&ii[i*dim],*br=&rr[j*dim],*bi=&ii[j*dim];
     Z re=0,im=0;
     for(int k=0;k<dim;k++){
       re+=Z(ar[k])*br[k]+Z(ai[k])*bi[k];
       im+=Z(ai[k])*br[k]-Z(ar[k])*bi[k];
     }
     for(int z=0;z<5;z++)if(i==std::min(finalchecks[z][0],finalchecks[z][1])&&j==std::max(finalchecks[z][0],finalchecks[z][1]))finalsaved[z]={re,im};
     Z x=std::max(ab(re),ab(im)),y=std::min(ab(re),ab(im)),up;
     if(12*y<=5*x)up=2*x+(2*y+4)/5;
     else if(4*y<=3*x)up=(7*x+4*y+3)/4;
     else up=(53*x+46*y+34)/35;
     finalrows[i]+=up;if(i!=j)finalrows[j]+=up;
     weighted[i]+=Big(up)*weights[j];if(i!=j)weighted[j]+=Big(up)*weights[i];
   }
 }
 for(Z v:finalrows)finalmax=std::max(finalmax,v);
 if(finalmax<=0||Big(finalmax)>=(Big(1)<<61))return 11;
 Z rt=rootup((finalmax+1)/2);
 std::cout<<"{\"weights\":[";
 for(int i=0;i<dim;i++){if(i)std::cout<<',';std::cout<<weights[i];}
 std::cout<<"],\"weighted_row_numerators\":[";
 for(int i=0;i<dim;i++){if(i)std::cout<<',';std::cout<<"\""<<dec(weighted[i])<<"\"";}
 std::cout<<"],\"fourth_rows\":[";
 for(int i=0;i<dim;i++){if(i)std::cout<<',';std::cout<<finalrows[i];}
 std::cout<<"],\"residue_rows\":[";
 for(int i=0;i<dim;i++){if(i)std::cout<<',';std::cout<<residue_rows[i];}
 std::cout<<"],\"carrier\":"<<carrier<<",\"twice_rounded_fourth_row_upper\":\""<<dec(finalmax)<<"\",\"rounded_square_norm_root\":\""<<dec(rt)<<"\",\"dimension\":"<<dim<<",\"rounded_square_denominator\":"<<scale<<",\"max_rounded_square_component\":\""<<dec(maxr)<<"\",\"twice_residue_row_upper\":\""<<dec(residue_max)<<"\",\"square_entries\":[";
 for(int z=0;z<5;z++){if(z)std::cout<<',';std::cout<<"[\""<<dec(finalsaved[z].r)<<"\",\""<<dec(finalsaved[z].i)<<"\"]";}
 std::cout<<"]}\n";
}
char extra;if(std::cin.get(extra))return 2;
return 0;}
