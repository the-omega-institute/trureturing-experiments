// Exact finite block-Toeplitz square, with noncommuting 11x11 endpoint products.
// Binary stdin: int64 count, N; for each block int64 carrier, real[11][11][N],
// imag[11][11][N]. stdout: one JSON receipt per block. No floating arithmetic.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
using Z=std::int64_t; using Big=__int128_t;
struct C { Z r=0,i=0; C operator+(C b)const{return {r+b.r,i+b.i};}
 C operator-(C b)const{return {r-b.r,i-b.i};}
 C operator*(C b)const{return {r*b.r-i*b.i,r*b.i+i*b.r};}
 C conj()const{return {r,-i};} };
using Mat=std::array<std::array<C,11>,11>;
Z ab(Z x){return x<0?-x:x;}
Mat adj(const Mat& a){Mat b;for(int s=0;s<11;s++)for(int t=0;t<11;t++)b[s][t]=a[t][s].conj();return b;}
Mat mul(const Mat& a,const Mat& b){Mat c{};for(int s=0;s<11;s++)for(int t=0;t<11;t++)for(int k=0;k<11;k++)c[s][t]=c[s][t]+a[s][k]*b[k][t];return c;}
std::string dec(Z a){if(a==0)return "0";bool neg=a<0;if(neg)a=-a;std::string s;while(a){s.push_back('0'+a%10);a/=10;}if(neg)s.push_back('-');std::reverse(s.begin(),s.end());return s;}
Z rootup(Z a){Z l=0,u=1;while(u*u<a)u*=2;while(l<u){Z d=(l+u)/2;if(d*d>=a)u=d;else l=d+1;}return u;}
void read(void* p,std::size_t n){std::cin.read(static_cast<char*>(p),n);if(!std::cin){std::cerr<<"truncated input\n";std::exit(2);}}
int main(){std::ios::sync_with_stdio(false);std::int64_t count,nn;read(&count,8);read(&nn,8);if(count<1||count>64||nn!=512)return 2;int n=nn;
for(int block=0;block<count;block++){
 std::int64_t carrier;read(&carrier,8);if(carrier<833||ab(carrier)>848)return 2;
 std::vector<std::int64_t> r(121*n),im(121*n);read(r.data(),r.size()*8);read(im.data(),im.size()*8);
 std::vector<Mat> q(n);Z maxq=0;
 for(int s=0;s<11;s++)for(int t=0;t<11;t++)for(int d=0;d<n;d++){
   int at=(11*s+t)*n+d;q[d][s][t]={r[at],im[at]};maxq=std::max({maxq,ab(r[at]),ab(im[at])});}
 // Before multiplication, actual maxq bounds signed-64 ordered products,
 // recurrences and chord numerators; row accumulators use signed 128 bits.
 if(maxq>=Z(2)*(1<<20)||Big(512)*n*11*maxq*maxq>=(Big(1)<<62))return 3;
 std::vector<bool> active(n,false);for(int d=0;d<n;d++)for(int s=0;s<11;s++)for(int t=0;t<11;t++)if(q[d][s][t].r||q[d][s][t].i)active[d]=true;
 std::vector<Mat> qa(n);for(int d=0;d<n;d++)qa[d]=adj(q[d]);
 auto at=[&](int d)->const Mat&{return d>=0?q[d]:qa[-d];};
 std::vector<Big> rows(11*n,0);Big largest=0;
 const int checks[5][2]={{0,0},{0,511},{1,7},{173,410},{511,511}};
 std::array<Mat,5> saved{};
 for(int lag=0;lag<n;lag++){
   Mat b{};
   for(int k=0;k<n;k++){if(!active[k]||!active[std::abs(lag-k)])continue;Mat v=mul(q[k],at(lag-k));for(int s=0;s<11;s++)for(int t=0;t<11;t++)b[s][t]=b[s][t]+v[s][t];}
   for(int i=0;i+lag<n;i++){
     int j=i+lag;
     for(int z=0;z<5;z++)if(i==checks[z][0]&&j==checks[z][1])saved[z]=b;
     for(int s=0;s<11;s++)for(int t=0;t<11;t++){
       C v=b[s][t];Z x=std::max(ab(v.r),ab(v.i)),y=std::min(ab(v.r),ab(v.i));
       // Convex chords at y/x=0,5/12,3/4,1 with rational sqrt endpoints
       // 1,13/12,5/4,99/70 bound twice the full complex modulus.
       Z upper;
       if(12*y<=5*x)upper=2*x+(2*y+4)/5;
       else if(4*y<=3*x)upper=(7*x+4*y+3)/4;
       else upper=(53*x+46*y+34)/35;
       rows[11*i+s]+=upper;if(i!=j)rows[11*j+t]+=upper;
     }
     if(i+1+lag<n){
       // (Q^2)_(i+1,j+1)-(Q^2)_ij = q_(-i-1)q_(j+1)
       //                              -q_(n-1-i)q_(-(n-1-j)).
       Mat a{},z{};if(active[i+1]&&active[j+1])a=mul(qa[i+1],q[j+1]);if(active[n-1-i]&&active[n-1-j])z=mul(q[n-1-i],qa[n-1-j]);
       for(int s=0;s<11;s++)for(int t=0;t<11;t++)b[s][t]=b[s][t]+a[s][t]-z[s][t];
     }
   }
 }
 for(Big x:rows)largest=std::max(largest,x);
 if(largest>=(Big(1)<<61))return 3; Z rt=rootup(Z((largest+1)/2));
 if(2*rt*rt<largest)return 4;
 std::cout<<"{\"carrier\":"<<carrier<<",\"twice_square_row_upper\":\""<<dec(Z(largest))<<"\",\"candidate_norm_root\":\""<<dec(rt)<<"\",\"max_coefficient_component\":\""<<dec(maxq)<<"\",\"square_entries\":[";
 for(int z=0;z<5;z++){if(z)std::cout<<',';std::cout<<"[";for(int s=0;s<11;s++)for(int t=0;t<11;t++){if(s||t)std::cout<<',';std::cout<<"[\""<<dec(saved[z][s][t].r)<<"\",\""<<dec(saved[z][s][t].i)<<"\"]";}std::cout<<"]";}
 std::cout<<"]}\n";
}
char extra;if(std::cin.get(extra)){std::cerr<<"unexpected trailing bytes\n";return 2;}
return 0;}
