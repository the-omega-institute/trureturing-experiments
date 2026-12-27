# Replay of the fixed 7884 tight-frame coefficient box and its denominator bounds.
# The source, prerequisites and scope are recorded in four-cycle-coefficient-box.md.
from ast import literal_eval
from collections import Counter
from pathlib import Path
from subprocess import run
import sys,tempfile

gpbin = sys.argv[1] if len(sys.argv)>1 else 'gp'
def gp(code, prefix=""):
    proc=run([gpbin,'-fq'],input=code,text=True,capture_output=True,check=True)
    if any('Warning:' not in r for r in proc.stderr.splitlines()):
        raise SystemExit(proc.stderr)
    return [literal_eval(row) for row in proc.stdout.splitlines() if row.startswith(prefix)]

gp_source=r'''default(parisizemax,600000000);
V=[4,24,25,88;32,-12,14,2;10,30,29,-4]; G=V~*matdiagonal([1,7,7])*V/7884;
setup(j)={my(kl=setminus([1,2,3,4],[1,j]));a=G[1,kl[1]];b=G[1,kl[2]];c=G[j,kl[1]];d=G[j,kl[2]];A=a*c+b*d;B=a*b+c*d;C=a*d+b*c;N=a^2+b^2+c^2+d^2;F=(1-x^2)*(1-y^2)-N+2*(A*x+B*y-C*x*y)+(a*d-b*c)^2;g=25/27-(x^2+y^2+N)/3-2*(A*x+B*y);D1=1-x^2-a^2-c^2+2*a*c*x;D2=1-x^2-b^2-d^2+2*b*d*x;h=D1*D2;aa=polcoef(h,3)/2;bb=(polcoef(h,2)-aa^2)/2;q=x^2+aa*x+bb;ll=polcoef(h-q^2,1);mm=polcoef(h-q^2,0);ee=ellinit([0,aa^2-4*bb,0,2*aa*ll-4*mm,ll^2]);};
pt(X,Y)={my(w=(1-X^2)*Y-(B-C*X),t=2*(w+subst(q,x,X)),u=2*t*X+aa*t+ll);[t,u]};
xy(P)={my(t=P[1],u=P[2],X=(u-aa*t-ll)/(2*t),w=t/2-subst(q,x,X));[X,(w+B-C*X)/(1-X^2)]};
ffpt(E,p,P)={if(#P==1 || denominator(P[1])%p==0,return([0]));[Mod(P[1],p),Mod(P[2],p)]};
prep(j)={setup(j);gens=[[[-69454912849/331237083024, 0], [-209019987715/993711249072, 1984960189135/1101715240455513], [-68853290065/331237083024, 395677940/558962577603], [250153616405/110412361008, 26628070782775/5030663198427], [377287605695/331237083024, 1399221747385/558962577603]], [[-268075129/82809270756, 0], [-9518693107/20702317689, 2963309449793/4533807573891], [2689162630/6900772563, 2568369520255/3353775465618], [-37600459435/62106953067, 313095072514070/367238413485171], [-5253684205/62106953067, 21243633349015/367238413485171]], [[-422960356/20702317689, 0], [-144936256465/248427812268, 304502800126525/367238413485171], [59542273248115/208927790117388, 771227726578450105055/1307660339307515985774], [55278832859635/417607152422508, 1132668627190782618475/3695324049588474691686], [-6694164804957707/99653421711207204, 115008673925407867913/161601999697117478096361]]][j-1];if(!vecmin(apply(z->ellisoncurve(ee,z),gens)),error("point"));0;};

DCL=[[219, 949, 1241, 2263, 88257, 115413, 66723232857121779, 289134009047527709, 14745834461423913159, 689473406190258383, 26889462841420076937, 152373622768047102643, 4960263284553329680353161495299, 193450268097579857533773298316661, 252973427512219813698011236260249, 461304485463459660272844019062807, 1998986103674991861182324082605497, 2614058750959604741546116108022573, 1511254804419559467577273937817832034214516059, 58938937372362819235513683574895449334366126301, 333987311776722642334577540257740879561408049039, 140546696811019030484686476217058379181949993487, 609035686181082465433641396940586309788449971777, 31060819995235205737115711243969901799210948560627], [219, 38357054373219], [219, 9079364266581311294697503085620688577430691617303763107243859]];
mask(P,p,ds)={my(M=2^#ds-1,X,Y,v,s,hv,gv,dnm);if(#P==1||P[1]==0,return(M));X=(P[2]-aa*P[1]-ll)/(2*P[1]);if(X^2==1,return(M));Y=(P[1]/2-subst(q,x,X)+B-C*X)/(1-X^2);hv=subst(D1,x,X);if(hv && !issquare(219*hv),return(0));gv=subst(subst(g,x,X),y,Y);s=0;for(k=1,#ds,if(!gv || (ds[k]%p!=0 && issquare(ds[k]*gv)),s+=2^(k-1)));s};
sample(j)={prep(j);my(ds=DCL[j-1]);forprime(p=11,850,if(valuation(ee.disc,p),next);my(ep=ellinit(ee,p),gr=ellgroup(ep,,1));if(#gr[2]!=1,next);my(n=gr[1],U=gr[3][1],v=[0],ar=vector(n),ids=vector(5),targets=apply(z->ffpt(ep,p,z),gens));for(i=1,n,ar[i]=mask(v,p,ds);for(k=1,5,if(targets[k]==v,ids[k]=i));v=elladd(ep,v,U));if(!vecmin(ids),error("generator"));print([j,p,n,ids-vector(5,i,1),ar]))};
for(j=2,4,sample(j));
'''
cpp_source=r'''#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
struct Test { int n; array<int,5> g; vector<uint32_t> masks; };
int main(int argc,char**argv){
  const int B=argc>1?stoi(argv[1]):20;
  array<vector<Test>,5> tests;
  int j,p,n;
  while(cin>>j>>p>>n){Test t;t.n=n;for(auto&v:t.g)cin>>v;t.masks.resize(n);for(auto&v:t.masks)cin>>v;tests[j].push_back(t);}
  for(j=2;j<=4;j++){
    if(tests[j].size()<20)return 2;
    auto base=tests[j];
    stable_sort(base.begin(),base.end(),[](const auto &a,const auto &b){auto f=[](auto const&t){return (double)count(t.masks.begin(),t.masks.end(),0u)/t.n;};return f(a)>f(b);});
    for(int t=0;t<2;t++)for(int a=-B;a<=B;a++)for(int b=-B;b<=B;b++) {
      vector<int> initial;for(auto const&f:base)initial.push_back(f.n*4*B+t*f.g[0]+a*f.g[1]+b*f.g[2]);
      for(int c=-B;c<=B;c++)for(int d=-B;d<=B;d++){
        uint32_t mask=0xffffffffu;
        for(size_t i=0;i<base.size()&&mask;i++){const auto &f=base[i];const int at=(initial[i]+c*f.g[3]+d*f.g[4])%f.n;mask &= f.masks[at];}
        if(mask)cout<<j<<' '<<t<<' '<<a<<' '<<b<<' '<<c<<' '<<d<<' '<<mask<<'\n';
      }
    }
  }
}
'''
rows=gp(gp_source)
assert Counter(row[0] for row in rows)=={2:60,3:65,4:63}
data=''.join(' '.join(map(str,r[:3]+r[3]+r[4]))+'\n' for r in rows)
with tempfile.TemporaryDirectory() as tmp:
    path=Path(tmp);src=path/'box.cpp';src.write_text(cpp_source)
    run(['c++','-O3','-std=c++17',str(src),'-o',str(path/'box')],check=True)
    out=run([str(path/'box'),'24'],input=data,text=True,capture_output=True,check=True).stdout
survivors=[list(map(int,row.split())) for row in out.splitlines()]
assert Counter(row[0] for row in survivors)=={2:8,3:8,4:8}
code=gp_source.split('mask(P,p,ds)')[0]+'sqfreeq(u)=core(numerator(u)*denominator(u));\n'
for row in survivors:
    j=row[0];coeffs=row[1:6]
    code+=f'prep({j});P=fold((z,u)->elladd(ee,z,u),vector(5,i,ellmul(ee,gens[i],{coeffs}[i])));if(#P==1||P==[0,-ll],print([{j},0]),X=if(P[1]==0,-mm/ll,(P[2]-aa*P[1]-ll)/(2*P[1]));if(X^2==1,print([{j},1]),Y=(P[1]/2-subst(q,x,X)+B-C*X)/(1-X^2);GG=subst(subst(g,x,X),y,Y);if(subst(subst(F,x,X),y,Y),error("anchor"));print([{j},if(abs(X)>1,2,3),{coeffs},[numerator(X),denominator(X),numerator(Y),denominator(Y)],sqfreeq(GG),sqfreeq(subst(D1,x,X))])));\n'
rows=gp(code)
assert Counter((r[0],r[1]) for r in rows)=={(j,i):c for j in (2,3,4) for i,c in enumerate((2,4,1,1))}
for r in rows:
    if r[1]==3:assert r[-2:]==[219,219];print(r)
# The determinant and local component data are for minimal integral models.
# The strict X-root separation gives k' > 1/36; the root intervals below
# are exact integer brackets, with equality allowed for an integral root.
index_run=gp_source.split('mask(P,p,ds)')[0]+'''\nck(lim,j)={prep(j);my(E=ellminimalmodel(ee,&c0),P=apply(z->ellchangepoint(z,c0),gens[2..5]),S=ellheightmatrix(E,P),h=4*x^3+E.b2*x^2+2*E.b4*x+E.b6,eb=polrootsreal(h),lo=apply(floor,eb),tp=factor(abs(E.disc))[,1],m=2*prod(i=1,#tp,elllocalred(E,tp[i])[4]),ix=if(j==2,21510,if(j==3,8300,6500)));for(i=1,3,if(subst(h,x,lo[i])*subst(h,x,lo[i]+1)>0,error("bad exact bracket")));if((lo[3]-lo[2]-1)*1296<=lo[3]+1-lo[1],error("small kprime"));if(E.disc<4*10^57||m*2*sqrt(matdet(S))/400>=lim,error("saturation bound"));if(vecmax(factor(m)[,1])>=lim,error("component prime outside cutoff"));if(ellsaturation(E,P,lim)!=P,error("sublattice"));if(elltors(E)[1]!=2,error("torsion"));print([j,m,floor(matdet(S)),floor(625/vecmax(vector(4,i,(S^-1)[i,i]))),lim]);};
ck(21510,2);ck(8300,3);ck(6500,4);
'''
index_results = gp(index_run)
assert index_results == [[2, 43008, 8256, 4199, 21510],
                         [3, 13824, 12467, 4689, 8300],
                         [4, 15360, 5794, 3377, 6500]]
print(index_results)

bounds_source = Path(__file__).with_name("four-cycle-denominator-bounds.gp").read_text()
denominator_rows = gp(gp_source.split('mask(P,p,ds)')[0] + bounds_source, '["bound",')
denominator_exponents = [(row[1], row[2], row[5]) for row in denominator_rows]
assert denominator_exponents == [(2, 1, 891), (2, 2, 890), (3, 1, 1000),
                                 (3, 2, 999), (4, 1, 714), (4, 2, 713)]
for row in denominator_rows:
    print(row)
print("PASS all three coefficient boxes, three saturation checks and six denominator bounds")
