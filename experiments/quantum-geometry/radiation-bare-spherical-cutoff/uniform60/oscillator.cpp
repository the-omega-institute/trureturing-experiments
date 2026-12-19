#include "interval.hpp"
#include <array>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

constexpr int degree=24;
constexpr int jets=degree-1;
constexpr double eps=0x1p-42;
using C=std::complex<double>;
const I pi=constant(mpfr_const_pi);
const I euler=constant(mpfr_const_euler);

struct Phase { D p,ell,nu,z,amp,logb,T; I wr,wi; };
D primitive(I v,D ell,D nu) {
    D u=ex(2*nu*ln(v)), y=u/(1+u), gamma=(2-ell)/(2*nu), term(1), sum(1);
    assert(y.x.h<0.81 && (y.p/y.x).mag()<1 && gamma.p.mag()<1);
    for(int k=1;k<=160;++k){
        term=term*y*(k-0.5)/(gamma+k);
        sum=sum+term;
    }
    sum.x=pad(sum.x,2e-14);
    sum.p=pad(sum.p,5e-12);
    return ex((2-ell)*ln(v))/(2-ell)/sq(1+u)*sum;
}

Phase phase(int j,I charge) {
    D p(charge,1),ell=p/64,nu=1-1.5*ell,m=sq(1+3*nu*nu),z=(m-1)/(m+1);
    D amp=nu*nu*(1-z)*(1-z)*(1-z)*(1-z);
    D lambda=nu*ex(-2*nu*ln((m+1)/2));
    D sc=ln(ell/(64*lambda))/ell;
    assert(sc.x.h<-350 && sc.p.mag()<1000);
    D target=1.5*primitive(1,ell,nu);
    auto test=[&](double v) {return pad(primitive(v,ell,nu).x-target.x,1e-80);};
    double lo=1,hi=2;
    assert(test(lo).h<0 && test(hi).l>0);
    while(hi-lo>1e-10) {
        double mid=(lo+hi)/2;
        I delta=test(mid);
        if(delta.h<0) lo=mid;
        else if(delta.l>0) hi=mid;
        else {
            lo=mid-1e-10;
            hi=mid+1e-10;
            assert(test(lo).h<0 && test(hi).l>0);
            break;
        }
    }
    I v(lo,hi);
    I density=(ex((1-ell)*ln(v))/sq(1+ex(2*nu*ln(v)))).x;
    D vd(v,pad(target.p-primitive(v,ell,nu).p,1e-80)/pad(density,1e-80));
    D sa=sc+ln(vd), t=sa-3*ln(1-z);
    t.x=pad(t.x,1e-80);
    t.p=pad(t.p,1e-80);
    I angle=-2*pi*j/60;
    return {p,ell,nu,z,amp,ell*ln(vd),t,trip(angle,mpfr_cos)/60,trip(angle,mpfr_sin)/60};
}

struct Step {
    double d,w,forcing,local;
    int n;
    double q[jets],r[jets],qp[jets],rp[jets];
};

D q_at(Phase a,D t) {
    D z=a.z*ex(2*t/3);
    return a.amp*ex(2*a.ell*t)/((1-z)*(1-z)*(1-z)*(1-z));
}

void coefficients(Phase a,double time,double dt,D* q,D* r) {
    D z=a.z*ex(D(2)*time/3),inv[jets]{};
    I ee[jets]{1};
    for(int i=1;i<jets;++i) ee[i]=ee[i-1]*(I(2)*dt/3)/i;
    inv[0]=1/(1-z);
    for(int k=1;k<jets;++k) {
        D sum;
        for(int i=1;i<=k;++i) sum=sum+D(ee[i])*inv[k-i];
        inv[k]=z*inv[0]*sum;
    }
    D square[jets]{}, power[jets]{};
    for(int k=0;k<jets;++k) for(int i=0;i<=k;++i)
        square[k]=square[k]+inv[i]*inv[k-i];
    for(int k=0;k<jets;++k) for(int i=0;i<=k;++i)
        power[k]=power[k]+square[i]*square[k-i];
    D eq[jets]{a.amp*ex(2*a.ell*time)*dt*dt};
    D er[jets]{a.amp*ex((2-a.ell)*time)*dt*dt};
    for(int k=1;k<jets;++k) {
        eq[k]=eq[k-1]*2*a.ell*dt/k;
        er[k]=er[k-1]*(2-a.ell)*dt/k;
    }
    for(int k=0;k<jets;++k) {
        for(int i=0;i<=k;++i) {
            q[k]=q[k]+eq[i]*power[k-i];
            r[k]=r[k]+er[i]*power[k-i];
        }
    }
}

// Uniform local Taylor and floating arithmetic error per unit of starting norm.
double rounding(const I* bound,const I* err) {
    I coef[degree+1]{1,1+eps}, discrepancy[degree+1]{0,eps};
    for(int k=0;k<=degree-2;++k) {
        I b,e;
        for(int i=0;i<=k;++i) {
            b=b+bound[i]*coef[k-i];
            e=e+bound[i]*discrepancy[k-i]+(err[i]+eps*bound[i])*coef[k-i];
        }
        int den=(k+1)*(k+2);
        coef[k+2]=(1+eps)*b/den;
        discrepancy[k+2]=e/den;
    }
    I result;
    for(int k=0;k<=degree;++k)
        result=result+std::max(1,k)*(discrepancy[k]+eps*coef[k]);
    return result.h;
}

double tail(Phase a,double t,double dt,int h2,int s) {
    double best=INFINITY;
    for(int rho:{6,8,10,12,16}) {
        I r=-I(dt)*rho;
        I z=a.z.x*expi(I(2)*t/3)*expi(2*r/3);
        if(z.h>=1) continue;
        I d=1-z;
        I pref=a.amp.x/(d*d*d*d)*square(dt);
        I L=2*a.ell.x,S=2-a.ell.x;
        I q=pref*expi(L*t+L*r)*h2;
        I tr=pref*expi(S*t+S*r)*s;
        I base=(a.amp.p/a.amp.x).mag()+4*I((a.z.p/a.z.x).mag())*z/d;
        I absolute=-I(t)+r;
        I B=q*(1+(base+absolute/32)/32)+tr*(1+(base+absolute/64)/32);
        I K=std::max(1.0,sqrti(B).h);
        I pwr=1;
        for(int k=0;k<degree;++k) pwr=pwr/rho;
        I enclosure=K*expi(rho*K)*pwr/(1-I(1)/rho);
        best=std::min(best,enclosure.h);
    }
    return best;
}

std::vector<Step> mesh(Phase a,int hmax,int smax,double endpoint) {
    const int h2=hmax*hmax;
    std::vector<Step> steps;
    for(double t=0;t>endpoint;) {
        I w=sqrti(q_at(a,t).x*(h2+smax*expi(2*a.nu.x*t)));
        // A dyadic scale makes all nodes, including endpoint, exact.
        double size=1;
        while(size*w.h>1.55) size/=2;
        const double remaining=t-endpoint;
        if(remaining>size && remaining<1.5*size) size*=0.5;
        size=std::min(size,remaining);
        double truncation;
        while((truncation=tail(a,t,-size,h2,smax))>1e-11) size/=2;
        const double dt=-size;
        assert(t+dt<t && t+dt>=endpoint && size>=0x1p-36);
        D q[jets]{},r[jets]{};
        coefficients(a,t,dt,q,r);
        I bound[jets],error[jets];
        Step step{};
        step.d=dt;
        step.w=w.h;
        step.forcing=(I(size)*I(w.h)*(2-I(t+dt)/32)/32).h;
        for(int i=0;i<jets;++i) {
            q[i].p=q[i].p/32; r[i].p=r[i].p/32;
            auto mid=[](I x) {return x.mag()>1e-19 ? x.mid() : 0;};
            step.q[i]=mid(q[i].x); step.r[i]=mid(r[i].x);
            step.qp[i]=mid(q[i].p); step.rp[i]=mid(r[i].p);
            if(step.q[i]||step.r[i]||step.qp[i]||step.rp[i]) step.n=i+1;
            bound[i]=I(h2)*(I(q[i].x.mag())+q[i].p.mag())+
                     I(smax)*(I(r[i].x.mag())+r[i].p.mag());
            error[i]=I(h2)*(I((q[i].x-step.q[i]).mag())+(q[i].p-step.qp[i]).mag())+
                     I(smax)*(I((r[i].x-step.r[i]).mag())+(r[i].p-step.rp[i]).mag());
        }
        step.local=((I(rounding(bound,error))+truncation+1e-260)*(I(w.h)+1/I(size))).h;
        steps.push_back(step);
        t+=dt;
    }
    return steps;
}

struct Mode { int h,s,mu; };
struct State { C u,v,pu,pv; double error,tangent_error; };
I norm2(C z,double e) {
    return square(pad(z.real(),e))+square(pad(z.imag(),e));
}
I inner(C a,double ea,C b,double eb) {
    return pad(a.real(),ea)*pad(b.real(),eb)+pad(a.imag(),ea)*pad(b.imag(),eb);
}
double l1(C z) {return up(std::abs(z.real())+std::abs(z.imag()));}

State propagate(Phase a,Mode m,const std::vector<Step>& steps) {
    D w=a.nu*sq(D(m.h*m.h+m.s));
    I u=1/sqrti(2*w.x),v=-w.x*u,pu=-w.p/w.x*u/64,pv=w.p/w.x*v/64;
    double e=(I((v-v.mid()).mag())+w.x*(u-u.mid()).mag()).h;
    double ep=(I((pv-pv.mid()).mag())+w.x*(pu-pu.mid()).mag()).h;
    State s{C(u.mid()),C(0,v.mid()),C(pu.mid()),C(0,pv.mid()),e,ep};
    for(const Step& step:steps) {
        double U[jets],P[jets];
        for(int k=0;k<step.n;++k) {
            U[k]=m.h*m.h*step.q[k]+m.s*step.r[k];
            P[k]=m.h*m.h*step.qp[k]+m.s*step.rp[k];
        }
        C x[degree+1]{s.u,step.d*s.v},y[degree+1]{s.pu,step.d*s.pv};
        for(int k=0;k<=degree-2;++k) {
            C z{},zp{};
            for(int i=0;i<=std::min(k,step.n-1);++i) {
                z+=U[i]*x[k-i];
                zp+=P[i]*x[k-i]+U[i]*y[k-i];
            }
            double factor=-1.0/((k+1)*(k+2));
            x[k+2]=factor*z;
            y[k+2]=factor*zp;
        }
        C u=x[degree],v=double(degree)*x[degree];
        C pu=y[degree],pv=double(degree)*y[degree];
        for(int k=degree-1;k>=1;--k) {
            u+=x[k]; v+=double(k)*x[k]; pu+=y[k]; pv+=double(k)*y[k];
        }
        const double M=(1+eps)*std::max({l1(s.u),l1(x[1]),l1(s.pu),l1(y[1]),1e-20});
        const double local=up(M*step.local);
        const double tangent_error=up(up(s.tangent_error+up(step.forcing*s.error))+local);
        s={u+x[0],v/step.d,pu+y[0],pv/step.d,up(s.error+local),tangent_error};
    }
    return s;
}

I hankel_log_derivative(I z) {
    I term(1),j0(1),harmonic(0),correction(0);
    for(int k=1;k<=14;++k) {
        term=-term*square(z/(2*k));
        harmonic=harmonic+I(1)/k;
        j0=j0+term;
        correction=correction-harmonic*term;
    }
    assert(z.l>0 && z.h<1.1);
    j0=pad(j0,1e-25); correction=pad(correction,1e-25);
    I y0=2/pi*((logi(z/2)+euler)*j0+correction);
    return square(pi*z)/2*(square(j0)+square(y0));
}

I readout(Phase a,Mode m,State s,double endpoint) {
    // Bound switching from the dyadic endpoint to the exact affine event.
    I step=a.T.x-endpoint;
    I tbox(std::min(endpoint,a.T.x.l),std::max(endpoint,a.T.x.h));
    I Wbox=q_at(a,tbox).x*(m.h*m.h+m.s*expi(2*a.nu.x*tbox));
    I w0=sqrti(q_at(a,endpoint).x*(m.h*m.h+m.s*expi(2*a.nu.x*endpoint)));
    I wmin=sqrti(I(Wbox.l));
    const double de=step.mag();
    I eu=I(s.error)/w0, ep=I(s.tangent_error)/w0;
    // The affine point is reached backward. Energy norm contracts and bounds derivatives.
    assert(a.T.x.h<=endpoint);
    I U=I(l1(s.u))+eu,V=I(l1(s.v))+s.error;
    I P=I(l1(s.pu))+ep,Y=I(l1(s.pv))+s.tangent_error;
    I energy=V+w0*U;
    I tangent=Y+w0*P+de*w0*(2-tbox/32)/32*energy;
    eu=eu+de*energy;
    I ev=I(s.error)+de*Wbox*energy/wmin;
    ep=ep+de*tangent;
    I ey=I(s.tangent_error)+de*(Wbox*tangent/wmin+Wbox*(2-tbox/32)*energy/(32*wmin));
    D q=m.h*m.h*q_at(a,a.T);
    I W=q_at(a,a.T).x*(m.h*m.h+m.s*expi(2*a.nu.x*a.T.x));
    I raw=norm2(s.v,ev.h)+q.x*norm2(s.u,eu.h);
    I moving=2*a.T.p*(q.x-W)*inner(s.u,eu.h,s.v,ev.h);
    I rawp=64*(inner(s.v,ev.h,s.pv,ey.h)+q.x*inner(s.u,eu.h,s.pu,ep.h))
           +q.p*norm2(s.u,eu.h)+moving;
    I centering=-hankel_log_derivative((I(m.h)/64)*expi(a.logb.x))*a.logb.p;
    return (pi/a.ell.x*(rawp-raw/a.p.x)+centering)/(64*64*64);
}

int main(int argc,char** argv) {
    assert(argc==4);
    const int hmax=std::stoi(argv[1]);
    std::ifstream charges(argv[2]), filter(argv[3]);
    std::array<Phase,60> phases;
    for(int j=0;j<60;++j) {
        double lo,hi;
        assert(charges>>lo>>hi);
        phases[j]=phase(j,I(lo,hi));
    }
    bool include[65][4097]{};
    const bool filtered=(std::string(argv[3])!="-");
    if(filtered) {
        assert(filter);
        int h,s;
        while(filter>>h>>s) include[h][s]=true;
    }
    int counts[4097]{};
    for(int m=-64;m<=64;++m) for(int n=-64;n<=64;++n)
        if(m*m+n*n<=4096) ++counts[m*m+n*n];
    std::vector<Mode> modes;
    std::vector<size_t> offsets;
    for(int h=1;h<=hmax;++h) {
        offsets.push_back(modes.size());
        for(int s=0;s<=4096-h*h;++s)
            if(counts[s]&&(!filtered||include[h][s])) modes.push_back({h,s,2*counts[s]});
    }
    offsets.push_back(modes.size());
    std::vector<std::vector<I>> readouts(60,std::vector<I>(modes.size()));
    #pragma omp parallel for schedule(dynamic)
    for(int j=0;j<60;++j) {
        const Phase a=phases[j];
        double endpoint=std::ceil(a.T.x.h*0x1p36)*0x1p-36;
        for(int h=1;h<=hmax;) {
            int upper=std::min(hmax,h==1?1:h+7);
            if(offsets[h-1]!=offsets[upper]) {
                int smax=0;
                for(size_t i=offsets[h-1];i<offsets[upper];++i)
                    smax=std::max(smax,modes[i].s);
                auto steps=mesh(a,upper,smax,endpoint);
                for(size_t i=offsets[h-1];i<offsets[upper];++i)
                    readouts[j][i]=readout(a,modes[i],propagate(a,modes[i],steps),endpoint);
            }
            h=upper+1;
        }
        #pragma omp critical
        std::cerr << j << '\n';
    }
    std::cout<<std::setprecision(17);
    for(size_t i=0;i<modes.size();++i) {
        I re,im;
        for(int j=0;j<60;++j) {
            re=re+phases[j].wr*readouts[j][i];
            im=im+phases[j].wi*readouts[j][i];
        }
        Mode m=modes[i];
        std::cout<<m.h<<' '<<m.s<<' '<<m.mu<<' '<<re.l<<' '<<re.h<<' '<<im.l<<' '<<im.h<<'\n';
    }
}
