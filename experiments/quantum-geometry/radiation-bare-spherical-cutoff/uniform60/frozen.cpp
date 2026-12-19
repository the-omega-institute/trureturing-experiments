#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

using C = std::complex<double>;
constexpr double pi = 3.14159265358979323846264338327950288;
constexpr int max_degree = 24;
constexpr int jets = 12;
struct D {
    double x, p;
    D(double value = 0, double tangent = 0): x(value), p(tangent) {}
};
D operator+(D a, D b) { return {a.x + b.x, a.p + b.p}; }
D operator-(D a, D b) { return {a.x - b.x, a.p - b.p}; }
D operator-(D a) { return {-a.x, -a.p}; }
D operator*(D a, D b) { return {a.x*b.x, a.x*b.p + a.p*b.x}; }
D operator/(D a, D b) { return {a.x/b.x, (a.p-a.x/b.x*b.p)/b.x}; }
D ex(D a) { double v=std::exp(a.x); return {v, v*a.p}; }
D ln(D a) { return {std::log(a.x), a.p/a.x}; }
D sq(D a) { double v=std::sqrt(a.x); return {v, a.p/(2*v)}; }
D bessel(D z, bool second, int deriv) {
    const double f = second ? ::y0(z.x) : ::j0(z.x);
    const double g = second ? -::y1(z.x) : -::j1(z.x);
    return deriv ? D(g, (-f-g/z.x)*z.p) : D(f, g*z.p);
}
struct Mode { int h, s, mu; };
struct Phase { D p, nu, ell, z1, amp, T, lb; C w; };

D primitive(double v, D ell, D nu) {
    D u=ex(2*nu*std::log(v)), y=u/(1+u), g=(2-ell)/(2*nu);
    D term(1), sum(1);
    for (int i=1;i<=96;++i) {
        term=term*y*(i-0.5)/(g+i);
        sum=sum+term;
    }
    return ex((2-ell)*std::log(v))/(2-ell)/sq(1+u)*sum;
}

D q_at(D amp, D z1, D ell, D t) {
    D q=z1*ex(2*t/3);
    return amp*ex(2*ell*t)/((1-q)*(1-q)*(1-q)*(1-q));
}

Phase phase(int j, double charge) {
    D p(charge,1), ell=p/64, nu=1-1.5*ell, m=sq(1+3*nu*nu), z1=(m-1)/(m+1);
    D amp=nu*nu*(1-z1)*(1-z1)*(1-z1)*(1-z1);
    D lam=nu*ex(-2*nu*ln((m+1)/2));
    D sc=ln(ell/(64*lam))/ell;
    double lo=1, hi=2;
    D target=1.5*primitive(1,ell,nu);
    for (int k=0;k<52;++k) {
        double mid=(lo+hi)/2;
        if (primitive(mid,ell,nu).x<target.x) lo=mid; else hi=mid;
    }
    double v=(lo+hi)/2;
    D v_dual(v,(target.p-primitive(v,ell,nu).p)/
                 (ex((1-ell)*std::log(v))/sq(1+ex(2*nu*std::log(v)))).x);
    D sa=sc+ln(v_dual), z_a=3*nu*nu*ex(2*sa/3);
    D ma=sq(1+z_a);
    z_a=z_a/((ma+1)*(ma+1));
    D T=sa+3*ln((1-z_a)/(1-z1));
    return {p,nu,ell,z1,amp,T,ell*ln(v_dual),std::polar(1.0,-2*pi*j/60)};
}
struct Step { double d; D q[jets], r[jets]; };
std::vector<Step> mesh(Phase a, int h, int smax, double scale) {
    std::vector<Step> steps;
    for (double t=0; t>-45;) {
        double w=std::sqrt(q_at(a.amp,a.z1,a.ell,t).x*
            (h*h+smax*std::exp(2*a.nu.x*t)));
        double d=-std::min({scale/w, 1.2, t+45});
        Step step{}; step.d=d;
        // Multiply exp by (1 - z exp(2 d t/3))^-4 as truncated series.
        D z=a.z1*std::exp(2*t/3), inv[jets]{};
        double eb[jets]{1};
        for (int k=1;k<jets;++k) eb[k]=eb[k-1]*(2*d/3)/k;
        inv[0]=1/(1-z);
        for (int k=1;k<jets;++k) {
            D sum;
            for (int i=1;i<=k;++i) sum=sum+eb[i]*inv[k-i];
            inv[k]=z*inv[0]*sum;
        }
        D sqr[jets]{}, fourth[jets]{};
        for (int k=0;k<jets;++k) for (int i=0;i<=k;++i)
            sqr[k]=sqr[k]+inv[i]*inv[k-i];
        for (int k=0;k<jets;++k) for (int i=0;i<=k;++i)
            fourth[k]=fourth[k]+sqr[i]*sqr[k-i];
        D ea[jets]{a.amp*ex(2*a.ell*t)*d*d};
        D er[jets]{a.amp*ex((2-a.ell)*t)*d*d};
        for (int k=1;k<jets;++k) {
            ea[k]=ea[k-1]*2*a.ell*d/k;
            er[k]=er[k-1]*(2-a.ell)*d/k;
        }
        for (int k=0;k<jets;++k) for (int i=0;i<=k;++i) {
            step.q[k]=step.q[k]+ea[i]*fourth[k-i];
            step.r[k]=step.r[k]+er[i]*fourth[k-i];
        }
        steps.push_back(step);
        t+=d;
    }
    return steps;
}
struct State { C x, v, xp, vp; };

State early(Phase a, Mode m, const std::vector<Step>& steps, int degree) {
    D w=a.nu*std::sqrt(m.h*m.h+m.s);
    double x0=1/std::sqrt(2*w.x), v0=-w.x*x0, freq_p=w.p/w.x;
    State state{C(x0),C(0,v0),C(-freq_p*x0/2),C(0,freq_p*v0/2)};
    for (const Step& step : steps) {
        D W[jets];
        for (int k=0;k<jets;++k) W[k]=m.h*m.h*step.q[k]+m.s*step.r[k];
        C x[max_degree+1]{state.x,step.d*state.v}, y[max_degree+1]{state.xp,step.d*state.vp};
        for (int k=0;k<=degree-2;++k) {
            C z{}, zp{};
            for (int i=0;i<=std::min(k,jets-1);++i) {
                z+=W[i].x*x[k-i];
                zp+=W[i].p*x[k-i]+W[i].x*y[k-i];
            }
            double factor=-1.0/((k+1)*(k+2));
            x[k+2]=factor*z;
            y[k+2]=factor*zp;
        }
        C u=x[degree], v=double(degree)*x[degree], up=y[degree], vp=double(degree)*y[degree];
        for (int k=degree-1;k>=1;--k) {
            u+=x[k]; v+=double(k)*x[k]; up+=y[k]; vp+=double(k)*y[k];
        }
        state={u+x[0],v/step.d,up+y[0],vp/step.d};
    }
    return state;
}

struct Late { D a,b,c,d,q,center,p; };
Late late(Phase a, int h) {
    auto arg = [&](D T) { return h*sq(a.amp)*ex(a.ell*T)/a.ell; };
    D zi=arg(-45), za=arg(a.T), rate=a.ell*zi, out_rate=a.ell*za;
    D ji=bessel(zi,0,0), yi=bessel(zi,1,0);
    D jvi=rate*bessel(zi,0,1), yvi=rate*bessel(zi,1,1);
    D ja=bessel(za,0,0), ya=bessel(za,1,0);
    D jva=out_rate*bessel(za,0,1), yva=out_rate*bessel(za,1,1);
    D inv=pi/(2*a.ell);
    double z=h/64.0*std::exp(a.lb.x);
    double center=-(pi*z)*(pi*z)/2*(std::pow(::j0(z),2)+std::pow(::y0(z),2))*a.lb.p;
    return {inv*(ja*yvi-ya*jvi), inv*(ya*ji-ja*yi),
            inv*(jva*yvi-yva*jvi), inv*(yva*ji-jva*yi),
            h*h*q_at(a.amp,a.z1,a.ell,a.T),D(center),a.p};
}

double readout(State s, Late l) {
    C u=l.a.x*s.x+l.b.x*s.v, v=l.c.x*s.x+l.d.x*s.v;
    C up=l.a.p*s.x+l.b.p*s.v+l.a.x*s.xp+l.b.x*s.vp;
    C vp=l.c.p*s.x+l.d.p*s.v+l.c.x*s.xp+l.d.x*s.vp;
    D e=64*pi/l.p*D(std::norm(v)+l.q.x*std::norm(u),
        2*std::real(std::conj(v)*vp+l.q.x*std::conj(u)*up)+l.q.p*std::norm(u));
    return (e.p+l.center.x)/(64*64*64);
}

int main(int argc, char** argv) {
    assert(argc == 5);
    const double scale=std::stod(argv[1]);
    const int degree=std::stoi(argv[2]), hmax=std::stoi(argv[3]);
    std::ifstream charges(argv[4]);
    int counts[4097]{};
    for (int m=-64;m<=64;++m) for (int n=-64;n<=64;++n)
        if (m*m+n*n<=4096) ++counts[m*m+n*n];
    std::vector<Mode> modes;
    std::vector<std::size_t> offsets;
    for (int h=1;h<=hmax;++h) {
        offsets.push_back(modes.size());
        for (int s=0;s<=4096-h*h;++s) if(counts[s])
            modes.push_back({h,s,2*counts[s]});
    }
    offsets.push_back(modes.size());
    std::array<Phase,60> phases{};
    for (int j=0;j<60;++j) {
        double p; assert(charges>>p);
        phases[j]=phase(j,p);
    }
    std::vector<std::vector<double>> scores(60,std::vector<double>(modes.size()));
    #pragma omp parallel for schedule(dynamic)
    for (int j=0;j<60;++j) {
        for (int h=1;h<=hmax;++h) {
            const auto steps=mesh(phases[j],h,4096-h*h,scale);
            const auto l=late(phases[j],h);
            for (std::size_t i=offsets[h-1];i<offsets[h];++i)
                scores[j][i]=readout(early(phases[j],modes[i],steps,degree),l);
        }
    }
    std::cout << std::setprecision(17);
    for (std::size_t i=0;i<modes.size();++i) {
        C mean{};
        for (int j=0;j<60;++j) mean+=phases[j].w*scores[j][i]/60.0;
        const auto m=modes[i];
        std::cout << m.h << ' ' << m.s << ' ' << m.mu << ' ' << mean.real() << ' ' << mean.imag() << '\n';
    }
}
