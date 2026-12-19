#define main axial_main
#include "oblique-low-longitudinal-axial.cpp"
#undef main

template<class Frequency>
Complex optical_product(State u, double start, double end, double step_limit, Frequency frequency) {
    auto rhs = [&](double t, State v) {
        const auto [w, g] = frequency(t);
        return State{v[1], -w*w*v[0]};
    };
    const int steps = static_cast<int>(std::ceil((end-start)/step_limit));
    const double step = (end-start)/steps;
    for (int n=0; n<steps; ++n) {
        const double t=start+n*step;
        const State k1=rhs(t,u);
        const State k2=rhs(t+step/2,plus(u,k1,step/2));
        const State k3=rhs(t+step/2,plus(u,k2,step/2));
        const State k4=rhs(t+step,plus(u,k3,step));
        for (int j=0; j<2; ++j)
            u[j] += (step/6)*(k1[j]+2.0*k2[j]+2.0*k3[j]+k4[j]);
    }
    const auto [w,g]=frequency(end);
    const Complex a=std::sqrt(w)*u[0];
    const Complex b=(u[1]+0.5*g*u[0])/std::sqrt(w);
    assert(std::abs(a*std::conj(b)-b*std::conj(a)-Complex(0,1))<0.0002);
    return (a*a+b*b)/2.0;
}
Complex limit_at(double end, double step) {
    constexpr double a=4.0/9;
    constexpr double start=-25;
    const Complex u=std::polar(1/std::sqrt(2*a),-a*start);
    return optical_product({u,Complex(0,-a)*u},start,end,step,[](double t) {
        const double v=std::exp(2*t);
        return std::array<double,2>{a*std::sqrt(1+v),v/(1+v)};
    });
}
Complex model_at(double R, double m, double end, double step) {
    constexpr double a=4.0/9;
    const Fixture model(R,1.5);
    const double shift=std::log(m)/model.nu;
    const double sm=-24*std::log(R);
    const double x23=std::exp(2*sm/3);
    const double y=std::sqrt(model.L*model.L+3*x23);
    const double zm_geo=3*x23/std::pow(y+model.L,2);
    const double tm=1.5*std::log(zm_geo/model.z1)+shift;
    const auto [factor,w,log_w_T]=model.axial(sm,1);
    const double zm=model.lambda*std::exp(model.ell*sm)/model.ell;
    const double phase=model.lambda/model.ell+a*(3*std::log(2.0/3)-std::log(m))-pi/4;
    const Complex gauge=std::polar(1.0,phase);
    const Complex W=gauge*std::sqrt(pi*zm)/2.0*hankel(0,zm);
    const Complex Wz=W/(2*zm)-gauge*std::sqrt(pi*zm)/2.0*hankel(1,zm);
    const State state{W/std::sqrt(w),std::sqrt(w)*Wz-0.5*log_w_T*W/std::sqrt(w)};
    assert(end < shift);
    return optical_product(state,tm,end,step,[&](double t) {
        const double z=model.z1*std::exp((2.0/3)*(t-shift));
        const double log_x=1.5*std::log(4*model.L*model.L*z/(3*(1-z)*(1-z)));
        const double sqrt_q=model.lambda*std::exp(model.ell*log_x)*std::pow(1-z,-2*model.nu);
        const double v=std::exp(2*model.nu*t);
        const double dlogq=model.ell*(1+z)/(1-z)+(4.0/3)*model.nu*z/(1-z);
        return std::array<double,2>{sqrt_q*std::sqrt(1+v),dlogq+model.nu*v/(1+v)};
    });
}
int main() {
    std::cout<<std::setprecision(10);
    constexpr double end=6;
    const Complex lim=limit_at(end,0.00015);
    const double gold=1/(2*std::sinh(pi*4/9));
    assert(std::abs(std::abs(lim)-gold)<0.003);
    assert(std::abs(limit_at(end,0.0003)-lim)<1e-5);
    std::cout<<"limiting ODE gauge product at tau=6 "<<lim<<" modulus "<<std::abs(lim)
             <<" exact asymptotic modulus "<<gold<<'\n';
    for (double scale : {0.5, 1.0}) {
        double previous=2;
        for (double R : {4096.,65536.,1048576.}) {
            const Complex got=model_at(R,scale*R,end,0.00015);
            assert(std::abs(model_at(R,scale*R,end,0.0003)-got)<1e-5);
            assert(std::abs(got-lim)<previous);
            previous=std::abs(got-lim);
            std::cout<<"R="<<R<<" M/R="<<scale<<" gauge product "<<got<<" gap "<<previous<<'\n';
        }
        assert(previous<0.003);
    }
}
