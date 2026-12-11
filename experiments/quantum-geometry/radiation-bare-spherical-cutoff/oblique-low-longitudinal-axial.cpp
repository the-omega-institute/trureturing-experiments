#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <numbers>

using Complex = std::complex<double>;
using State = std::array<Complex, 2>;
constexpr double pi = std::numbers::pi_v<double>;

struct Fixture {
    double ell, nu, L, c, lambda, z1;
    Fixture(double R, double p) : ell(p/R), nu(1-1.5*ell), L(1/nu) {
        const double prep_y = std::sqrt(L*L + 3);
        c = std::pow(2*L/(prep_y+L), nu);
        lambda = c*c/L;
        z1 = (prep_y-L)/(prep_y+L);
    }
    double phase() const {
        double sum = 1/(1.5*ell);
        double power = 1;
        for (int k=1; k<=64; ++k) {
            power *= z1;
            sum += (k+1)*power/(k+1.5*ell);
        }
        return 3*nu*(1-z1)*(1-z1)*sum;
    }
    std::array<double,3> axial(double s, double h) const {
        const double x23 = std::exp(2*s/3);
        const double y = std::sqrt(L*L+3*x23);
        const double f = std::pow((y+L)/(2*L), nu);
        return {L/y, h*lambda*std::exp(ell*s)*f*f,
                (y/L)*(ell+2*nu*x23/(y*(y+L)))};
    }
};

State plus(State u, State derivative, double step) {
    return {u[0]+step*derivative[0], u[1]+step*derivative[1]};
}

Complex hankel(int n, double z) {
    return {::jn(n,z), -::yn(n,z)};
}

double residual(double R, double h, double p, double step_limit) {
    const Fixture model(R,p);
    const double sm = -24*std::log(R);
    const auto [factor, omega, log_omega_T] = model.axial(sm,h);
    const double zm = h*model.lambda*std::exp(model.ell*sm)/model.ell;
    const Complex W = std::sqrt(pi*zm)/2.0*hankel(0,zm);
    const Complex Wz = W/(2*zm)-std::sqrt(pi*zm)/2.0*hankel(1,zm);
    State u{W/std::sqrt(omega), std::sqrt(omega)*Wz-0.5*log_omega_T*W/std::sqrt(omega)};
    auto rhs = [&](double s, State v) {
        const auto [dTds, w, log_w_T] = model.axial(s,h);
        return State{dTds*v[1], -dTds*w*w*v[0]};
    };
    const int steps = static_cast<int>(std::ceil(-sm/step_limit));
    const double step=-sm/steps;
    for (int index=0; index<steps; ++index) {
        const double s=sm+index*step;
        const State k1=rhs(s,u);
        const State k2=rhs(s+step/2,plus(u,k1,step/2));
        const State k3=rhs(s+step/2,plus(u,k2,step/2));
        const State k4=rhs(s+step,plus(u,k3,step));
        for (int j=0; j<2; ++j)
            u[j] += (step/6)*(k1[j]+2.0*k2[j]+2.0*k3[j]+k4[j]);
    }
    const double prep_omega=h/model.L;
    const double ustar=1/std::sqrt(2*prep_omega);
    const Complex du_star(0,-prep_omega*ustar);
    const Complex det=u[0]*std::conj(u[1])-u[1]*std::conj(u[0]);
    assert(std::abs(det-Complex(0,1))<2e-7);
    const Complex a=(ustar*std::conj(u[1])-du_star*std::conj(u[0]))/det;
    const Complex b=(u[0]*du_star-u[1]*ustar)/det;
    const double t=h/R;
    const Complex shape=hankel(0,t);
    const Complex slope=-hankel(1,t);
    const double F=std::pow(pi*t/2,2)*(std::norm(shape)+std::norm(slope));
    const Complex C=std::pow(pi*t/2,2)*(shape*shape+slope*slope);
    assert(std::abs(C+1.0)<0.001);
    return 2*std::norm(b)*F+2*std::real(a*std::conj(b)*C);
}

int main() {
    const double limit=-2*(4.0/9)/(3*1.5*1.5);
    std::cout << std::setprecision(10) << "asymptotic derivative/R " << limit << '\n';
    for (const auto [R,h] : {std::array<double,2>{4096,4}, {65536,8}, {1048576,16}}) {
        const double middle=h*Fixture(R,1.5).phase();
        const double target=pi/2+2*pi*std::round((middle-pi/2)/(2*pi));
        double lo=1, hi=2;
        for (int i=0; i<53; ++i) {
            const double p=(lo+hi)/2;
            if (h*Fixture(R,p).phase()>target) lo=p; else hi=p;
        }
        const double p=(lo+hi)/2;
        assert(std::abs(h*Fixture(R,p).phase()-target)<3e-8);
        const double dp=0.01/(h*R);
        auto divided = [&](double delta, double step) {
            return (residual(R,h,p+delta,step)-residual(R,h,p-delta,step))/(2*delta*R);
        };
        const double coarse=divided(dp,0.004/h);
        const double fine=divided(dp/2,0.002/h);
        assert(std::abs(coarse-fine)<0.0001);
        assert(fine<0 && std::abs(fine-limit)<0.03);
        std::cout << "R=" << R << " h=" << h << " p=" << p
                  << " derivative/R=" << fine << " refinement change=" << std::abs(coarse-fine) << '\n';
    }
    return 0;
}
