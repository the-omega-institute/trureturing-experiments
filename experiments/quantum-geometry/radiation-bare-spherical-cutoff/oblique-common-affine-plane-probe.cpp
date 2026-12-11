// Finite plane diagnostics adapted from the R167 slot 7 sensitivity replay.
// Solve at fixed T and apply the moving-slice chain rule at the evaluated T_R.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <map>
#include <numbers>
#include <utility>

using Real = long double;
using Complex = std::complex<Real>;
using State = std::array<Complex, 4>;
constexpr Real pi = std::numbers::pi_v<Real>;

struct Fixture {
    Real R, p, ell, nu, L, Lp, r, z1, z1p, logc, logcp, sc, scp;
    Real y(Real s) const { return std::sqrt(L*L + 3*std::exp(2*s/3)); }
    Real z(Real s) const { return 3*std::exp(2*s/3)/std::pow(y(s)+L, 2); }
    Fixture(Real radius, Real charge)
        : R(radius), p(charge), ell(p/R), nu(1-3*ell/2), L(1/nu),
          Lp(3*L*L/(2*R)), r(1-ell/2), z1(z(0)), z1p(-2*z1*Lp/y(0)),
          logc(nu*std::log1p(-z1)),
          logcp(-3*std::log1p(-z1)/(2*R)-nu*z1p/(1-z1)) {
        const Real g = std::log(p) - 2*std::log(R) - 2*logc + std::log(L);
        sc = R*g/p;
        scp = -sc/p + (R/p)*(1/p - 2*logcp + Lp/L);
    }

    std::pair<Real, Real> logf(Real s, Real sp) const {
        const Real zz = z(s);
        const Real zp = zz*((2*L/(3*y(s)))*sp - 2*Lp/y(s));
        return {-nu*std::log1p(-zz),
                3*std::log1p(-zz)/(2*R) + nu*zp/(1-zz)};
    }

    std::pair<Real, Real> density(Real v) const {
        const Real lv = std::log(v);
        const Real s = sc + lv;
        const Real yy = y(s);
        const Real yp = (L*Lp + std::exp(2*s/3)*scp)/yy;
        const auto [f, fp] = logf(s, scp);
        const auto [fc, fcp] = logf(sc, scp);
        const Real k = std::exp(2*nu*lv + 6*(fc-f));
        const Real logd = (1-ell)*lv + std::log(L/yy) - 2*f - std::log1p(k)/2;
        const Real logdp = -lv/R + Lp/L - yp/yy - 2*fp
                            - (k/(2*(1+k)))*(-3*lv/R + 6*(fcp-fp));
        const Real d = std::exp(logd);
        return {d, d*logdp};
    }

    std::pair<Real, Real> integral(Real v) const {
        constexpr int intervals = 512;
        Real value = 0, sensitivity = 0;
        for (int j = 1; j <= intervals; ++j) {
            const Real t = Real(j)/intervals;
            const auto [d, dp] = density(v*std::pow(t, 4));
            const Real weight = 4*v*t*t*t*(j == intervals ? 1 : (j%2 ? 4 : 2));
            value += weight*d;
            sensitivity += weight*dp;
        }
        return {value/(3*intervals), sensitivity/(3*intervals)};
    }

    std::pair<Real, Real> slice(Real label) const {
        if (label == 1) return {sc, scp};
        const auto [one, onep] = integral(1);
        Real lo = 1, hi = 2;
        for (int j = 0; j < 48; ++j) {
            const Real mid = (lo+hi)/2;
            if (integral(mid).first < label*one) lo = mid;
            else hi = mid;
        }
        const Real v = (lo+hi)/2;
        const auto [value, dp] = integral(v);
        assert(std::abs(value/one-label) < 5e-14L);
        const Real vp = (label*onep-dp)/density(v).first;
        return {sc+std::log(v), scp+vp/v};
    }

    std::pair<Real, Real> time(Real s, Real sp) const {
        const Real zz = z(s);
        const Real zp = zz*((2*L/(3*y(s)))*sp - 2*Lp/y(s));
        return {s+3*(std::log1p(-zz)-std::log1p(-z1)),
                sp+3*(-zp/(1-zz)+z1p/(1-z1))};
    }

    std::pair<Real, Real> frequency(Real T, Real M) const {
        const Real factor = std::exp(2*T/3);
        const Real zt = z1*factor;
        const Real stretch = (1-z1)/(1-zt);
        const Real omega = (M/L)*std::exp(r*T)*stretch*stretch;
        const Real logwp = -Lp/L-T/(2*R)+2*(-z1p/(1-z1)+z1p*factor/(1-zt));
        return {omega, logwp};
    }
};

State add(State a, const State& b, Real factor) {
    for (std::size_t j = 0; j < a.size(); ++j) a[j] += factor*b[j];
    return a;
}

State integrate(const Fixture& fixture, Real M, Real end, Real step_size) {
    const auto [omega, logwp] = fixture.frequency(0, M);
    const Complex u = 1/std::sqrt(2*omega);
    const Complex v(0, -std::sqrt(omega/2));
    State state{u, v, -logwp*u/2.L, logwp*v/2.L};
    const auto rhs = [&](Real time, const State& x) {
        const auto [w, lp] = fixture.frequency(time, M);
        const Real q = w*w;
        return State{x[1], -q*x[0], x[3], -q*x[2]-2*q*lp*x[0]};
    };
    for (Real T = 0; T > end;) {
        const Real step = -std::min(T-end, step_size/(1+fixture.frequency(T, M).first));
        const State a = rhs(T, state);
        const State b = rhs(T+step/2, add(state,a,step/2));
        const State c = rhs(T+step/2, add(state,b,step/2));
        const State d = rhs(T+step, add(state,c,step));
        for (std::size_t j = 0; j < state.size(); ++j)
            state[j] += step*(a[j]+2.L*b[j]+2.L*c[j]+d[j])/6.L;
        T += step;
    }
    assert(std::abs(-2*std::imag(std::conj(state[0])*state[1])-1) < 3e-7L);
    return state;
}

struct Observables { Real E, Ep, logP, logPp; };

std::array<Observables, 2> evaluate(Real R, Real p, Real label, Real step) {
    const Fixture fixture(R, p);
    const auto [s, sp] = fixture.slice(label);
    const auto [T, Tp] = fixture.time(s, sp);
    const auto [logf, logfp] = fixture.logf(s, sp);
    const int inclusive = int(std::floor(R*R)), strict = int(std::ceil(R*R))-1;
    std::map<int, int> counts;
    for (int a = -int(R); a <= int(R); ++a) {
        for (int b = -int(R); b <= int(R); ++b) {
            const int k = a*a+b*b;
            if (k > 0 && k <= inclusive) ++counts[k];
        }
    }
    std::array<Real, 2> E{}, Ep{}, W{}, Wp{};
    for (const auto& [k, count] : counts) {
        const Real M = std::sqrt(Real(k));
        const auto [U,V,Y,Z] = integrate(fixture,M,T,step);
        const Real omega = fixture.frequency(T,M).first;
        for (int j : {0,1}) {
            if (j == 1 && k > strict) continue;
            E[j] += count*std::norm(V);
            Ep[j] += 2*count*std::real(std::conj(V)*(Z-Tp*omega*omega*U));
            W[j] += count*k*std::norm(U);
            Wp[j] += 2*count*k*std::real(std::conj(U)*(Y+Tp*V));
        }
    }
    const Real scale = pi/(p*R*R);
    std::array<Observables, 2> result{};
    const Real logPrefactor = std::log(scale)+2*fixture.r*s
                              -2*(std::log(fixture.L)+fixture.logc+logf);
    const Real logPrefactorP = -1/p-s/R+2*fixture.r*sp
                               -2*(fixture.Lp/fixture.L+fixture.logcp+logfp);
    for (int j : {0,1})
        result[j] = {scale*E[j], scale*(Ep[j]-E[j]/p),
                     logPrefactor+std::log(W[j]), logPrefactorP+Wp[j]/W[j]};
    return result;
}

int main() {
    std::cout << std::setprecision(12);
    for (const auto& [R, label] : {std::pair{24.L,1.L}, std::pair{40.L,2.L}, std::pair{40.25L,1.5L}}) {
        const Real p = 1.5L, delta = 0.00001L;
        const Fixture fixture(R,p);
        const auto [s, sp] = fixture.slice(label);
        const auto [t, tp] = fixture.time(s,sp);
        const auto cut = Fixture(R,p+delta).slice(label).first;
        const auto cut0 = Fixture(R,p-delta).slice(label).first;
        assert(std::abs((cut-cut0)/(2*delta)-sp) < 8e-7L);
        const auto center = evaluate(R,p,label,0.045L);
        const auto plus = evaluate(R,p+delta,label,0.045L);
        const auto minus = evaluate(R,p-delta,label,0.045L);
        const auto refined = evaluate(R,p,label,0.03L);
        for (int j : {0,1}) {
            const auto [E, Ep, logP, logPp] = center[j];
            const Real fdE = (plus[j].E-minus[j].E)/(2*delta);
            const Real fdLogP = (plus[j].logP-minus[j].logP)/(2*delta);
            const Real eGap = std::abs(Ep-refined[j].Ep);
            const Real pGap = std::abs(logPp-refined[j].logPp);
            assert(std::abs(Ep-fdE) < 3e-7L && std::abs(logPp-fdLogP) < 8e-6L);
            assert(eGap < 2e-6L && pGap < 2e-6L);
            assert(Ep < 0 && logPp > 0);
            std::cout << "R=" << R << " zeta=" << label << " strict=" << j
                      << " v=" << std::exp(s-fixture.sc) << " T=" << t << " Tp=" << tp
                      << " E_p=" << Ep << " logP_p=" << logPp
                      << " finite-difference-errors=" << std::abs(Ep-fdE) << ',' << std::abs(logPp-fdLogP)
                      << " refinement-errors=" << eGap << ',' << pGap << '\n';
        }
    }
}
