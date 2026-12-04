// Replay the native j,k frame bound at alpha = pi/4.
// Build with C++17, -O2, -fno-fast-math and -ffp-contract=off.
// A success exit covers both the bounded quaternion chart and its local cube.

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <type_traits>
#include <vector>

constexpr double pi = 3.14159265358979323846;
constexpr double root_two = 1.4142135623730950488;

static_assert(std::numeric_limits<double>::is_iec559);
static_assert(std::numeric_limits<double>::digits == 53);

// Round-to-nearest followed by the next representable value encloses each
// individual binary64 operation, including the square root.
struct Interval {
    double lower;
    double upper;

    Interval(double point = 0) : lower(point), upper(point) {}
    Interval(double lo, double hi) : lower(lo), upper(hi) {}
    double center() const { return (lower + upper) / 2; }
    double width() const { return upper - lower; }
};

double down(double value) {
    return std::nextafter(value, -std::numeric_limits<double>::infinity());
}

double up(double value) {
    return std::nextafter(value, std::numeric_limits<double>::infinity());
}

Interval operator+(Interval a, Interval b) {
    return {down(a.lower + b.lower), up(a.upper + b.upper)};
}

Interval operator-(Interval a, Interval b) {
    return {down(a.lower - b.upper), up(a.upper - b.lower)};
}

Interval operator-(Interval a) { return {-a.upper, -a.lower}; }

Interval operator*(Interval a, Interval b) {
    std::array<double,4> endpoints{
        a.lower*b.lower, a.lower*b.upper, a.upper*b.lower, a.upper*b.upper,
    };
    auto [lo, hi] = std::minmax_element(endpoints.begin(), endpoints.end());
    return {down(*lo), up(*hi)};
}

Interval operator/(Interval a, Interval b) {
    if (!(b.lower > 0)) std::abort();
    return a*Interval(down(1/b.upper), up(1/b.lower));
}

Interval sqrt(Interval a) {
    // Every radicand is nonnegative by its parameter domain. The local
    // differentiated mass is checked strictly positive before using this.
    if (!(a.upper >= 0)) std::abort();
    return {a.lower <= 0 ? 0 : down(std::sqrt(a.lower)), up(std::sqrt(a.upper))};
}

using std::sqrt;

template<class T> using Vector = std::array<T,3>;
template<class T> using Columns = std::array<Vector<T>,2>;

template<class T>
T squared(T x) { return x*x; }

Interval squared(Interval x) {
    const double low = x.lower <= 0 && x.upper >= 0
        ? 0 : down(std::min(x.lower*x.lower, x.upper*x.upper));
    return {low, up(std::max(x.lower*x.lower, x.upper*x.upper))};
}

struct Jet {
    Interval value;
    Vector<Interval> gradient{};

    Jet() = default;
    Jet(Interval data) : value(data) {}
    Jet(double data) : value(data) {}
};

Jet operator+(Jet a, Jet b) {
    Jet out(a.value+b.value);
    for(int index=0; index<3; ++index) out.gradient[index]=a.gradient[index]+b.gradient[index];
    return out;
}

Jet operator-(Jet a, Jet b) {
    Jet out(a.value-b.value);
    for(int index=0; index<3; ++index) out.gradient[index]=a.gradient[index]-b.gradient[index];
    return out;
}

Jet operator*(Jet a, Jet b) {
    Jet out(a.value*b.value);
    for(int index=0; index<3; ++index) {
        out.gradient[index]=a.gradient[index]*b.value+a.value*b.gradient[index];
    }
    return out;
}

Jet operator/(Jet a, Jet b) {
    Jet out(a.value/b.value);
    const Interval b_squared=squared(b.value);
    for(int index=0; index<3; ++index) {
        out.gradient[index]=(a.gradient[index]*b.value-a.value*b.gradient[index])/b_squared;
    }
    return out;
}

Jet sqrt(Jet a) {
    Jet out(sqrt(a.value));
    for(int index=0; index<3; ++index) out.gradient[index]=a.gradient[index]/(2*out.value);
    return out;
}

Jet squared(Jet a) {
    Jet out(squared(a.value));
    for(int index=0;index<3;++index) out.gradient[index]=2*a.value*a.gradient[index];
    return out;
}

template<class T>
Vector<T> cross(const Vector<T>& a, const Vector<T>& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}

template<class T>
Vector<T> inverse_rotate(const Vector<T>& v, const Vector<T>& r) {
    const T S=T(1)+squared(r[0])+squared(r[1])+squared(r[2]);
    const auto first=cross(r,v);
    const auto second=cross(r,first);
    Vector<T> result;
    for (int row=0;row<3;++row) result[row]=v[row]+T(2)*(second[row]-first[row])/S;
    return result;
}

template<class T>
T target(T h) {
    const T sqrt2 = sqrt(T(2));
    const T beta = (T(1)-h)/T(2);
    const T second_real = sqrt(T(1)+beta+sqrt2*h)-sqrt(T(2)*beta);
    const T S = T(1)-beta-squared(second_real);
    const T m = sqrt(T(1)-squared(h))-h;
    return (m+(T(1)+T(1)/sqrt2)*S)/sqrt2;
}

struct Witness {
    double real_ratio = 1;
    double direction_x = 1;
    double direction_y = 0;
    int first_sign = 1;
};

template<class T>
Columns<T> reports(T h, const Vector<T>& rotation, const Witness& witness) {
    static_assert(std::is_same_v<T, double> || std::is_same_v<T, Interval>);
    const T sqrt2 = sqrt(T(2));
    const T beta = (T(1)-h)/T(2);
    const T B = sqrt(beta), C = sqrt(T(1)-beta);
    const T a = T(witness.real_ratio)*C;
    const T trans = C*sqrt(T(1)-squared(T(witness.real_ratio)));
    const T normalizer = sqrt(squared(T(witness.direction_x))+squared(T(witness.direction_y)));
    const T x = trans*T(witness.direction_x)/normalizer;
    const T y = trans*T(witness.direction_y)/normalizer;
    const T p = squared(a)-beta-sqrt(T(1)-squared(h));
    const T q = T(2)*a*B - T(witness.first_sign)*h;
    const T real = squared(x)-squared(y);
    const T imag = T(2)*x*y;
    const Vector<T> native_j{p+real,q+imag,T(2)*(B*x-a*y)};
    const Vector<T> native_k{-q+imag,p-real,T(2)*(B*y+a*x)};
    Columns<T> result;
    int column = 0;
    for (const auto& native : {native_j,native_k}) {
        const Vector<T> canonical{(native[0]+native[1])/sqrt2,
                                  (native[1]-native[0])/sqrt2,native[2]};
        result[column]=inverse_rotate(canonical,rotation);
        ++column;
    }
    return result;
}

bool certify_local(double radius) {
    const Interval sqrt2=sqrt(Interval(2));
    const Interval cos8=sqrt((Interval(2)+sqrt2)/4);
    const Interval sin8=sqrt((Interval(2)-sqrt2)/4);
    double least_margin=100;
    // The division points are exact binary fractions over [0, 1/4].
    for(int slice=0; slice<1024; ++slice) {
        const Interval h(slice/4096.0,(slice+1)/4096.0);
        const Interval beta=(Interval(1)-h)/2;
        const Interval B=sqrt(beta);
        const Interval a=sqrt(Interval(1)+beta+sqrt2*h)-sqrt(2*beta);
        const Interval S=Interval(1)-beta-squared(a);
        const Interval F=target(h);
        const Interval z_p=2*sqrt(S)*(B*cos8-a*sin8);
        const Interval z_q=2*sqrt(S)*(B*sin8+a*cos8);
        const Interval L=sqrt2*(B-a);
        const Interval H=-(sqrt2*(B+a)+2*a);
        const Interval denominator=L-H;
        const Vector<Interval> left{z_p,0,F-2*S};
        const Vector<Interval> right{0,z_q,F};
        const Vector<Interval> diagonal{-z_q,0,-F};
        Vector<Interval> ell;
        Vector<Jet> r;
        Jet adjusted_a(a), tau(0);
        for(int index=0;index<3;++index) {
            const Interval mean=(left[index]+right[index])/2;
            const Interval a_gradient=(diagonal[index]-mean)/denominator;
            const Interval phase_gradient=(right[index]-left[index])/(2*S);
            ell[index]=((-H)*mean+L*diagonal[index])/denominator;
            r[index]=Jet(Interval(-radius,radius));
            r[index].gradient[index]=Interval(1);
            adjusted_a=adjusted_a+Jet(2*a_gradient)*r[index];
            tau=tau+Jet(phase_gradient/2)*r[index];
        }
        // This rational phase factor realizes the linearized phase at zero
        // and preserves the exact transverse norm throughout the cube.
        const Jet cosine=(Jet(1)-squared(tau))/(Jet(1)+squared(tau));
        const Jet sine=Jet(2)*tau/(Jet(1)+squared(tau));
        const Jet mass=Jet(1-beta)-squared(adjusted_a);
        if (!(mass.value.lower > 0)) return false;
        const Jet x=sqrt(mass)*(Jet(cos8)*cosine-Jet(sin8)*sine);
        const Jet y=sqrt(mass)*(Jet(sin8)*cosine+Jet(cos8)*sine);
        const Jet p=squared(adjusted_a)-Jet(beta+sqrt(Interval(1)-squared(h)));
        const Jet q=Jet(2*B)*adjusted_a-Jet(h);
        const Jet real=squared(x)-squared(y);
        const Jet imag=Jet(2)*x*y;
        const Vector<Jet> j{p+real,q+imag,Jet(2)*(Jet(B)*x-adjusted_a*y)};
        const Vector<Jet> k{Jet(0)-q+imag,p-real,Jet(2)*(Jet(B)*y+adjusted_a*x)};
        const auto to_frame = [&](const Vector<Jet>& native) {
            return inverse_rotate(Vector<Jet>{(native[0]+native[1])/Jet(sqrt2),
                 (native[1]-native[0])/Jet(sqrt2),native[2]},r);
        };
        const auto j_lab=to_frame(j), k_lab=to_frame(k);
        for (const auto& unused : {j_lab[0],j_lab[2],k_lab[2]}) {
            if (!(unused.value.lower > -F.lower && unused.value.upper < F.lower)) {
                std::cout<<"local slack failed at slice "<<slice<<'\n';
                return false;
            }
        }
        const Interval descent=2*Interval(
            std::min((sqrt(squared(ell[0])+squared(ell[1]))/sqrt2).lower,ell[2].lower));
        if (!(descent.lower > 0)) return false;
        for(const auto& active : {j_lab[1],Jet(0)-k_lab[0],Jet(0)-k_lab[1]}) {
            if (!(active.value.lower > 0)) return false;
            Interval error_squared(0);
            for(int index=0;index<3;++index) {
                error_squared=error_squared+squared(active.gradient[index]-2*ell[index]);
            }
            const double error=sqrt(error_squared).upper;
            least_margin=std::min(least_margin,down(descent.lower-error));
            if (!(error < descent.lower)) {
                std::cout<<"local gradient failed at slice "<<slice<<" error "<<error
                         <<" descent "<<descent.lower<<'\n';
                return false;
            }
        }
    }
    std::cout << "local derivative margin " << std::setprecision(17) << least_margin << '\n';
    return true;
}

double center_score(double h, const Vector<double>& rotation, const Witness& witness) {
    double worst=0;
    for (const auto& column : reports(h,rotation,witness)) {
        for(double entry : column) worst=std::max(worst,std::abs(entry));
    }
    return worst;
}

struct Box {
    Interval h;
    Vector<Interval> rotation;
    Witness witness;
    int depth=0;
};

bool certify(const Box& box) {
    const auto& candidate=box.witness;
    if (!(candidate.real_ratio >= -1 && candidate.real_ratio <= 1 &&
          std::isfinite(candidate.direction_x) && std::isfinite(candidate.direction_y) &&
          (candidate.direction_x != 0 || candidate.direction_y != 0) &&
          (candidate.first_sign == -1 || candidate.first_sign == 1))) {
        return false;
    }
    const double limit = target(box.h).lower;
    if (!(limit > 0 && std::isfinite(limit))) return false;
    for (const auto& column : reports(box.h,box.rotation,box.witness)) {
        for (Interval entry : column) {
            if (!(entry.lower > -limit && entry.upper < limit)) return false;
        }
    }
    return true;
}

Witness search(double h, const Vector<double>& rotation, const Witness& initial, int grid) {
    // Search values only select a feasible witness. Its dyadic constants
    // are interpreted exactly and its score is enclosed by certify().
    Witness best=initial;
    double score=center_score(h,rotation,initial);
    double angle=std::atan2(initial.direction_y,initial.direction_x);
    auto trial = [&](double ratio,double phi,int sign) {
        Witness candidate{ratio,std::cos(phi),std::sin(phi),sign};
        const double value=center_score(h,rotation,candidate);
        if(value<score) {
            best=candidate;
            score=value;
            angle=phi;
        }
    };
    const double B=std::sqrt((1-h)/2), C=std::sqrt((1+h)/2);
    const double a=std::sqrt(1+B*B+root_two*h)-root_two*B;
    const double S=1-B*B-a*a, F=target(h);
    const double phase0=pi/8;
    const double z_p=2*std::sqrt(S)*(B*std::cos(phase0)-a*std::sin(phase0));
    const double z_q=2*std::sqrt(S)*(B*std::sin(phase0)+a*std::cos(phase0));
    const double L=root_two*(B-a), H=-root_two*(B+a)-2*a;
    for(int sign : {-1,1}) {
        double wx=2*rotation[0], wy=2*rotation[1], wz=2*rotation[2];
        for(int quarter=0;quarter<4;++quarter) {
            const double x=sign>0 ? wx : -wy;
            const double y=sign>0 ? wy : -wx;
            const double z=sign*wz;
            const double left=-z*(2*S-F)+x*z_p;
            const double right=z*F+y*z_q;
            const double ca=(-z*F-x*z_q-(left+right)/2)/(L-H);
            const double cp=(right-left)/(4*S);
            for(double fraction : {0.,.25,.5,1.}) {
                const double aaa=std::clamp((a+fraction*ca)/C,-1.,1.);
                const double phase=phase0+fraction*cp;
                trial(sign*aaa,(sign>0 ? phase : pi-phase)+quarter*pi/2,sign);
            }
            const double swapped=wx;
            wx=wy;
            wy=-swapped;
        }
    }
    for(int sign : {-1,1}) {
        for(int index=-grid;index<=grid;++index) {
            for(int phase=0;phase<4*grid;++phase) {
                trial(1.0*index/grid, 2*pi*phase/(4*grid), sign);
            }
        }
    }
    for(double step=.1;step>1e-5;step*=.5) {
        const double ratio=best.real_ratio, phi=angle;
        for(int i=-1;i<=1;++i) {
            for(int j=-1;j<=1;++j) {
                trial(std::clamp(ratio+i*step,-1.0,1.0),phi+j*step,best.first_sign);
            }
        }
    }
    return best;
}

int main() {
    if (std::fegetround()!=FE_TONEAREST) {
        std::cout<<"round-to-nearest required\n";
        return 4;
    }
    constexpr double local_cutoff=1.0/512;
    constexpr std::uint64_t limit=1000000;
    if (!certify_local(local_cutoff)) return 3;
    constexpr double chart=27.0/64;
    std::vector<Box> pending{Box{Interval(0,.25),
        {Interval(0,chart),Interval(0,chart),Interval(0,chart)}, Witness{}, 0}};
    std::uint64_t verified=0, local=0, searched=0;
    int max_depth=0;
    while(!pending.empty() && verified+local<limit) {
        Box box=pending.back();
        pending.pop_back();
        max_depth=std::max(max_depth,box.depth);
        if (std::max({box.rotation[0].upper,box.rotation[1].upper,box.rotation[2].upper})<=local_cutoff) {
            ++local;
            continue;
        }
        if (certify(box)) {
            ++verified;
            continue;
        }
        const double h=box.h.center();
        const Vector<double> rotation{box.rotation[0].center(),box.rotation[1].center(),
                                      box.rotation[2].center()};
        if(box.depth%4==0 || center_score(h,rotation,box.witness)>=target(h)) {
            ++searched;
            box.witness=search(h,rotation,box.witness,6);
            if(certify(box)) {
                ++verified;
                continue;
            }
        }
        Box sibling=box;
        int dimension=0;
        double width=box.h.width()*.9;
        for(int index=0;index<3;++index) {
            if(box.rotation[index].width()>width) {
                width=box.rotation[index].width();
                dimension=index+1;
            }
        }
        Interval& first=dimension==0 ? box.h : box.rotation[dimension-1];
        Interval& second=dimension==0 ? sibling.h : sibling.rotation[dimension-1];
        const double midpoint=first.center();
        if(midpoint==first.lower || midpoint==first.upper || box.depth>85) {
            std::cout<<"unresolved "<<h<<" "<<rotation[0]<<" "<<rotation[1]<<" "<<rotation[2]
                     <<" score "<<center_score(h,rotation,box.witness)<<" target "<<target(h)<<"\n";
            return 1;
        }
        first.upper=midpoint;
        second.lower=midpoint;
        ++box.depth;
        ++sibling.depth;
        pending.push_back(sibling);
        pending.push_back(box);
    }
    std::cout<<"verified "<<verified<<" local "<<local<<" searched "<<searched
             <<" max-depth "<<max_depth<<" pending "<<pending.size()<<'\n';
    return pending.empty() ? 0 : 2;
}
