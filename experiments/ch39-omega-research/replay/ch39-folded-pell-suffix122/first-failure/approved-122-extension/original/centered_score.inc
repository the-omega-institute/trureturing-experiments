// Interval values and derivatives in (e, r, x, t, h).
struct Differential {
    I value;
    std::array<I,5> derivative{zero,zero,zero,zero,zero};

    explicit Differential(I value) : value(value) {}
    Differential(I value, int axis) : Differential(value) {
        derivative[axis] = one;
    }
};

Differential operator+(const Differential& a, const Differential& b) {
    Differential result(a.value+b.value);
    for (int i=0; i<5; ++i) result.derivative[i]=a.derivative[i]+b.derivative[i];
    return result;
}

Differential operator-(const Differential& a, const Differential& b) {
    Differential result(a.value-b.value);
    for (int i=0; i<5; ++i) result.derivative[i]=a.derivative[i]-b.derivative[i];
    return result;
}

Differential operator*(const Differential& a, const Differential& b) {
    Differential result(a.value*b.value);
    for (int i=0; i<5; ++i)
        result.derivative[i]=a.derivative[i]*b.value+a.value*b.derivative[i];
    return result;
}

Differential operator/(const Differential& a, const Differential& b) {
    Differential result(a.value/b.value);
    for (int i=0; i<5; ++i)
        result.derivative[i]=(a.derivative[i]-result.value*b.derivative[i])/b.value;
    return result;
}

Differential square(const Differential& a) {
    Differential result(square(a.value));
    const I twice=two*a.value;
    for (int i=0; i<5; ++i) result.derivative[i]=twice*a.derivative[i];
    return result;
}

Differential blend(const Differential& a, const Differential& b, const Differential& x) {
    Differential result(blend(a.value,b.value,x.value));
    for (int i=0; i<5; ++i)
        result.derivative[i]=blend(a.derivative[i],b.derivative[i],x.value)
            +(b.value-a.value)*x.derivative[i];
    return result;
}

Differential phi(const Differential& e, const Differential& a) {
    Differential result(phi(e.value,a.value));
    const I denominator=square(one+e.value*a.value);
    const I partial_e=(one-square(a.value))/denominator;
    const I partial_a=(one-square(e.value))/denominator;
    for (int i=0; i<5; ++i)
        result.derivative[i]=partial_e*e.derivative[i]+partial_a*a.derivative[i];
    return result;
}

Differential radial(const Differential& a) {
    const auto endpoint=[](Int n, bool upper) {
        return upper ? ceil_div(radial_n(n),radial_d(n)) : floor_div(radial_n(n),radial_d(n));
    };
    const Int lo=std::min(endpoint(a.value.lo,false),endpoint(a.value.hi,false));
    const Int hi=a.value.lo<=S && S<=a.value.hi ? S
        : std::max(endpoint(a.value.lo,true),endpoint(a.value.hi,true));
    Differential result(I(lo,hi));
    const I den=one+a.value;
    const I slope=I(4*S)*(one-a.value)/(square(den)*den);
    for (int i=0; i<5; ++i) result.derivative[i]=slope*a.derivative[i];
    return result;
}

struct DifferentialState { Differential r,x,t,h; };
struct DifferentialPinch { Differential r,x,j,g; };

DifferentialPinch differential_pinch(const Differential& e, const DifferentialState& state, bool positive) {
    const Differential unit_value(one), zero_value(zero);
    const Differential aligned=positive ? state.h : zero_value-state.h;
    const Differential a=square(unit_value-e), b=square(unit_value+e*aligned);
    const Differential weight=blend(a,b,state.x);
    Differential x=state.x*b/weight;
    x.value=clip(x.value); // The exact rational map preserves 0 <= x <= 1.
    return {state.r*weight/square(unit_value+e*state.t),x,phi(e,state.t),phi(e,aligned)};
}

DifferentialState differential_after(const DifferentialPinch& p, bool positive) {
    const Differential mix=p.r/(Differential(one)+p.r);
    const Differential h=p.j*p.g;
    return {radial(p.r),p.x,blend(square(p.j),square(p.g)*p.x,mix),
            positive ? h : Differential(zero)-h};
}

Differential margin(const Box& box) {
    const Differential e(box[0],0), r(box[1],1), x(box[2],2), t(box[3],3), h(box[4],4);
    auto state=differential_after({r,x,phi(e,t),phi(e,h)},true);
    state=differential_after(differential_pinch(e,state,true),true);
    state=differential_after(differential_pinch(e,state,false),false);
    const auto final=differential_pinch(e,state,false);
    const Differential A=Differential(one)+square(final.j);
    const Differential D=Differential(one)+square(final.g)*final.x;

    const Int closest=std::clamp(S/2,final.x.value.lo,final.x.value.hi);
    const auto radicand=[](Int x) { return Wide(x)*(S-x); };
    const Wide rad_min=std::min(radicand(final.x.value.lo),radicand(final.x.value.hi));
    const Int upper=ceil_sqrt(radicand(closest));
    const Int lower=ceil_sqrt(rad_min);
    const Int root_lo=lower-(Wide(lower)*lower>rad_min);
    assert(root_lo>0);
    Differential C(I(S+2*root_lo,S+2*upper));
    const I slope=(one-two*final.x.value)/I(root_lo,upper);
    for (int i=0; i<5; ++i) C.derivative[i]=slope*final.x.derivative[i];

    const Differential cap(square(rat(2799,1000)));
    return cap*(Differential(I(4*S))*A*D+square(A-D*final.r)/final.r)
        -Differential(I(16*S))*C;
}

bool centered_below(const Box& box) {
    // Apply the centered bound only where all the rational derivatives are regular.
    if (box[1].lo < 8*S/10 || box[1].hi > 92*S/100 ||
        box[2].lo < 3*S/10 || box[2].hi > 4*S/10) return false;
    const auto gradient=margin(box).derivative;
    Box center=box;
    for (int i=0; i<5; ++i) {
        const I v=box[i], derivative=gradient[i];
        const Int point=derivative.lo>=0 ? v.lo
            : derivative.hi<=0 ? v.hi : v.lo+(v.hi-v.lo)/2;
        center[i]=I(point);
    }
    I lower=margin(center).value;
    for (int i=0; i<5; ++i)
        lower=lower+gradient[i]*(box[i]-center[i]);
    return lower.lo>0;
}
