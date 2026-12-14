"""Use independent integer quotient rounding and measure the divisor domains."""
from pathlib import Path


def replace_once(source, old, new):
    assert source.count(old) == 1, old
    return source.replace(old, new)


source = Path("cover.cpp").read_text()
first = source.index("Range operator/(Range")
last = source.index("Range sq(Range", first)
source = source[:first] + """struct Divisor {
    Z least = std::numeric_limits<Z>::max();
    std::int64_t calls = 0;
    void observe(Z lower) {
        assert(lower > 0);
        least = std::min(least, lower);
        ++calls;
    }
};

Divisor all_divisions, ratio_j_over_g, ratio_eta_over_l, ratio_eta_over_v,
        trace_over_factor, contractor_gain, inverse_odds, root_derivative,
        mixing_value, mixing_derivative;

std::pair<Z,Z> quotient_interval(W n, W d) {
    assert(d > 0);
    using U = __uint128_t;
    const U magnitude = n < 0 ? U(-(n+1))+1 : U(n);
    const U divisor = U(d);
    const U q = magnitude / divisor;
    const W low = W(q), high = W(q+(q*divisor != magnitude));
    return n < 0 ? std::pair<Z,Z>{narrow(-high),narrow(-low)}
                 : std::pair<Z,Z>{narrow(low),narrow(high)};
}

Range operator/(Range a, Range b) {
    all_divisions.observe(b.l);
    const W low = W(a.l)*scale, high = W(a.u)*scale;
    const Z floor = std::min(quotient_interval(low,b.l).first,
                             quotient_interval(low,b.u).first);
    const Z ceil = std::max(quotient_interval(high,b.l).second,
                            quotient_interval(high,b.u).second);
    return {floor,ceil};
}

Range divide(Range a, Range b, Divisor& record) {
    record.observe(b.l);
    return a/b;
}
""" + source[last:]
source = replace_once(source, "(one-x.v-x.v)/(out.v+out.v)",
                      "divide(one-x.v-x.v,out.v+out.v,root_derivative)")
source = replace_once(source, "    return {down(W(r.l)*scale,scale+r.l),up(W(r.u)*scale,scale+r.u)};",
                      """    mixing_value.observe(scale+r.l);
    return {quotient_interval(W(r.l)*scale,scale+r.l).first,
            quotient_interval(W(r.u)*scale,scale+r.u).second};""")
source = replace_once(source, "out.d[j]=r.d[j]/den;", "out.d[j]=divide(r.d[j],den,mixing_derivative);")
source = replace_once(source, '#include "joint.inc"', '#include "instrumented_joint.inc"')
assert source.endswith("}\n")
source = source[:-2] + """
    const auto report=[](const char* label, const Divisor& d) {
        if (d.calls) std::cerr << label << ' ' << d.calls << ' ' << d.least << '\\n';
    };
    report("all_range_divisions",all_divisions);
    report("side_J_over_G",ratio_j_over_g);
    report("side_share_over_L",ratio_eta_over_l);
    report("row3_share_over_V",ratio_eta_over_v);
    report("trace_over_row3_factor",trace_over_factor);
    report("contractor_inverse_gain",contractor_gain);
    report("contractor_inverse_odds",inverse_odds);
    report("sqrt_share_derivative",root_derivative);
    report("mixing_value",mixing_value);
    report("mixing_derivative",mixing_derivative);
}
"""
Path("instrumented.cpp").write_text(source)

joint = Path("joint.inc").read_text()
for old, new in (
    ("one/f", "divide(one,f,inverse_odds)"),
    ("s.radius/inv_gain", "divide(s.radius,inv_gain,contractor_gain)"),
    ("p.share/previous_side_ratio", "divide(p.share,previous_side_ratio,ratio_eta_over_v)"),
    ("(tail[i-1]=='1' ? a[i+1].t : zero-a[i+1].t)/factor",
     "divide(tail[i-1]=='1' ? a[i+1].t : zero-a[i+1].t,factor,trace_over_factor)"),
    ("p.t/p.h", "divide(p.t,p.h,ratio_j_over_g)"),
    ("p.share/ratio", "divide(p.share,ratio,ratio_eta_over_l)"),
):
    joint = replace_once(joint, old, new)
Path("instrumented_joint.inc").write_text(joint)
