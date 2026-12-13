// R500 directed-rounding radial exclusion for the period-26 class (4,2).
// Source and coverage are recorded in the companion experiment note.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using Integer = std::int64_t;
using Wide = __int128_t;
constexpr Integer Q = 1'000'000'000'000;
constexpr Integer M = 13'700'000'000;
constexpr Integer terminal_t = 51'667'097;
constexpr Integer terminal_h = 47'620'758;

template<bool up> Integer quotient(Wide numerator, Wide denominator) {
    assert(denominator > 0);
    const Wide rounding = up ? numerator > 0 : numerator < 0;
    return numerator / denominator
        + (numerator % denominator != 0 ? (up ? rounding : -rounding) : 0);
}
template<bool up> Integer product(Integer a, Integer b) {
    return quotient<up>(Wide(a) * b, Q);
}
template<bool up> Integer divide(Integer a, Integer b) {
    return quotient<up>(Wide(a) * Q, b);
}
template<bool up> Integer power(Integer a, int n) {
    Integer value = Q;
    for (int j = 0; j < n; ++j) value = product<up>(value, a);
    return value;
}
template<bool up> Integer g(Integer e, Integer x) {
    return quotient<up>(Wide(e+x)*Q*Q, Wide(Q)*Q + Wide(e)*x);
}
template<bool up> Integer angular_share(Integer ratio) {
    const Integer square = product<up>(ratio, ratio);
    return divide<up>(square, Q + square);
}

constexpr Integer c_min = 812'850'000'000;
constexpr Integer c_max = 812'932'000'000;
const Integer e_min = divide<false>(Q-c_max, Q+c_max);
const Integer e_max = divide<true>(Q-c_min, Q+c_min);
const Integer H = power<true>(g<true>(e_max, M), 2);
const Integer t_floor = power<false>(e_min, 2)/2;
const Integer h_floor = product<false>(e_min, g<false>(e_min, -M));
const Integer side_ratio_min = divide<false>(Q-product<true>(e_max,H), Q-e_min);
const Integer side_ratio_max = divide<true>(Q+product<true>(e_max,H), Q-e_max);
const Integer radial_floor = divide<false>(2*c_min-Q, power<true>(c_min, 2));
const Integer side_scale_floor = divide<false>(Q-e_max, Q+product<true>(e_max,M));
const Integer side_z_floor = product<false>(radial_floor, power<false>(side_scale_floor, 2));
const Integer prefactor_max = divide<true>(
    power<true>(c_min, 9), power<false>(Q-e_max, 17));
const Integer prefactor_min = divide<false>(
    power<false>(c_max, 9), power<true>(Q-e_min, 17));

struct Interval {
    Integer lo;
    Integer hi;
};
struct State {
    Interval t;
    Interval h;
};
bool empty(Interval x) { return x.lo > x.hi; }
Interval intersect(Interval a, Interval b) {
    return {std::max(a.lo, b.lo), std::min(a.hi, b.hi)};
}

// h is oriented toward the most recent side row, including throughout a gap.
enum Row {repeat, direct_switch, gap, uncertain_entry, terminal, opposite_entry};

template<bool up> Integer trace(Integer j, Integer g_value, Integer p, Integer z_floor) {
    const Integer j2 = product<up>(j,j);
    const Integer g2p = product<up>(product<up>(g_value,g_value),p);
    const Integer at_one = quotient<up>(Wide(j2)+g2p, 2);
    const Integer at_floor = divide<up>(j2+product<up>(g2p,z_floor), Q+z_floor);
    if constexpr (up) return std::max(at_one, at_floor);
    return std::min(at_one, at_floor);
}

struct Bound {
    bool impossible;
    Interval multiplier;
};

Bound bound(const std::array<Row,26>& rows) {
    std::array<Interval,27> ratio;
    ratio[0] = {3*Q/4, 4*Q/3+1};
    for (int i = 0; i < 26; ++i) {
        const bool is_gap = rows[i] == gap;
        ratio[i+1] = {
            product<false>(ratio[i].lo, is_gap ? c_min : side_ratio_min),
            product<true>(ratio[i].hi, is_gap ? c_max : side_ratio_max)
        };
    }
    ratio[26] = intersect(ratio[26], ratio[0]);
    for (int i = 25; i >= 0; --i) {
        const bool is_gap = rows[i] == gap;
        ratio[i] = intersect(ratio[i], {
            divide<false>(ratio[i+1].lo, is_gap ? c_max : side_ratio_max),
            divide<true>(ratio[i+1].hi, is_gap ? c_min : side_ratio_min)
        });
    }
    std::array<Interval,27> p;
    for (int i = 0; i <= 26; ++i) {
        if (empty(ratio[i])) return {true, {0,0}};
        p[i] = {angular_share<false>(ratio[i].lo), angular_share<true>(ratio[i].hi)};
    }

    State phase{{t_floor,M}, {h_floor,H}};
    Interval multiplier{};
    for (int pass = 0; pass < 2; ++pass) {
        State state = phase;
        Interval current{prefactor_min,prefactor_max};
        for (int i = 0; i < 26; ++i) {
            const auto row = rows[i];
            const bool is_gap = row == gap;
            if (row == terminal) {
                state.t.lo = std::max(state.t.lo, terminal_t);
                state.h.lo = std::max(state.h.lo, terminal_h);
                if (empty(state.t) || empty(state.h)) return {true, {0,0}};
            }

            Interval j = state.t;
            Interval g_value = state.h;
            if (!is_gap) {
                Interval signed_h = state.h;
                if (row == direct_switch || row == terminal || row == opposite_entry)
                    signed_h = {-state.h.hi, -state.h.lo};
                if (row == uncertain_entry) signed_h = {-state.h.hi, state.h.hi};
                current.lo = product<false>(current.lo, Q+product<false>(
                    signed_h.lo >= 0 ? e_min : e_max, signed_h.lo));
                current.hi = product<true>(current.hi, Q+product<true>(
                    signed_h.hi >= 0 ? e_max : e_min, signed_h.hi));
                j = {g<false>(e_min,state.t.lo), g<true>(e_max,state.t.hi)};
                g_value = {g<false>(e_min,signed_h.lo), g<true>(e_max,signed_h.hi)};
            }
            assert(j.lo >= 0 && g_value.lo >= 0);
            const Integer z_floor = is_gap ? 2*c_min-Q : side_z_floor;
            state = {
                {trace<false>(j.lo,g_value.lo,p[i+1].lo,z_floor),
                 std::min(M,trace<true>(j.hi,g_value.hi,p[i+1].hi,z_floor))},
                {product<false>(j.lo,g_value.lo), std::min(H,product<true>(j.hi,g_value.hi))}
            };
            if (empty(state.t) || empty(state.h)) return {true, {0,0}};
        }
        phase = {intersect(phase.t, state.t), intersect(phase.h, state.h)};
        multiplier = pass == 0 ? current : intersect(multiplier,current);
        if (empty(phase.t) || empty(phase.h) || empty(multiplier)) return {true, {0,0}};
    }
    return {false,multiplier};
}

template<std::size_t count, typename Visit>
void compositions(std::array<int,count>& values, int remain, std::size_t at, const Visit& visit) {
    if (at+1 == count) {
        values[at] = remain;
        visit(values);
        return;
    }
    for (int value = 1; value <= remain-int(count-at-1); ++value) {
        values[at] = value;
        compositions(values, remain-value, at+1, visit);
    }
}

struct Counts {
    Integer tested = 0;
    Integer empty_boxes = 0;
    Integer below = 0;
    Integer above = 0;
    Integer open = 0;
    Integer largest_upper = 0;
    Integer largest_excluded_upper = 0;
    std::array<Row,26> extremizer{};
};

void record(Counts& counts, const std::array<Row,26>& rows, Bound result) {
    ++counts.tested;
    if (result.impossible) {
        ++counts.empty_boxes;
        return;
    }
    if (result.multiplier.hi > counts.largest_upper) {
        counts.largest_upper = result.multiplier.hi;
        counts.extremizer = rows;
    }
    if (result.multiplier.hi < Q) {
        ++counts.below;
        counts.largest_excluded_upper = std::max(counts.largest_excluded_upper, result.multiplier.hi);
    } else if (result.multiplier.lo > Q) {
        ++counts.above;
    } else {
        ++counts.open;
    }
}

void print(const Counts& c) {
    std::cout << "{\"tested\":" << c.tested << ",\"empty\":" << c.empty_boxes
              << ",\"below\":" << c.below << ",\"above\":" << c.above << ",\"open\":" << c.open
              << ",\"max_hi_grid\":" << c.largest_upper
              << ",\"max_excluded_hi_grid\":" << c.largest_excluded_upper << ",\"max_hi_profile\":\"";
    for (Row row : c.extremizer) std::cout << "RDGATO"[row];
    std::cout << "\"}";
}

std::string canonical_word(const std::array<Row,26>& rows) {
    char side = '2';
    std::string word;
    for (Row row : rows) {
        assert(row != uncertain_entry);
        if (row == gap) {
            word += '3';
        } else {
            if (row == direct_switch || row == terminal || row == opposite_entry)
                side = side == '1' ? '2' : '1';
            word += side;
        }
    }
    assert(word.substr(23) == "132");
    return word;
}

int main() {
    assert(0 < e_min && e_min < e_max && e_max < Q);
    assert(0 < t_floor && 0 < h_floor && H < M && M < e_min);
    assert(c_min < side_scale_floor && side_scale_floor < Q);
    assert(Q < side_ratio_min && side_ratio_min < side_ratio_max);
    assert(0 < side_z_floor && side_z_floor < Q);
    assert(9*c_max < 8*Q);

    std::array<Counts,4> relaxed{};
    Counts residual{};
    std::vector<std::string> unresolved;
    std::array<int,6> sides{};
    std::array<int,3> gaps{};
    compositions(sides,17,0,[&](const auto& lengths) {
        const auto k = std::count_if(lengths.begin(), lengths.end(), [](int n) { return n>1; });
        if (k>3) return;
        for (int switch1 = 1; switch1 < 6; ++switch1) {
            for (int switch2 = switch1+1; switch2 < 6; ++switch2) {
                compositions(gaps,8,0,[&](const auto& gap_lengths) {
                    std::array<Row,26> rows;
                    int next = 0;
                    for (int j = 1; j < lengths[0]; ++j) rows[next++] = repeat;
                    int gap_index = 0;
                    std::array<int,3> arbitrary_entries;
                    for (int streak = 1; streak < 6; ++streak) {
                        if (streak == switch1 || streak == switch2) {
                            rows[next++] = direct_switch;
                        } else {
                            for (int step = 0; step < gap_lengths[gap_index]; ++step)
                                rows[next++] = gap;
                            arbitrary_entries[gap_index++] = next;
                            rows[next++] = uncertain_entry;
                        }
                        for (int j = 1; j < lengths[streak]; ++j) rows[next++] = repeat;
                    }
                    rows[next++] = gap;
                    rows[next++] = terminal;
                    assert(next == 26 && gap_index == 3);
                    const auto result = bound(rows);
                    record(relaxed[k], rows, result);
                    if (k != 1 || result.impossible || result.multiplier.hi < Q
                        || result.multiplier.lo > Q) return;
                    for (int mask : {1,2,4,7}) {
                        for (int j = 0; j < 3; ++j) {
                            rows[arbitrary_entries[j]] =
                                (mask & (1<<j)) ? opposite_entry : repeat;
                        }
                        const auto signed_result = bound(rows);
                        record(residual, rows, signed_result);
                        if (!signed_result.impossible && signed_result.multiplier.lo <= Q
                            && Q <= signed_result.multiplier.hi)
                            unresolved.push_back(canonical_word(rows));
                    }
                });
            }
        }
    });
    assert(relaxed[1].tested == 1260 && relaxed[2].tested == 31500 && relaxed[3].tested == 189000);
    assert(residual.tested == 4*relaxed[1].open);
    assert(relaxed[2].below == relaxed[2].tested && relaxed[3].below == relaxed[3].tested);
    std::sort(unresolved.begin(), unresolved.end());
    assert(std::adjacent_find(unresolved.begin(), unresolved.end()) == unresolved.end());
    std::cout << "{\"grid\":" << Q << ",\"passes\":2,\"constants\":{"
        << "\"e_min\":" << e_min << ",\"e_max\":" << e_max << ",\"radial_floor\":" << radial_floor
        << ",\"side_z_floor\":" << side_z_floor << ",\"H\":" << H
        << ",\"t_floor\":" << t_floor << ",\"h_floor\":" << h_floor
        << ",\"prefactor_min\":" << prefactor_min << ",\"prefactor_max\":" << prefactor_max
        << "},\"relaxed_by_k\":[";
    for (int k = 1; k <= 3; ++k) {
        if (k>1) std::cout << ',';
        print(relaxed[k]);
    }
    std::cout << "],\"signed_residual_k1\":";
    print(residual);
    std::cout << ",\"unresolved_canonical_words\":[";
    bool first = true;
    for (const auto& word : unresolved) {
        if (!first) std::cout << ',';
        std::cout << '"' << word << '"';
        first = false;
    }
    std::cout << "]}\n";
}
