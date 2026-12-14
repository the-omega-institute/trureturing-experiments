// The archived main relies on the implicit return value of the entry point.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main r518_search_main
#include "search.cpp"
#undef main
#pragma GCC diagnostic pop

// Recheck the self-map on each archived box and bound its derivative
// in the sup norm scaled by the four box widths.
int main() {
    int ordinal;
    std::string word;
    while (std::cin >> ordinal >> word) {
        Box box;
        for (auto& axis : box) {
            std::cin >> axis.lo >> axis.hi;
            assert(std::cin && !axis.empty());
        }
        assert(box[R].width() == 0);
        assert(c_min < box[C].lo && box[C].hi < c_max);
        const auto model = linearize(parse_word(word), box);
        Int inward = std::numeric_limits<Int>::max();
        Int norm = 0;
        for (const int equation : equations) {
            const auto& row = model.jacobian[equation].derivative;
            assert(!row[equation].contains_zero());
            const Int pivot = row[equation].lo + row[equation].width()/2;
            const auto preconditioner = point(
                pivot > 0 ? round<false>(Wide(Q)*Q, pivot)
                          : -round<false>(Wide(Q)*Q, -Wide(pivot)));
            assert(!preconditioner.zero());
            auto image = model.center[equation] - preconditioner*model.value[equation];
            Wide weighted_sum = 0;
            for (const int axis : equations) {
                assert(box[axis].width() > 0);
                const auto identity = point(axis == equation ? Q : 0);
                const auto derivative = identity - preconditioner*row[axis];
                image = image + derivative*(box[axis]-model.center[axis]);
                const Int bound = std::max(-derivative.lo, derivative.hi);
                weighted_sum += Wide(bound)*box[axis].width();
            }
            inward = std::min({inward, image.lo-box[equation].lo,
                               box[equation].hi-image.hi});
            const Wide width = box[equation].width();
            norm = std::max(norm, static_cast<Int>((weighted_sum+width-1)/width));
        }
        assert(inward > 0 && norm < Q);
        std::cout << ordinal << '\t' << inward << '\t' << norm << '\n';
    }
    assert(std::cin.eof());
}
