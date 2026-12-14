// Refine only R518 leaves that touch a specified closed retention slab.
#define main residual_search_main
#include "search.cpp"
#undef main

void refine(int ordinal, int root, int leaf, const Word& word, Box box, int node, int depth) {
    auto failure = score(box);
    for (int pass = 0; !failure.reason && pass < 6; ++pass) {
        Box before = box;
        failure = contract(linearize(word, box), box);
        bool changed = false;
        for (int axis = 0; axis < Size; ++axis)
            changed |= box[axis].lo != before[axis].lo || box[axis].hi != before[axis].hi;
        if (!changed) break;
    }

    std::cout << ordinal << '\t' << root << '\t' << leaf << '\t' << node;
    if (failure.reason) {
        assert(failure.margin > 0);
        std::cout << '\t' << failure.reason << '\t' << failure.margin << '\n';
        return;
    }

    const Interval ratio = box[R];
    if (ratio.width() < 2 || depth == 14) {
        std::cout << "\topen";
        write_box(std::cout, box);
        std::cout << '\n';
        return;
    }
    const Int midpoint = ratio.lo + ratio.width() / 2;
    std::cout << "\tsplit\t" << midpoint;
    write_box(std::cout, box);
    std::cout << '\n';
    box[R].hi = midpoint;
    refine(ordinal, root, leaf, word, box, 2 * node, depth + 1);
    box[R] = {midpoint, ratio.hi};
    refine(ordinal, root, leaf, word, box, 2 * node + 1, depth + 1);
}

int main() {
    check_closed_boundaries();
    int ordinal, root, leaf;
    std::string word;
    while (std::cin >> ordinal >> root >> leaf >> word) {
        Box box;
        for (Interval& axis : box) {
            std::cin >> axis.lo >> axis.hi;
            assert(std::cin && !axis.empty());
        }
        refine(ordinal, root, leaf, parse_word(word), box, 1, 0);
    }
    assert(std::cin.eof());
}
