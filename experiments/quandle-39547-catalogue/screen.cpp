#include <algorithm>
#include <array>
#include <bit>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int max_order = 13;
using Table = std::array<unsigned char, max_order * max_order>;

void validate(const Table& table, int order, bool require_nonreductive) {
    bool nonreductive = false;
    const unsigned full = (1u << order) - 1;
    for (int x = 0; x < order; ++x) {
        const auto* left = &table[x * order];
        if (left[x] != x) throw std::runtime_error("idempotence");
        unsigned images = 0;
        for (int y = 0; y < order; ++y) {
            if (left[y] >= order) throw std::runtime_error("out of range");
            images |= 1u << left[y];
        }
        if (images != full) throw std::runtime_error("left translation not bijective");
    }
    for (int x = 0; x < order; ++x) {
        const auto* left = &table[x * order];
        for (int y = 0; y < order; ++y) {
            const auto* inner = &table[y * order];
            const auto* composed = &table[left[y] * order];
            if (require_nonreductive && !nonreductive)
                nonreductive = !std::equal(inner, inner + order, composed);
            for (int z = 0; z < order; ++z)
                if (left[inner[z]] != composed[left[z]])
                    throw std::runtime_error("left self-distributivity");
        }
    }
    if (require_nonreductive && !nonreductive)
        throw std::runtime_error("unexpected 2-reductive table");
}

struct Tree {
    std::string code;
    int height;
    int degree;
};

Tree tree(const Table& table, int order, unsigned carrier) {
    if (std::has_single_bit(carrier)) return {"10", 0, 0};
    std::vector<Tree> children;
    unsigned remaining = carrier;
    while (remaining) {
        unsigned orbit = remaining & -remaining;
        unsigned frontier = orbit;
        while (frontier) {
            const int y = std::countr_zero(frontier);
            frontier &= frontier - 1;
            unsigned images = 0;
            for (unsigned choices = carrier; choices; choices &= choices - 1) {
                const int x = std::countr_zero(choices);
                images |= 1u << table[x * order + y];
            }
            if (images & ~carrier) throw std::runtime_error("subquandle not closed");
            frontier |= images & ~orbit;
            orbit |= images;
        }
        if (orbit == carrier) return {"", -1, 0};
        auto child = tree(table, order, orbit);
        if (child.height < 0) return child;
        children.push_back(std::move(child));
        remaining &= ~orbit;
    }
    std::sort(children.begin(), children.end(), [](const Tree& lhs, const Tree& rhs) {
        return lhs.code < rhs.code;
    });
    Tree result{"1", 0, static_cast<int>(children.size())};
    for (const auto& child : children) {
        result.code += child.code;
        result.height = std::max(result.height, child.height + 1);
    }
    result.code += '0';
    return result;
}

struct Witness {
    long index;
    Table table;
};

struct Group {
    int height = 0;
    int degree = 0;
    long count = 0;
    std::vector<Witness> witnesses;
};

using Groups = std::map<std::string, Group>;

void add(Groups& groups, const Tree& shape, long index, const Table& table) {
    auto& group = groups[shape.code];
    group.height = shape.height;
    group.degree = shape.degree;
    ++group.count;
    if (group.witnesses.size() < 2) group.witnesses.push_back({index, table});
}

long singletons(const Groups& groups) {
    return std::count_if(groups.begin(), groups.end(), [](const auto& entry) {
        return entry.second.count == 1;
    });
}

bool read_table(Table& table, int order) {
    const auto size = static_cast<std::size_t>(order * order);
    const auto n = std::fread(table.data(), 1, size, stdin);
    if (std::ferror(stdin) || (n != 0 && n != size))
        throw std::runtime_error("binary input error or partial table");
    return n == size;
}

void controls() {
    Table first{}, second{};
    if (!read_table(first, 8) || !read_table(second, 8))
        throw std::runtime_error("missing control table");
    validate(first, 8, true);
    validate(second, 8, true);
    const auto a = tree(first, 8, 255);
    const auto b = tree(second, 8, 255);
    std::string expected = "10";
    for (int level = 0; level < 3; ++level) expected = "1" + expected + expected + "0";
    if (a.code != expected || b.code != expected || a.height != 3 || b.height != 3)
        throw std::runtime_error("unexpected control signatures");
    Groups full, leave_one_out;
    add(full, a, 1, first);
    add(full, b, 2, second);
    add(leave_one_out, a, 1, first);
    if (full.at(expected).count != 2 || singletons(full) != 0 ||
        leave_one_out.at(expected).count != 1 || singletons(leave_one_out) != 1)
        throw std::runtime_error("unexpected control singleton readout");
    add(leave_one_out, b, 2, second);
    if (leave_one_out.at(expected).count != 2 || singletons(leave_one_out) != 0 ||
        read_table(first, 8))
        throw std::runtime_error("control reinsertion or input check failed");
    std::cout << "control " << expected << " 2 1 2 0 1 0\n";
}

#include "catalogue.hpp"

void scan(int order, long expected, long expected_total, ZipMember& member) {
    Groups groups;
    CatalogueParser parser(member, order);
    auto generators = parser.groups();
    parser.begin_ids();
    long examined = 0;
    long total = 0;
    long in_tos = 0;
    long deep = 0;
    long abelian_groups = 0;
    for (std::size_t g = 0; g < generators.size(); ++g) {
        if (g) parser.next_group();
        const auto& gen = generators[g];
        if (abelian(gen)) {
            ++abelian_groups;
            parser.ids([&](std::uint64_t) { ++total; });
            continue;
        }
        const Folder folder(gen, order);
        parser.ids([&](std::uint64_t id) {
            ++total;
            ++examined;
            if (examined > expected) throw std::runtime_error("too many non-2-reductive tables");
            try {
                const auto table = folder.decode(id);
                validate(table, order, true);
                const auto shape = tree(table, order, (1u << order) - 1);
                if (shape.height >= 0) ++in_tos;
                if (shape.height >= 3) {
                    ++deep;
                    add(groups, shape, total, table);
                }
            } catch (const std::exception& error) {
                throw std::runtime_error("catalogue index " + std::to_string(total) +
                    " group " + std::to_string(g + 1) + " ID " + std::to_string(id) +
                    ": " + error.what());
            }
        });
    }
    parser.finish();
    if (examined != expected || total != expected_total)
        throw std::runtime_error("table-count mismatch: non-2-reductive " + std::to_string(examined)
                                 + " total " + std::to_string(total));
    std::cout << "summary " << order << ' ' << examined << ' ' << in_tos << ' '
              << deep << ' ' << groups.size() << ' ' << singletons(groups) << ' '
              << total << ' ' << generators.size() << ' ' << abelian_groups << '\n';
    for (const auto& [code, group] : groups) {
        std::cout << "tree " << code << ' ' << group.height << ' ' << group.degree << ' '
                  << group.count << '\n';
        for (const auto& witness : group.witnesses) {
            std::cout << "witness " << witness.index << ' ';
            for (int cell = 0; cell < order * order; ++cell)
                std::cout << "0123456789abc"[witness.table[cell]];
            std::cout << '\n';
        }
    }
}

int main(int argc, char** argv) {
    try {
        if (argc == 2 && std::string(argv[1]) == "control") {
            controls();
        } else if (argc == 9) {
            const int order = std::stoi(argv[1]);
            const long expected = std::stol(argv[2]);
            const long expected_total = std::stol(argv[3]);
            if (order < 9 || order > max_order || expected < 1 || expected_total < expected)
                throw std::runtime_error("unsupported order or expected count");
            ZipMember member(argv[4], std::stoull(argv[5]), std::stoull(argv[6]),
                             std::stoull(argv[7]), std::stoul(argv[8]));
            scan(order, expected, expected_total, member);
        } else {
            throw std::runtime_error("expected control, or order, counts, and ZIP member location");
        }
        return EXIT_SUCCESS;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return EXIT_FAILURE;
    }
}
