// Uses the checked catalogue decoder and a separate orbit partition routine.
#define main retained_screen_main
#include "screen.cpp"
#undef main

int root(const std::array<int, max_order>& parent, int x) {
    while (parent[x] != x) x = parent[x];
    return x;
}

Tree partition_tree(const Table& table, int order, unsigned carrier) {
    if (std::has_single_bit(carrier)) return {"10", 0, 0};

    std::array<int, max_order> parent{};
    std::iota(parent.begin(), parent.end(), 0);
    for (int x = 0; x < order; ++x) {
        if (!(carrier & (1u << x))) continue;
        for (int y = 0; y < order; ++y) {
            if (!(carrier & (1u << y))) continue;
            const int image = table[x * order + y];
            if (!(carrier & (1u << image))) throw std::runtime_error("orbit escaped");
            parent[root(parent, y)] = root(parent, image);
        }
    }

    std::array<unsigned, max_order> blocks{};
    for (int y = 0; y < order; ++y)
        if (carrier & (1u << y)) blocks[root(parent, y)] |= 1u << y;

    std::vector<std::string> child_codes;
    int height = 0;
    for (const auto block : blocks) {
        if (!block) continue;
        if (block == carrier) return {"", -1, 0};
        const auto child = partition_tree(table, order, block);
        if (child.height < 0) return child;
        height = std::max(height, child.height + 1);
        child_codes.push_back(child.code);
    }
    std::sort(child_codes.begin(), child_codes.end());
    std::string code = "1";
    for (const auto& child : child_codes) code += child;
    code += '0';
    return {code, height, static_cast<int>(child_codes.size())};
}

void census(int order, ZipMember& member) {
    CatalogueParser parser(member, order);
    const auto generators = parser.groups();
    parser.begin_ids();
    long entries = 0, abelian_entries = 0, abelian_groups = 0;
    long in_tos = 0, deep = 0;
    std::map<std::string, Group> counts;
    for (std::size_t index = 0; index < generators.size(); ++index) {
        if (index) parser.next_group();
        const auto& group = generators[index];
        if (abelian(group)) {
            ++abelian_groups;
            parser.ids([&](std::uint64_t) { ++entries; ++abelian_entries; });
            continue;
        }
        const Folder folder(group, order);
        parser.ids([&](std::uint64_t id) {
            ++entries;
            const auto shape = partition_tree(folder.decode(id), order, (1u << order) - 1);
            if (shape.height < 0) return;
            ++in_tos;
            if (shape.height < 3) return;
            ++deep;
            auto& entry = counts[shape.code];
            entry.height = shape.height;
            entry.degree = shape.degree;
            ++entry.count;
        });
    }
    parser.finish();

    std::cout << "summary " << order << ' ' << entries - abelian_entries << ' '
              << in_tos << ' ' << deep << ' ' << counts.size() << ' '
              << singletons(counts) << ' ' << entries << ' ' << generators.size()
              << ' ' << abelian_groups << '\n';
    for (const auto& [code, entry] : counts) {
        std::cout << "tree " << code << ' ' << entry.height << ' ' << entry.degree
                  << ' ' << entry.count << '\n';
    }
}

int main(int argc, char** argv) {
    if (argc != 7) return EXIT_FAILURE;
    try {
        const int order = std::stoi(argv[1]);
        if (order < 9 || order > max_order) return EXIT_FAILURE;
        ZipMember member(argv[2], std::stoull(argv[3]), std::stoull(argv[4]),
                         std::stoull(argv[5]), std::stoul(argv[6]));
        census(order, member);
        return EXIT_SUCCESS;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return EXIT_FAILURE;
    }
}
