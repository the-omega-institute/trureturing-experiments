#include <cstdint>
#include <limits>
#include <numeric>
#include <unordered_set>
#include <zlib.h>

using Perm = std::array<unsigned char, max_order>;
using Generators = std::vector<Perm>;

const Perm identity = [] {
    Perm p{};
    std::iota(p.begin(), p.end(), 0);
    return p;
}();

// Composition acts on points from right to left.
Perm compose(const Perm& p, const Perm& q) {
    Perm r{};
    for (int x = 0; x < max_order; ++x) r[x] = p[q[x]];
    return r;
}

Perm inverse(const Perm& p) {
    Perm q{};
    for (int x = 0; x < max_order; ++x) q[p[x]] = x;
    return q;
}

bool commutes(const Perm& p, const Perm& q) {
    for (int x = 0; x < max_order; ++x)
        if (p[q[x]] != q[p[x]]) return false;
    return true;
}

bool abelian(const Generators& generators) {
    for (const auto& p : generators)
        for (const auto& q : generators)
            if (!commutes(p, q)) return false;
    return true;
}

struct Orbit {
    std::vector<int> points;
    std::array<Perm, max_order> transport;
};

Orbit orbit_of(const Generators& generators, int base) {
    Orbit result{};
    result.points.push_back(base);
    result.transport[base] = identity;
    unsigned seen = 1u << base;
    for (std::size_t i = 0; i < result.points.size(); ++i) {
        const int x = result.points[i];
        for (const auto& generator : generators) {
            const int y = generator[x];
            if (seen & (1u << y)) continue;
            seen |= 1u << y;
            result.points.push_back(y);
            result.transport[y] = compose(generator, result.transport[x]);
        }
    }
    return result;
}

std::vector<Orbit> orbits_of(const Generators& generators, int order) {
    std::vector<Orbit> result;
    unsigned seen = 0;
    for (int base = 0; base < order; ++base) {
        if (seen & (1u << base)) continue;
        result.push_back(orbit_of(generators, base));
        for (const int x : result.back().points) seen |= 1u << x;
    }
    return result;
}

// Sifting replaces each generator by a product with earlier accepted generators.
// The nonidentity residuals generate exactly the original group.
Generators stabilize(const Generators& generators, const Orbit& orbit, int order) {
    struct Slot {
        bool present = false;
        Perm inverse_residual{};
    };
    std::array<std::array<Slot, max_order>, max_order> slots{};
    std::array<Perm, max_order> undo{};
    Generators result;
    for (const int x : orbit.points) undo[x] = inverse(orbit.transport[x]);
    for (const int x : orbit.points) {
        for (const auto& generator : generators) {
            auto residual = compose(undo[generator[x]], compose(generator, orbit.transport[x]));
            for (int y = 0; y < order; ++y) {
                if (residual[y] == y) continue;
                auto& slot = slots[y][residual[y]];
                if (!slot.present) {
                    result.push_back(residual);
                    slot = {true, inverse(residual)};
                    break;
                }
                residual = compose(slot.inverse_residual, residual);
            }
        }
    }
    return result;
}

struct ChainLevel {
    int base;
    unsigned images;
    std::array<Perm, max_order> inverse_transport;
};

std::vector<ChainLevel> stabilizer_chain(Generators generators, int order) {
    std::vector<ChainLevel> chain;
    for (int base = 0; base < order && !generators.empty(); ++base) {
        const auto orbit = orbit_of(generators, base);
        if (orbit.points.size() == 1) continue;
        ChainLevel level{base, 0, {}};
        for (const int y : orbit.points) {
            level.images |= 1u << y;
            level.inverse_transport[y] = inverse(orbit.transport[y]);
        }
        chain.push_back(level);
        generators = stabilize(generators, orbit, order);
    }
    if (!generators.empty()) throw std::runtime_error("stabilizer chain failed");
    return chain;
}

bool contains(const std::vector<ChainLevel>& chain, Perm p) {
    for (const auto& level : chain) {
        const int image = p[level.base];
        if (!(level.images & (1u << image))) return false;
        p = compose(level.inverse_transport[image], p);
    }
    return p == identity;
}

Generators center(const Generators& stabilizer, int order) {
    // A central element belongs to the group, so it preserves each group
    // orbit. Equivariance determines its restriction from one image per orbit.
    const auto chain = stabilizer_chain(stabilizer, order);
    Generators candidates{identity};
    for (const auto& orbit : orbits_of(stabilizer, order)) {
        if (orbit.points.size() == 1) continue;
        Generators next;
        for (const int image : orbit.points) {
            auto restriction = identity;
            for (const int x : orbit.points) restriction[x] = orbit.transport[x][image];
            if (!std::all_of(stabilizer.begin(), stabilizer.end(), [&](const Perm& g) {
                    return commutes(restriction, g);
                }))
                continue;
            for (const auto& prefix : candidates) next.push_back(compose(prefix, restriction));
        }
        candidates = std::move(next);
    }
    std::erase_if(candidates, [&](const Perm& p) { return !contains(chain, p); });
    std::sort(candidates.begin(), candidates.end()); // GAP LtPerm
    if (candidates.empty() || candidates.front() != identity)
        throw std::runtime_error("stabilizer center lost identity");
    return candidates;
}

struct Folder {
    int order;
    std::vector<Orbit> orbits;
    std::vector<Generators> centers;
    std::vector<std::vector<Table>> translated_rows;
    std::uint64_t size = 1;

    Folder(const Generators& generators, int n) : order(n), orbits(orbits_of(generators, n)) {
        for (const auto& orbit : orbits) {
            auto& options = centers.emplace_back(center(stabilize(generators, orbit, n), n));
            if (size > std::numeric_limits<std::uint64_t>::max() / options.size())
                throw std::runtime_error("mixed-radix overflow");
            size *= options.size();
            auto& rows = translated_rows.emplace_back();
            for (const auto& choice : options) {
                auto& table = rows.emplace_back();
                for (const int x : orbit.points) {
                    const auto& t = orbit.transport[x];
                    const auto row = compose(t, compose(choice, inverse(t)));
                    std::copy_n(row.begin(), order, table.begin() + x * order);
                }
            }
        }
    }

    Table decode(std::uint64_t id) const {
        if (id == 0 || id > size) throw std::runtime_error("folder ID out of range");
        Table table{};
        --id;
        for (std::size_t i = orbits.size(); i-- > 0;) {
            const auto& options = translated_rows[i];
            const auto& rows = options[id % options.size()];
            id /= options.size();
            for (const int x : orbits[i].points)
                std::copy_n(rows.begin() + x * order, order, table.begin() + x * order);
        }
        return table;
    }
};

class ZipMember {
    FILE* archive;
    z_stream stream{};
    std::array<unsigned char, 65536> compressed{};
    std::array<unsigned char, 65536> decoded{};
    std::uint64_t left, remaining_size;
    const unsigned long expected_crc;
    unsigned long crc = crc32(0, nullptr, 0);
    std::size_t cursor = 0, available = 0;
    bool finished = false;

    void fill() {
        if (finished) return;
        if (!stream.avail_in && left) {
            const auto requested = std::min<std::uint64_t>(left, compressed.size());
            if (std::fread(compressed.data(), 1, requested, archive) != requested)
                throw std::runtime_error("truncated compressed ZIP member");
            left -= requested;
            stream.next_in = compressed.data();
            stream.avail_in = static_cast<unsigned>(requested);
        }
        stream.next_out = decoded.data();
        stream.avail_out = decoded.size();
        const int status = inflate(&stream, Z_NO_FLUSH);
        if (status != Z_STREAM_END && status != Z_OK)
            throw std::runtime_error("invalid member Deflate stream");
        cursor = 0;
        available = decoded.size() - stream.avail_out;
        if (available > remaining_size) throw std::runtime_error("member exceeds size");
        remaining_size -= available;
        crc = crc32(crc, decoded.data(), static_cast<unsigned>(available));
        if (status == Z_STREAM_END) {
            if (remaining_size || left || stream.avail_in || crc != expected_crc)
                throw std::runtime_error("ZIP member size or CRC-32 mismatch");
            finished = true;
        }
    }

public:
    ZipMember(const char* path, std::uint64_t start, std::uint64_t compressed_size,
              std::uint64_t size, unsigned long expected)
        : archive(std::fopen(path, "rb")), left(compressed_size), remaining_size(size),
          expected_crc(expected) {
        if (!archive) throw std::runtime_error("cannot open ZIP");
        if (fseeko(archive, static_cast<off_t>(start), SEEK_SET) ||
            inflateInit2(&stream, -MAX_WBITS) != Z_OK) {
            std::fclose(archive);
            throw std::runtime_error("cannot open Deflate member");
        }
    }

    ~ZipMember() {
        inflateEnd(&stream);
        std::fclose(archive);
    }

    int peek() {
        while (cursor == available && !finished) fill();
        if (cursor == available) return EOF;
        return decoded[cursor];
    }

    int get() {
        const int c = peek();
        if (c != EOF) ++cursor;
        return c;
    }
};

class CatalogueParser {
    ZipMember& input;
    int order;

    void space() {
        while (true) {
            const int c = input.peek();
            if (c == '#') {
                while (input.peek() != EOF && input.get() != '\n') {}
            } else if (c == '\\') {
                input.get();
                if (input.peek() == '\r') input.get();
                if (input.get() != '\n') throw std::runtime_error("bad GAP line continuation");
            } else if (c == ' ' || c == '\r' || c == '\n' || c == '\t') {
                input.get();
            } else {
                break;
            }
        }
    }

    void expect(std::string token) {
        space();
        for (const char c : token)
            if (input.get() != c) throw std::runtime_error("expected GAP token " + token);
    }

    bool take(int c) {
        space();
        if (input.peek() != c) return false;
        input.get();
        return true;
    }

    bool digit() {
        space();
        const int c = input.peek();
        return c >= '0' && c <= '9';
    }

    std::uint64_t number() {
        if (!digit()) throw std::runtime_error("expected GAP integer");
        std::uint64_t value = 0;
        while (digit()) {
            const auto d = static_cast<unsigned>(input.get() - '0');
            if (value > (std::numeric_limits<std::uint64_t>::max() - d) / 10)
                throw std::runtime_error("GAP integer overflow");
            value = value * 10 + d;
        }
        return value;
    }

    Perm permutation() {
        auto p = identity;
        unsigned used = 0;
        if (!take('(')) throw std::runtime_error("expected GAP permutation");
        do {
            if (take(')')) continue;
            std::vector<int> cycle;
            do {
                const auto point = number();
                if (point < 1 || point > static_cast<unsigned>(order) || (used & (1u << point)))
                    throw std::runtime_error("bad GAP cycle point");
                used |= 1u << point;
                cycle.push_back(static_cast<int>(point - 1));
            } while (take(','));
            expect(")");
            for (std::size_t i = 0; i < cycle.size(); ++i)
                p[cycle[i]] = cycle[(i + 1) % cycle.size()];
        } while (take('('));
        return p;
    }

public:
    CatalogueParser(ZipMember& member, int n) : input(member), order(n) {}

    std::vector<Generators> groups() {
        expect("LRQ.quandle_groups[" + std::to_string(order) + "]");
        expect(":=");
        expect("[");
        std::vector<Generators> result;
        do {
            expect("[");
            auto& group = result.emplace_back();
            if (take(']')) continue;
            do {
                group.push_back(permutation());
            } while (take(','));
            expect("]");
        } while (take(','));
        expect("]");
        expect(";");
        return result;
    }

    void begin_ids() {
        expect("LRQ.quandle_ids[" + std::to_string(order) + "]");
        expect(":=");
        expect("[");
    }

    template<typename UseId>
    void ids(UseId use_id) {
        expect("[");
        std::uint64_t id = 0;
        long index = 0;
        if (take(']')) return;
        do {
            const auto previous = id;
            const bool bound = digit();
            if (index % 100 == 0) {
                if (!bound) throw std::runtime_error("missing absolute GAP ID");
                id = number();
            } else {
                const auto delta = bound ? number() : 1;
                if (delta > std::numeric_limits<std::uint64_t>::max() - id)
                    throw std::runtime_error("GAP ID overflow");
                id += delta;
            }
            if (id <= previous) throw std::runtime_error("nonincreasing GAP ID");
            ++index;
            use_id(id);
            if (take(']')) {
                if (!bound) throw std::runtime_error("unbound last GAP ID");
                return;
            }
            expect(",");
        } while (true);
    }

    void next_group() { expect(","); }

    void finish() {
        expect("]");
        expect(";");
        space();
        if (input.peek() != EOF) throw std::runtime_error("trailing GAP input");
    }
};
