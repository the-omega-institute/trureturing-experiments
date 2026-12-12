#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace {
using Integer = std::uint64_t;

constexpr unsigned max_supported_depth = 17;
constexpr unsigned max_shards = 32;
constexpr unsigned max_prime_limit = 56'189'340;

unsigned read_unsigned(std::string_view input) {
    unsigned value = 0;
    const auto result = std::from_chars(input.data(), input.data() + input.size(), value);
    if (result.ec != std::errc{} || result.ptr != input.data() + input.size()) {
        throw std::runtime_error("expected an unsigned integer");
    }
    return value;
}

Integer max_norm(unsigned depth) {
    return ((Integer{1} << (2 * depth)) + 2) / 3;
}

unsigned deadline(unsigned prime, unsigned depth_cap) {
    unsigned depth = 0;
    const Integer threshold = 3 * Integer{prime} - 2;
    for (Integer power = 1; power < threshold; power *= 4) {
        ++depth;
    }
    return std::min(depth + 4, depth_cap);
}

struct Vertex {
    unsigned x;
    unsigned y;
    unsigned z;
};

Vertex operator+(Vertex a, Vertex b) {
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}

Integer norm(Vertex p) {
    return Integer{p.x} * p.x + Integer{p.y} * p.y + Integer{p.z} * p.z;
}

using Cell = std::array<Vertex, 3>;

class NormBitmap {
public:
    explicit NormBitmap(Integer cap) : words_(index(cap) / 64 + 1, 0), cap_(cap) {}

    void insert(Integer value) {
        const auto residue = value % 4;
        if (value > cap_ || (residue != 1 && residue != 2)) {
            throw std::runtime_error("subdivision violated the norm bound or residue condition");
        }
        const auto bit = index(value);
        words_[bit / 64] |= Integer{1} << (bit % 64);
    }

    void include(const NormBitmap& previous) {
        for (std::size_t i = 0; i < previous.words_.size(); ++i) {
            words_[i] |= previous.words_[i];
        }
    }

    bool has_multiple(unsigned prime) const {
        for (Integer candidate = prime; candidate <= cap_; candidate += prime) {
            if (const auto residue = candidate % 4; residue == 1 || residue == 2) {
                const auto bit = index(candidate);
                if ((words_[bit / 64] & (Integer{1} << (bit % 64))) != 0) {
                    return true;
                }
            }
        }
        return false;
    }

private:
    // Each block of four integers contributes the slots for residues one and two.
    static Integer index(Integer value) {
        return 2 * (value / 4) + (value % 4 == 2);
    }

    std::vector<Integer> words_;
    Integer cap_;
};

class Enumeration {
public:
    Enumeration(unsigned depth_cap, unsigned shard_count, unsigned shard)
        : depth_cap_(depth_cap), split_depth_(std::min(4U, depth_cap - 1)),
          shard_count_(shard_count), shard_(shard) {
        for (unsigned depth = 0; depth <= depth_cap; ++depth) {
            norms_.emplace_back(max_norm(depth));
        }
        norms_[0].insert(1);
        visit(Cell{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}, 0, 0);
        for (unsigned depth = 1; depth <= depth_cap; ++depth) {
            norms_[depth].include(norms_[depth - 1]);
        }
    }

    bool covers(unsigned prime) const {
        return norms_[deadline(prime, depth_cap_)].has_multiple(prime);
    }

    unsigned prefixes() const { return prefixes_; }
    unsigned assigned_prefixes() const { return assigned_prefixes_; }

private:
    void visit(const Cell& cell, unsigned depth, unsigned corner_labels) {
        if (depth == split_depth_) {
            if (prefixes_++ % shard_count_ != shard_) {
                return;
            }
            ++assigned_prefixes_;
        }
        // Index each midpoint by the opposite corner. Both child rules then
        // commute with simultaneous relabeling of coordinates and corners.
        const auto& [a, b, c] = cell;
        const Cell middle = {b + c, c + a, a + b};
        for (const auto& midpoint : middle) {
            norms_[depth + 1].insert(norm(midpoint));
        }
        if (depth + 1 == depth_cap_) {
            return;
        }

        visit(middle, depth + 1, corner_labels);
        // Any unlabeled corner is equivalent to the first unused corner.
        const unsigned corner_count = std::min(3U, corner_labels + 1);
        for (unsigned corner = 0; corner < corner_count; ++corner) {
            Cell child = cell;
            for (unsigned j = 0; j < 3; ++j) {
                if (j != corner) {
                    child[j] = cell[corner] + cell[j];
                }
            }
            visit(child, depth + 1, std::max(corner_labels, corner + 1));
        }
    }

    unsigned depth_cap_;
    unsigned split_depth_;
    unsigned shard_count_;
    unsigned shard_;
    unsigned prefixes_ = 0;
    unsigned assigned_prefixes_ = 0;
    std::vector<NormBitmap> norms_;
};

std::vector<unsigned> primes_below(unsigned limit) {
    std::vector<bool> composite(limit);
    for (unsigned prime = 2; prime * prime < limit; ++prime) {
        if (!composite[prime]) {
            for (unsigned multiple = prime * prime; multiple < limit; multiple += prime) {
                composite[multiple] = true;
            }
        }
    }
    std::vector<unsigned> primes;
    for (unsigned n = 2; n < limit; ++n) {
        if (!composite[n]) {
            primes.push_back(n);
        }
    }
    return primes;
}

void write_shard(unsigned limit, unsigned depth_cap, unsigned shard_count,
                 unsigned shard, const char* path) {
    const Enumeration enumeration(depth_cap, shard_count, shard);
    const auto primes = primes_below(limit);
    std::vector<std::uint8_t> covered((primes.size() + 7) / 8, 0);
    unsigned positives = 0;
    for (std::size_t i = 0; i < primes.size(); ++i) {
        if (enumeration.covers(primes[i])) {
            covered[i / 8] |= 1U << (i % 8);
            ++positives;
        }
    }
    std::ofstream output(path, std::ios::binary);
    output << "octant-prime-depth-v1\n"
           << limit << ' ' << depth_cap << ' ' << shard_count << ' ' << shard << ' '
           << primes.size() << ' ' << enumeration.prefixes() << ' '
           << enumeration.assigned_prefixes() << '\n';
    output.write(reinterpret_cast<const char*>(covered.data()), covered.size());
    output.close();
    if (!output) {
        throw std::runtime_error("could not write the shard result");
    }
    std::cout << "Shard " << shard << " of " << shard_count << " covered "
              << positives << " of " << primes.size() << " primes using "
              << enumeration.assigned_prefixes() << " of " << enumeration.prefixes()
              << " prefixes\n";
}
}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 6) {
            std::cerr << "Usage: replay PRIME_LIMIT_EXCLUSIVE DEPTH_CAP SHARDS SHARD_INDEX OUTPUT\n";
            return 2;
        }
        const unsigned limit = read_unsigned(argv[1]);
        const unsigned depth_cap = read_unsigned(argv[2]);
        const unsigned shard_count = read_unsigned(argv[3]);
        const unsigned shard = read_unsigned(argv[4]);
        if (limit < 3 || limit > max_prime_limit ||
            depth_cap < 1 || depth_cap > max_supported_depth ||
            shard_count < 1 || shard_count > max_shards || shard >= shard_count) {
            throw std::runtime_error("invalid prime limit, depth cap or shard index");
        }
        write_shard(limit, depth_cap, shard_count, shard, argv[5]);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
