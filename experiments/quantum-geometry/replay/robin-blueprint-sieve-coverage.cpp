// Optional full coverage replay for raw blueprint digits 0 and 21.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <string_view>
#include <vector>

using Word = std::uint64_t;
constexpr int classes = 63;
constexpr Word row_bits = 63ULL * 63 * 63 * 63 * 63;
constexpr Word modulus = classes * row_bits;
constexpr Word row_words = (row_bits + 63) / 64;
constexpr Word stride = row_words + 1;  // A zero word after each row for cross-word reads.
constexpr Word tail_mask = (Word{1} << (row_bits % 64)) - 1;

// Read 64 consecutive bits in the circular row from the given bit position.
// Clearing the unused bits of the last word makes the wrap additive via OR.
Word circular_word(const Word* source, Word position) {
    Word index = position / 64;
    unsigned offset = position % 64;
    Word bits = source[index] >> offset;
    if (offset != 0) {
        bits |= source[index + 1] << (64 - offset);
    }
    Word before_wrap = row_bits - position;
    if (before_wrap < 64) {
        bits |= source[0] << before_wrap;
    }
    return bits;
}

int main(int argc, char** argv) {
    const bool mirror = argc == 2 && std::string_view(argv[1]) == "--mirror";
    if (argc != 1 && !mirror) {
        std::cerr << "Usage: robin-blueprint-sieve-coverage [--mirror]\n";
        return 2;
    }
    // Row r and bit k encode residue 63*k + r%63. In mirror mode r also
    // records the number of corner frames modulo 126, hence its parity.
    const int rows = mirror ? 2 * classes : classes;
    std::vector<Word> table((rows + 1) * stride);
    Word* saved_last = table.data() + rows * stride;
    table[0] = 1;
    constexpr Word address_modulus = 21 * modulus;
    constexpr Word inverse_base = (3 * address_modulus + 1) / 64;
    static_assert(64 * inverse_base % address_modulus == 1);
    constexpr std::array<Word, 3> terminals = {20, 41, 62};
    std::array<int, 3> last_missing{};
    Word sentinel = 1;
    Word weight = 1;
    std::vector<bool> full(rows);
    const int last_depth = mirror ? 139 : 78;
    for (int depth = 1; depth <= last_depth; ++depth) {
        if (depth >= rows) {
            std::copy_n(table.data() + (rows - 1) * stride, row_words, saved_last);
        }
        bool last_was_full = full[rows - 1];
        Word missing = 0;
        Word first_missing = mirror ? 2 * modulus : modulus;
        // Adding 64^(depth-1) advances the row by one since 64 = 1 mod 63.
        // Descending row order keeps each predecessor at the previous depth.
        for (int r = std::min(depth, rows - 1); r >= 0; --r) {
            if (full[r]) {
                continue;
            }
            bool source_full = r == 0 ? last_was_full : full[r - 1];
            if (source_full) {
                full[r] = true;
                continue;
            }
            Word* dest = table.data() + r * stride;
            const Word* source = r == 0 ? saved_last : dest - stride;
            Word shift = weight / classes + (r % classes == 0);
            Word position = (row_bits - shift % row_bits) % row_bits;
            Word gaps = 0;
            for (Word i = 0; i < row_words; ++i) {
                dest[i] |= circular_word(source, position);
                Word valid = i + 1 == row_words ? tail_mask : ~Word{0};
                dest[i] &= valid;
                Word absent = valid & ~dest[i];
                if (depth >= classes && absent != 0) {
                    gaps += std::popcount(absent);
                    Word k = 64 * i + std::countr_zero(absent);
                    Word residue = classes * k + r % classes;
                    Word index = mirror ? 2 * residue + (r % 2) : residue;
                    first_missing = std::min(first_missing, index);
                }
                position += 64;
                if (position >= row_bits) {
                    position -= row_bits;
                }
            }
            full[r] = depth >= classes && gaps == 0;
            missing += gaps;
        }
        weight = 64 * weight % modulus;
        if (mirror) {
            if (depth >= rows) {
                std::cout << "depth " << depth << " missing joint states " << missing;
                if (missing != 0) {
                    std::cout << " least residue " << first_missing / 2
                              << " corner parity " << first_missing % 2;
                }
                std::cout << std::endl;
                if (depth == 138 && (missing != 46 || first_missing != 2ULL * 1353502212)) {
                    return 1;
                }
                if (missing == 0) {
                    return depth == 139 ? 0 : 1;
                }
            }
            continue;
        }
        // Prefix addresses are sentinel + 21*s, with s in the current table.
        sentinel = 64 * sentinel % address_modulus;
        for (unsigned i = 0; i < terminals.size(); ++i) {
            Word parent = address_modulus - terminals[i] * inverse_base % address_modulus;
            Word difference = (parent + address_modulus - sentinel) % address_modulus;
            if (difference % 21 != 0) {
                return 1;
            }
            Word target = difference / 21;
            Word r = target % classes;
            Word k = target / classes;
            if (!full[r] && ((table[r * stride + k / 64] >> (k % 64)) & 1) == 0) {
                last_missing[i] = depth;
            }
        }
        if (depth >= 77) {
            std::cout << "depth " << depth << " missing " << missing;
            if (missing != 0) {
                std::cout << " least missing " << first_missing;
            }
            std::cout << '\n';
            if ((depth == 77 && (missing != 7774736 || first_missing != 4732)) ||
                (depth == 78 && missing != 0)) {
                return 1;
            }
        }
    }
    if (mirror) {
        return 1;
    }
    for (unsigned i = 0; i < terminals.size(); ++i) {
        std::cout << "terminal " << terminals[i] << " eventually always reached from "
                  << last_missing[i] + 1 << '\n';
        if (last_missing[i] != 63) {
            return 1;
        }
    }
}
