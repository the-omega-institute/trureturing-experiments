"use strict";

// Run with Node.js. Pass --eight-ninths to check the larger profile range and all nine basis tables.
// All powers in the determinant bound use exact integers.
import assert from "node:assert/strict";
const labels = 11;
const prime = 503; // Every relevant nonzero integer determinant has magnitude at most 500.
const ones = Array(labels).fill(1);
const shores = [];
function choose(indices, start) {
    if (indices.length === 5) {
        shores.push(indices);
        return;
    }
    for (let i = start; i <= labels - (5 - indices.length); ++i) {
        choose([...indices, i], i + 1);
    }
}
choose([], 0);
assert.equal(shores.length, 462);

const inverses = [0, 1];
for (let x = 2; x < prime; ++x) {
    inverses[x] = prime - Math.floor(prime / x) * inverses[prime % x] % prime;
}

function rankWithOnes(rows) {
    const pivots = [ones];
    let rank = 1;
    for (const shore of rows) {
        const row = Array(labels).fill(0);
        for (const i of shore) row[i] = 1;
        for (let j = 0; j < labels; ++j) {
            const pivot = row[j];
            if (pivot === 0) continue;
            if (!pivots[j]) {
                pivots[j] = row.map(x => x * inverses[pivot] % prime);
                ++rank;
                break;
            }
            for (let k = j; k < labels; ++k) {
                row[k] = (row[k] + prime * prime - pivot * pivots[j][k]) % prime;
            }
        }
        if (rank === labels) break;
    }
    return rank;
}

function shoreSum(profile, shore) {
    const [a, b, c, d, e] = shore;
    return profile[a] + profile[b] + profile[c] + profile[d] + profile[e];
}

// For S = 11 sum b_i^2 - (sum b_i)^2, the projected volume bound gives
// S (99 S)^9 <= 10 [10 (30 S - D^2)]^9. Record an inclusive range.
function allowedSquares(D, K, total) {
    let low = Infinity;
    let high = -1;
    for (let squares = Math.ceil(total * total / labels); squares <= K * total; ++squares) {
        const spread = BigInt(labels * squares - total * total);
        const residual = 30n * spread - BigInt(D * D);
        if (residual > 0n && spread * (99n * spread) ** 9n <= 10n * (10n * residual) ** 9n) {
            low = Math.min(low, squares);
            high = squares;
        }
    }
    return [low, high];
}

const extended = process.argv.slice(2).includes('--eight-ninths');
let fullProfiles = 0;
function enumerate(D, n) {
    const K = (D + 5 * n) / 14;
    const total = 5 * K - n;
    const [low, high] = allowedSquares(D, K, total);
    if (high < low) return 0;
    const profile = Array(labels).fill(0); // b_0 = 0. Fill the other ten in sorted order.
    let tested = 0;
    function fill(pos, floor, remaining, squares) {
        if (pos === labels) {
            if (remaining === 0 && low <= squares && squares <= high) {
                ++tested;
                // Two uncovered labels have the same column in the augmented matrix.
                if (profile[0] + profile[1] + profile[2] + profile[3] + profile[9] > K) return;
                const rows = shores.filter(s => shoreSum(profile, s) === K);
                if (rankWithOnes(rows) === labels) {
                    ++fullProfiles;
                    const weightNumerators = profile.map(b => (3 * D + n) / 14 - b);
                    if (extended) {
                        const entry = profiles.find(({weights, total}) => weights.every(
                            (weight, i) => 2 * D * weight === total * weightNumerators[i]));
                        assert.ok(entry, 'unexpected full-rank profile');
                        ++entry.seen;
                    } else if (D === 37 * n) {
                        assert.deepEqual(profile, [0,0,0,0,1,1,1,2,3,3,3].map(b => b*n));
                    } else {
                        assert.equal(D, 23*n);
                        const patterns = [[10,10,10,10,10,8,8,8,6,6,6],
                                          [10,10,10,10,8,8,8,8,8,6,6],
                                          [10,10,10,9,9,8,8,7,7,7,7]];
                        assert.ok(patterns.some(ws => ws.every((x,i) => 2*D*x === 92 * weightNumerators[i])));
                    }
                }
            }
            return;
        }
        const slots = labels - pos;
        if (remaining < slots * floor || remaining > slots * K) return;
        // The minimum comes from entries differing by at most one. The maximum
        // puts as much mass as possible at K, with the remaining entries at floor.
        const mean = Math.floor(remaining / slots);
        const extra = remaining % slots;
        const minimum = slots * mean * mean + extra * (2 * mean + 1);
        if (squares + minimum > high) return;
        let maximum = slots * floor * floor;
        if (floor < K) {
            const excess = remaining - slots * floor;
            const packed = Math.floor(excess / (K - floor));
            const rest = excess % (K - floor);
            maximum += packed * (K * K - floor * floor) + rest * (2 * floor + rest);
        }
        if (squares + maximum < low) return;
        for (let value = Math.max(floor, remaining - (slots - 1) * K); value <= mean; ++value) {
            profile[pos] = value;
            fill(pos + 1, value, remaining - value, squares + value * value);
        }
    }
    fill(1, 0, total, 0);
    return tested;
}

// The two entries without basis counts use the cross-group distance estimates in the text.
const profiles = [
    {total: 46, weights: [5, 5, 5, 5, 4, 4, 4, 4, 4, 3, 3], expected: 13, seen: 0, bases: null},
    {total: 46, weights: [5, 5, 5, 5, 5, 4, 4, 4, 3, 3, 3], expected: 17, seen: 0, bases: null},
    {total: 64, weights: [7, 7, 7, 6, 6, 6, 5, 5, 5, 5, 5], expected: 4, seen: 0, bases: [43758, 2025]},
    {total: 64, weights: [7, 7, 7, 7, 6, 6, 6, 5, 5, 4, 4], expected: 11, seen: 0, bases: [5852925, 1903968]},
    {total: 64, weights: [7, 7, 7, 7, 6, 6, 6, 6, 4, 4, 4], expected: 13, seen: 0, bases: [346104, 132624]},
    {total: 74, weights: [8, 8, 8, 8, 7, 7, 7, 6, 5, 5, 5], expected: 9, seen: 0, bases: [31824, 11784]},
    {total: 82, weights: [9, 9, 9, 8, 8, 7, 7, 7, 6, 6, 6], expected: 5, seen: 0, bases: [43758, 5184]},
    {total: 82, weights: [9, 9, 9, 9, 8, 8, 7, 7, 6, 5, 5], expected: 9, seen: 0, bases: [735471, 183456]},
    {total: 92, weights: [10, 10, 10, 9, 9, 8, 8, 7, 7, 7, 7], expected: 3, seen: 0, bases: [3003, 384]},
    {total: 100, weights: [11, 11, 11, 10, 10, 9, 9, 8, 7, 7, 7], expected: 6, seen: 0, bases: [19448, 1296]},
    {total: 118, weights: [13, 13, 13, 12, 12, 11, 11, 9, 8, 8, 8], expected: 6, seen: 0, bases: [1001, 144]}
];
let tested = 0;
for (let D = 1; D <= 500; ++D) {
    for (let n = 1; (extended ? 9 : 16) * n < D; ++n) {
        if ((D + 5 * n) % 14 === 0) tested += enumerate(D, n);
    }
}
assert.equal(tested, extended ? 1369732001 : 47293768);
assert.equal(fullProfiles, extended ? 96 : 42);
if (extended) for (const entry of profiles) assert.equal(entry.seen, entry.expected);

// At the endpoint the weights have common denominator 74. The ten listed
// shores each have weight 37/74. Their indicators and the constant row are independent.
const numerators = [8, 8, 8, 8, 7, 7, 7, 6, 5, 5, 5];
const witness = [
    [1,2,3,4,9], [1,2,3,4,10], [1,2,3,4,11], [1,2,3,5,8], [1,2,3,6,8],
    [1,2,3,7,8], [1,2,4,5,8], [1,2,5,6,7], [1,3,4,5,8], [2,3,4,5,8],
].map(s => s.map(i => i - 1));
assert.equal(numerators.reduce((a, b) => a + b), 74);
assert.ok(witness.every(s => shoreSum(numerators, s) === 37));
assert.equal(new Set(witness.flat()).size, labels);
assert.equal(rankWithOnes(witness), labels);

// Fraction-free Gauss-Jordan elimination on [A | I], with rows (1, s_i) in A.
// The final right block is d A^{-1}. Used pivot columns can be discarded.
function inverseColumns(selected, weights, denominator) {
    const size = labels;
    const rows = Array.from({length: size}, (_, i) => [
        1n, ...selected.map(shore => shore.includes(i) ? 1n : -1n),
        ...ones.map((_, j) => i === j ? 1n : 0n)
    ]);
    let previous = 1n;
    for (let col = 0; col < size; ++col) {
        const idx = rows.findIndex((row, i) => i >= col && row[col] !== 0n);
        if (idx < 0) return null;
        [rows[col], rows[idx]] = [rows[idx], rows[col]];
        const pivot = rows[col][col];
        for (let i = 0; i < size; ++i) {
            if (i === col) continue;
            const multiplier = rows[i][col];
            // Earlier pivot columns are no longer needed.
            for (let j = col + 1; j < 2 * size; ++j) {
                rows[i][j] = (pivot * rows[i][j] - multiplier * rows[col][j]) / previous;
            }
            rows[i][col] = 0n;
        }
        previous = pivot;
    }
    const factor = previous < 0n ? -1n : 1n;
    const den = previous * factor;
    const cols = weights.map((weight, i) => {
        assert.equal(rows[0][size + i] * factor * denominator, den * BigInt(weight));
        return rows.slice(1).map(row => row[size + i] * factor);
    });
    // Verify the solved system against every original row and right-hand side.
    for (let j = 0; j < size; ++j) {
        const first = rows[0][size + j] * factor;
        for (let i = 0; i < size; ++i) {
            const value = selected.reduce((sum, shore, k) =>
                sum + (shore.includes(i) ? cols[j][k] : -cols[j][k]), first);
            assert.equal(value, i === j ? den : 0n);
        }
    }
    return {den, cols};
}

// The common denominator for the column coordinates is den. Multiplying their
// projections by scale also clears every weight and the half-slack below.
function excludesRadius(selected, weights, total, {den, cols}, gapNum, gapDen) {
    const abs = x => x < 0n ? -x : x;
    const norm = v => v.reduce((sum, x) => sum + abs(x), 0n);
    const maximum = (a, b) => a > b ? a : b;
    const minimum = (a, b) => a < b ? a : b;
    const numerators = weights.map(BigInt);
    const heavy = numerators.filter(x => x === numerators[0]).length;
    const cap = total - numerators[0]; // The weight cap is cap / total.
    assert.ok(gapNum > 0n);
    const norms = cols.map(norm);
    const costNum = total * norms.reduce(maximum);
    const costDen = numerators.reduce(minimum) * den;
    assert.ok(costNum > costDen);
    for (let j = 0; j < heavy; ++j) {
        const upper = cap * costDen * gapDen + total * (costNum - costDen) * gapNum;
        if (norms[j] * total * costDen * gapDen >= upper * den) return true;
        for (let k = 0; k < j; ++k) {
            const distance = norm(cols[j].map((x, i) => x - cols[k][i]));
            if (distance * costDen * gapDen >= den * (costDen * gapDen + 2n * costNum * gapNum)) return true;
        }
    }

    if (!extended) return false;

    const gcd = (a, b) => b === 0n ? a : gcd(b, a % b);
    const scale = 2n * numerators.reduce((a, b) => a / gcd(a, b) * b, 1n);
    const unit = den * scale;
    const sign = x => x > 0n ? 1n : x < 0n ? -1n : 0n;
    const dot = (a, b) => a.reduce((sum, x, i) => sum + x * b[i], 0n);
    function project(mask, penaltyLabel = -1) {
        return cols.map((col, i) => (2n * dot(mask, col) - (i === penaltyLabel ? den : 0n))
            * (total * scale / (2n * numerators[i])));
    }
    function without(values, index, reduce) {
        return values.filter((_, i) => i !== index).reduce(reduce);
    }
    // Necessary inequality: excess + slope * delta <= 0. The hypothesis
    // The proposed radius places delta in [0, gapNum / gapDen), with an open right end.
    function impossible(excess, slope) {
        if (slope >= 0n) return excess > 0n;
        return excess * gapDen + slope * gapNum >= 0n;
    }
    for (let j = 0; j < heavy; ++j) {
        const projection = project(cols[j].map(sign));
        const excess = total * scale * norms[j] - cap * unit;
        if (impossible(excess, total * (unit + without(projection, j, minimum)))) return true;
        for (let k = 0; k < j; ++k) {
            const difference = cols[j].map((x, i) => x - cols[k][i]);
            const values = project(difference.map(sign));
            if (impossible(scale * norm(difference) - unit,
                           without(values, j, minimum) - without(values, k, maximum))) return true;
        }
    }
    // Compare a lighter contact with the heavy contacts coordinate by coordinate.
    // Coordinates assigned to different contacts are disjoint. Each used
    // contact j costs at most half of the directed slack from label to j.
    for (let label = heavy; label < labels; ++label) {
        const masks = Array.from({length: heavy}, () => Array(selected.length).fill(0n));
        selected.forEach((shore, k) => {
            const positive = shore.includes(label);
            const side = positive ? 1n : -1n;
            let best = 0n;
            let chosen = -1;
            for (let j = 0; j < heavy; ++j) {
                const value = side * cols[j][k];
                if (shore.includes(j) === positive && value > best) {
                    best = value;
                    chosen = j;
                }
            }
            if (chosen >= 0) masks[chosen][k] = side;
        });
        let intercept = 0n;
        let slope = unit;
        for (const [j, mask] of masks.entries()) {
            if (!mask.some(x => x !== 0n)) continue;
            intercept += scale * dot(mask, cols[j]);
            slope += without(project(mask, label), j, minimum);
        }
        if (impossible(total * intercept - cap * unit, total * slope)) return true;
    }
    return false;
}

// Test every eligible basis. A uniform upper bound must exclude the radius on each one.
function verifyContactBases({weights, total, bases}, gapNum, gapDen, expectedShores) {
    const legal = shores.filter(s => 2 * shoreSum(weights, s) === total);
    // Coverage forces the unique shore incident to any label of degree one.
    const degrees = weights.map((_, i) => legal.filter(s => s.includes(i)).length);
    const forced = legal.filter(s => s.some(i => degrees[i] === 1));
    const optional = legal.filter(s => !forced.includes(s));
    if (expectedShores) assert.deepEqual([forced.length, optional.length], expectedShores);
    const selected = [...forced];
    let checked = 0;
    let nonsingular = 0;
    function choose(start) {
        if (selected.length === 10) {
            ++checked;
            const inverse = inverseColumns(selected, weights, BigInt(total));
            if (inverse) {
                ++nonsingular;
                assert.ok(excludesRadius(selected, weights, BigInt(total), inverse, gapNum, gapDen),
                          'a full-rank basis survived the contact constraints');
            }
            return;
        }
        const needed = 10 - selected.length;
        for (let i = start; i <= optional.length - needed; ++i) {
            selected.push(optional[i]);
            choose(i + 1);
            selected.pop();
        }
    }
    choose(0);
    assert.deepEqual([checked, nonsingular], bases);
}

if (extended) {
    for (const entry of profiles) {
        if (!entry.bases) continue;
        // 1 - m - 8/9 = (total - 9 * heaviest numerator) / (9 * total).
        verifyContactBases(entry, BigInt(entry.total - 9 * entry.weights[0]), BigInt(9 * entry.total));
    }
    console.log(tested, 'integer profiles, 96 full-rank profiles and nine contact-basis tables verified');
} else {
    verifyContactBases(profiles.find(entry => entry.total === 74), 2n, 1295n, [3, 18]);
    verifyContactBases(profiles.find(entry => entry.total === 92), 1n, 1472n, [0, 15]);
    console.log(tested, 'integer profiles in the open range, both inverse-matrix checks verified');
}
