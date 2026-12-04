"use strict";

// Run with Node.js. All powers in the determinant bound use exact integers.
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
                const rows = shores.filter(s => shoreSum(profile, s) === K);
                if (rankWithOnes(rows) === labels) {
                    ++fullProfiles;
                    const weightNumerators = profile.map(b => (3 * D + n) / 14 - b);
                    if (D === 37 * n) {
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

let tested = 0;
for (let D = 1; D <= 500; ++D) {
    for (let n = 1; 16 * n < D; ++n) {
        if ((D + 5 * n) % 14 === 0) tested += enumerate(D, n);
    }
}
assert.equal(tested, 47293768);
assert.equal(fullProfiles, 42);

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

// A positive radius R is feasible only if the inverse columns at maximal
// labels are close enough to actual contact points of norm R and diameter one.
function checkContactBases(weights, denominator, referenceNum, referenceDen, gapNum, gapDen,
                           forcedWeight, forcedCount, optionalCount, expectedSubsets, expectedBases) {
    const legal = shores.filter(s => 2 * shoreSum(weights, s) === denominator);
    const forced = legal.filter(s => s.some(i => weights[i] === forcedWeight));
    const optional = legal.filter(s => !forced.includes(s));
    assert.equal(forced.length, forcedCount);
    assert.equal(optional.length, optionalCount);
    const abs = x => x < 0n ? -x : x;
    const norm = v => v.reduce((a, x) => a + abs(x), 0n);
    const total = BigInt(denominator);
    const minWeight = BigInt(Math.min(...weights));
    let subsets = 0;
    let bases = 0;
    function check(selected) {
        ++subsets;
        const inverse = inverseColumns(selected, weights, total);
        if (!inverse) return;
        ++bases;
        const {den, cols} = inverse;
        const norms = cols.map(norm);
        const maxNorm = norms.reduce((a, b) => a > b ? a : b);
        // C = max ||z_i|| / min alpha. If the radius differs from its weight
        // cap by less than g, the norm and pair bounds are cap + (C-1)g and 1+2Cg.
        const costNum = total * maxNorm;
        const costDen = minWeight * den;
        assert.ok(costNum > costDen);
        for (let j = 0; j < weights.length && weights[j] === weights[0]; ++j) {
            const limitNum = referenceNum * costDen * gapDen +
                             referenceDen * (costNum - costDen) * gapNum;
            if (norms[j] * referenceDen * costDen * gapDen >= limitNum * den) return;
            for (let k = 0; k < j; ++k) {
                const distance = norm(cols[j].map((x, i) => x - cols[k][i]));
                if (distance * costDen * gapDen >= den * (costDen * gapDen + 2n * costNum * gapNum)) return;
            }
        }
        assert.fail('a full-rank basis survived all norm and distance tests');
    }
    function chooseOptional(start, selected) {
        if (selected.length === 10) {
            check(selected);
            return;
        }
        const needed = 10 - selected.length;
        for (let i = start; i <= optional.length - needed; ++i) {
            chooseOptional(i + 1, [...selected, optional[i]]);
        }
    }
    chooseOptional(0, forced);
    assert.equal(subsets, expectedSubsets);
    assert.equal(bases, expectedBases);
}
checkContactBases(numerators, 74, 33n,37n, 2n,1295n, 5, 3, 18, 31824, 11784);
checkContactBases([10,10,10,9,9,8,8,7,7,7,7], 92, 41n,46n, 1n,1472n, null, 0, 15, 3003, 384);
console.log(tested, 'integer profiles in the open range, both inverse-matrix checks verified');
