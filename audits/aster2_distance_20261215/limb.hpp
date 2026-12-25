#pragma once

#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

namespace pilot {

// Equal-weight three-point insertion. The input is a symmetric distance matrix.
inline Tree limb(const Matrix& d, std::uint64_t seed) {
    const size_t n = d.size();
    if (n < 2) throw std::invalid_argument("limb requires at least two taxa");
    for (auto const& row : d)
        if (row.size() != n) throw std::invalid_argument("limb requires a square matrix");

    std::mt19937_64 rng(seed);
    List order(n);
    std::iota(order.begin(), order.end(), size_t{0});
    std::shuffle(order.begin(), order.end(), rng);

    // Orient edges away from the first leaf. A vertex follows its parent in seq.
    const size_t root = order[0], slots = 2 * n - 2;
    List seq{root, order[1]}, parent(slots), count(slots);
    seq.reserve(slots);
    std::vector<long double> sum(slots), cross(slots);
    std::vector<unsigned char> inside(slots);
    parent[order[1]] = root;
    cross[order[1]] = d[root][order[1]];

    // Starting with one edge makes insertion of the third leaf automatic.
    for (size_t k = 2; k < n; ++k) {
        const size_t x = order[k];
        for (size_t v : seq) {
            count[v] = v < n ? 1 : 0;
            sum[v] = v < n ? d[x][v] : 0;
            inside[v] = 0;
        }
        for (size_t i = seq.size() - 1; i > 0; --i) {
            const size_t v = seq[i];
            count[parent[v]] += count[v];
            sum[parent[v]] += sum[v];
        }
        const long double total = sum[root];
        long double bestValue = std::numeric_limits<long double>::infinity();
        size_t pos = 0;
        for (size_t i = 1; i < seq.size(); ++i) {
            const size_t v = seq[i];
            const long double a = count[v], b = k - count[v];
            // Average (Dxi + Dxj - Dij)/2 for i below v and j on the other side.
            const long double value = (sum[v] / a + (total - sum[v]) / b
                                       - cross[v] / (a * b)) / 2;
            if (value < bestValue) { bestValue = value; pos = i; }
        }
        if (pos == 0) throw std::invalid_argument("No finite limb insertion score");

        const size_t v = seq[pos], junction = n + k - 2;
        // cross[u] is the total distance across the edge above u. Only strict
        // ancestors gain x on their descendant side. The old v edge stays below x.
        for (size_t u = parent[v]; u != root; u = parent[u]) inside[u] = 1;
        cross[junction] = cross[v] + (total - sum[v]);
        cross[x] = total;
        for (size_t u : seq) if (u != root)
            cross[u] += inside[u] ? total - sum[u] : sum[u];

        parent[junction] = parent[v];
        parent[v] = parent[x] = junction;
        seq.insert(seq.begin() + pos, junction);
        seq.push_back(x);
    }

    // Put the display root on the first leaf's pendant edge.
    std::vector<Tree> parts(slots);
    for (size_t i = 0; i < n; ++i) parts[i].emplaceRoot(Tree::LEAF_ID, i);
    for (size_t i = seq.size() - 1; i > 0; --i) {
        const size_t v = seq[i];
        parts[parent[v]].regraftRoot(parts[v]);
    }
    return parts[root];
}

} // namespace pilot
