#pragma once
#include "../src/common.hpp"
#include <numeric>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

namespace ada_divide {
using std::size_t;

struct Plan {
    std::vector<size_t> taxa;
    std::shared_ptr<Plan> left, right;
};

inline common::AnnotatedBinaryTree neighbor_join(std::vector<std::vector<double>> d) {
    const size_t n = d.size();
    if (n < 3) throw std::invalid_argument("Expected at least 3 taxa");
    // NJ reuses the first slot of each joined pair. Vertex IDs stay unique.
    std::vector<std::array<size_t, 2>> children(n);
    {
        std::vector<size_t> active(n);
        std::iota(active.begin(), active.end(), 0);
        auto vertex = active;
        std::vector<double> sums(n);
        while (active.size() > 2) {
            const size_t k = active.size();
            for (size_t i : active) {
                sums[i] = 0;
                for (size_t j : active) if (i != j) sums[i] += d[i][j];
            }
            double best = std::numeric_limits<double>::infinity();
            size_t a = 0, b = 0;
            for (size_t x = 0; x < k; ++x) {
                const size_t i = active[x];
                for (size_t y = x + 1; y < k; ++y) {
                    const size_t j = active[y];
                    const double q = (k - 2) * d[i][j] - sums[i] - sums[j];
                    if (!std::isfinite(q)) throw std::invalid_argument("Non-finite NJ criterion");
                    if (q < best) { best = q; a = i; b = j; }
                }
            }
            children.push_back({vertex[a], vertex[b]});
            vertex[a] = children.size() - 1;
            for (size_t j : active) if (j != a && j != b)
                d[j][a] = d[a][j] = (d[a][j] + d[b][j] - d[a][b]) * 0.5;
            active.erase(std::find(active.begin(), active.end(), b));
        }
        children.push_back({vertex[active[0]], vertex[active[1]]}); // artificial root
    }

    auto build = [&](auto&& self, size_t v) -> common::AnnotatedBinaryTree {
        common::AnnotatedBinaryTree t;
        if (v < n) t.emplaceRoot(common::AnnotatedBinaryTree::LEAF_ID, v);
        else {
            t = self(self, children[v][0]);
            auto other = self(self, children[v][1]);
            t.regraftRoot(other);
        }
        return t;
    };
    return build(build, children.size() - 1);
}
} // namespace ada_divide
