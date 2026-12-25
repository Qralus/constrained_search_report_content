#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

namespace pilot {
using std::size_t;

struct Plan {
    std::vector<size_t> taxa;
    std::shared_ptr<Plan> left, right;
};

inline std::shared_ptr<Plan> plan(const std::vector<std::vector<double>>& distance, size_t cap,
                                  common::AnnotatedBinaryTree* guide = nullptr) {
    if (cap < 3) throw std::invalid_argument("NJ partition cap must be at least 3");
    const size_t n = distance.size();
    auto root = std::make_shared<Plan>();
    for (size_t i = 0; i < n; ++i) root->taxa.push_back(i);
    if (n <= cap && !guide) return root;
    if (n < 3) throw std::invalid_argument("Expected at least 3 taxa");
    for (const auto& row : distance)
        if (row.size() != n) throw std::invalid_argument("Expected a square distance matrix");

    // NJ reuses the first slot of each joined pair. Vertex IDs stay unique.
    std::vector<std::array<size_t, 2>> children(n);
    {
        auto d = distance;
        auto active = root->taxa, vertex = active;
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

    // Each directed edge cuts out an interval in the guide's leaf order.
    const size_t g = children.size();
    if (guide) {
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
        *guide = build(build, g - 1);
    }
    std::vector<size_t> first(g), end(g), count(g);
    size_t pos = 0;
    auto index = [&](auto&& self, size_t v) -> void {
        first[v] = pos;
        if (v < n) ++pos;
        else for (size_t u : children[v]) self(self, u);
        end[v] = pos;
    };
    index(index, g - 1);

    auto split = [&](auto&& self, Plan& p) -> void {
        const size_t m = p.taxa.size();
        if (m <= cap) return;
        std::fill(count.begin(), count.end(), 0);
        for (size_t i : p.taxa) count[i] = 1;
        size_t cut = g, best = 1;
        // Degree-two paths repeat the same induced split. Keep the first tie.
        for (size_t v = n; v + 1 < g; ++v) {
            count[v] = count[children[v][0]] + count[children[v][1]];
            const size_t balance = std::min(count[v], m - count[v]);
            if (balance > best) { best = balance; cut = v; }
        }
        if (cut == g) throw std::logic_error("No internal edge in induced NJ tree");
        p.left = std::make_shared<Plan>();
        p.right = std::make_shared<Plan>();
        for (size_t i : p.taxa) {
            const bool inside = first[cut] <= first[i] && first[i] < end[cut];
            (inside ? p.left : p.right)->taxa.push_back(i);
        }
        self(self, *p.left);
        self(self, *p.right);
    };
    split(split, *root);
    return root;
}

} // namespace pilot
