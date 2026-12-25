#pragma once

#include <array>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace pilot {

// Raw sum of weights for ij|kl over gene trees and unordered k,l.
// All ASTRAL modes use the edge multipliers already stored in SharedConstData.
template<class Data>
std::vector<std::vector<double>> affinity(Data const& data) {
    using std::size_t;
    using InputNode = typename Data::Element::Node;
    const size_t n = data.nTaxa;
    std::vector<std::vector<double>> result(n, std::vector<double>(n, 0.0));

    // The message seen along a branch is (x, x2a, x2b) in astral::Color.
    struct Message { double x = 0, a = 0, b = 0; };
    struct Arc {
        size_t to, reverse;
        double length, support;
        Message incoming;
    };
    struct Vertex {
        std::array<Arc, 3> edges{};
        size_t degree = 0, taxon = size_t(-1);
    };

    for (auto const& element : data.elements) {
        if (!element.root) throw std::invalid_argument("ASTRAL affinity: empty gene tree");
        std::vector<Vertex> vertices;
        vertices.reserve(2 * n);
        std::vector<size_t> leaf(n, size_t(-1));

        // Preorder indices. At a nonroot vertex the parent is always arc 0.
        auto build = [&](auto&& self, InputNode const& node, size_t parent) -> void {
            const size_t u = vertices.size();
            vertices.emplace_back();
            if (parent != size_t(-1)) {
                const size_t j = vertices[parent].degree++;
                const double length = node.wLength, support = node.wSupport;
                vertices[parent].edges[j] = {u, 0, length, support, {}};
                vertices[u].edges[vertices[u].degree++] = {parent, j, length, support, {}};
            }
            if (!node.lc && !node.rc) {
                const size_t id = static_cast<size_t>(node.leafID);
                if (id >= n || leaf[id] != size_t(-1))
                    throw std::invalid_argument("ASTRAL affinity: invalid or repeated taxon");
                leaf[id] = u;
                vertices[u].taxon = id;
                return;
            }
            if (!node.lc || !node.rc)
                throw std::invalid_argument("ASTRAL affinity: malformed binary gene tree");
            self(self, *node.lc, u);
            self(self, *node.rc, u);
        };
        build(build, *element.root, size_t(-1));
        for (size_t u : leaf)
            if (u == size_t(-1)) throw std::invalid_argument("ASTRAL affinity: missing taxon");

        // Pass messages in both directions, retaining both edges of the degree-2 root.
        auto send = [&](size_t u, size_t target) {
            auto const& v = vertices[u];
            auto const& out = v.edges[target];
            Message m;
            if (v.taxon < n) m.x = 1;
            for (size_t k = 0; k < v.degree; ++k) {
                if (k == target) continue;
                auto const& in = v.edges[k].incoming;
                m.a += in.a + m.x * in.x;
                m.b += in.b + m.x * in.x;
                m.x += in.x;
            }
            m.x *= out.length;
            m.b *= out.support;
            vertices[out.to].edges[out.reverse].incoming = m;
        };
        for (size_t u = vertices.size(); u-- > 1;) send(u, 0);
        for (size_t u = 0; u < vertices.size(); ++u)
            for (size_t k = (u == 0 ? 0 : 1); k < vertices[u].degree; ++k)
                send(u, k);

        // For each i-j path, k and l must lie together in one off-path branch.
        // A single traversal per source accumulates all such pairs in O(n^2) per tree.
        for (size_t i = 0; i < n; ++i) {
            auto walk = [&](auto&& self, size_t u, size_t back, double path, double sum) -> void {
                auto const& v = vertices[u];
                if (v.taxon < n && v.taxon != i) {
                    if (i < v.taxon) result[i][v.taxon] += path * sum;
                    return;
                }
                for (size_t k = 0; k < v.degree; ++k) {
                    if (k == back) continue;
                    double next = sum;
                    if (v.degree == 3) {
                        auto const& branch = v.edges[3 - back - k].incoming;
                        next += branch.a - branch.b;
                    }
                    auto const& edge = v.edges[k];
                    self(self, edge.to, edge.reverse, path * edge.length, next);
                }
            };
            walk(walk, leaf[i], size_t(-1), 1.0, 0.0);
        }
    }
    for (size_t i = 0; i < n; ++i)
        for (size_t j = i + 1; j < n; ++j) result[j][i] = result[i][j];
    return result;
}

} // namespace pilot
