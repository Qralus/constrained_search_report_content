#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace spr_v1 {

template<class Score>
struct Candidate {
    int sourceInside;
    int cut;
    int targetNear;
    int targetFar;
    Score gain;
};

// Select a maximum-weight family of vertex-disjoint resource paths. A move's
// resource path is cut ... targetNear, including both endpoints. sourceInside
// and targetFar describe the move's boundary edges; they are retained by the
// caller and do not themselves consume path vertices.
//
// The input is the frozen, suppressed, unrooted tree. rootEdge records the two
// children of its original Newick display root, in that order. We subdivide
// exactly that edge for the DP: no other root or traversal is chosen. Treating
// the virtual root as occupied by crossing paths is exact, since all crossing
// paths already share BOTH original endpoints of rootEdge.
//
// Score is kept throughout (no conversion to double). It must support zero
// initialization, addition, subtraction and strict comparison; finite gains
// and representable intermediate sums are the caller's responsibility.
// Ties retain the independent-child solution first, then the first candidate
// in input order for a given top vertex. Returned indices are in input order.
//
// Time: O(n^2 + K), including O(n log n) Euler-RMQ preprocessing.
// Space: O(n log n + K). No candidate-by-path-length scoring loop is used.
template<class Score>
std::vector<std::size_t> selectMoves(
    const std::vector<std::array<int, 3>>& neighbors,
    std::array<int, 2> rootEdge,
    const std::vector<Candidate<Score>>& candidates) {
    const std::size_t n = neighbors.size();
    if (n == 0) {
        if (!candidates.empty())
            throw std::invalid_argument("SPR selection: moves on an empty tree");
        return {};
    }
    if (n > static_cast<std::size_t>(std::numeric_limits<int>::max() - 1))
        throw std::invalid_argument("SPR selection: too many vertices");
    if (n == 1 && candidates.empty() &&
        neighbors[0] == std::array<int, 3>{-1, -1, -1})
        return {};

    const auto inRange = [n](int v) {
        return v >= 0 && static_cast<std::size_t>(v) < n;
    };
    const auto adjacent = [&neighbors](int u, int v) {
        const auto& row = neighbors[u];
        return std::find(row.begin(), row.end(), v) != row.end();
    };
    std::vector<int> degree(n, 0);
    for (std::size_t u = 0; u < n; ++u) {
        for (std::size_t slot = 0; slot < 3; ++slot) {
            const int v = neighbors[u][slot];
            if (v == -1) continue;
            if (!inRange(v) || v == static_cast<int>(u) ||
                !adjacent(v, static_cast<int>(u)))
                throw std::invalid_argument("SPR selection: invalid adjacency");
            for (std::size_t earlier = 0; earlier < slot; ++earlier)
                if (neighbors[u][earlier] == v)
                    throw std::invalid_argument("SPR selection: duplicate edge");
            ++degree[u];
        }
        if (degree[u] != 1 && degree[u] != 3)
            throw std::invalid_argument("SPR selection: expected unrooted binary tree");
    }
    if (!inRange(rootEdge[0]) || !inRange(rootEdge[1]) ||
        rootEdge[0] == rootEdge[1] || !adjacent(rootEdge[0], rootEdge[1]))
        throw std::invalid_argument("SPR selection: invalid original root edge");

    const int root = static_cast<int>(n);
    const std::size_t count = n + 1;
    std::vector<std::array<int, 3>> children(count, {-1, -1, -1});
    std::vector<int> childCount(count, 0), parent(count, -2), depth(count, 0);
    parent[root] = -1;
    children[root] = {rootEdge[0], rootEdge[1], -1};
    childCount[root] = 2;
    for (const int v : rootEdge) {
        parent[v] = root;
        depth[v] = 1;
    }
    std::vector<int> pending{root};
    std::size_t reached = 0;
    while (!pending.empty()) {
        const int u = pending.back();
        pending.pop_back();
        ++reached;
        if (u != root) {
            for (const int v : neighbors[u]) {
                if (v == -1 || v == parent[u]) continue;
                if ((u == rootEdge[0] && v == rootEdge[1]) ||
                    (u == rootEdge[1] && v == rootEdge[0])) continue;
                if (parent[v] != -2)
                    throw std::invalid_argument("SPR selection: adjacency is not a tree");
                parent[v] = u;
                depth[v] = depth[u] + 1;
                children[u][childCount[u]++] = v;
            }
        }
        for (int i = childCount[u] - 1; i >= 0; --i)
            pending.push_back(children[u][i]);
    }
    if (reached != count)
        throw std::invalid_argument("SPR selection: disconnected adjacency");

    // An iterative Euler tour gives a genuine left-to-right postorder, rather
    // than reversing preorder (which would reverse the original child order).
    struct Frame { int vertex; int nextChild; };
    std::vector<Frame> frames{{root, 0}};
    std::vector<int> euler{root}, postorder;
    std::vector<std::size_t> first(count, 0);
    euler.reserve(2 * count - 1);
    postorder.reserve(count);
    while (!frames.empty()) {
        auto& frame = frames.back();
        const int u = frame.vertex;
        if (frame.nextChild < childCount[u]) {
            const int v = children[u][frame.nextChild++];
            first[v] = euler.size();
            euler.push_back(v);
            frames.push_back({v, 0});
        } else {
            postorder.push_back(u);
            frames.pop_back();
            if (!frames.empty()) euler.push_back(frames.back().vertex);
        }
    }
    std::vector<std::size_t> log2(euler.size() + 1, 0);
    for (std::size_t i = 2; i < log2.size(); ++i) log2[i] = log2[i / 2] + 1;
    std::vector<std::vector<int>> rmq;
    rmq.push_back(euler);
    for (std::size_t level = 1; level <= log2[euler.size()]; ++level) {
        const std::size_t half = std::size_t{1} << (level - 1);
        const std::size_t width = half * 2;
        rmq.emplace_back(euler.size() - width + 1);
        for (std::size_t i = 0; i < rmq.back().size(); ++i) {
            const int a = rmq[level - 1][i], b = rmq[level - 1][i + half];
            rmq[level][i] = depth[a] <= depth[b] ? a : b;
        }
    }
    const auto lca = [&](int x, int y) {
        std::size_t a = first[x], b = first[y];
        if (a > b) std::swap(a, b);
        const std::size_t level = log2[b - a + 1];
        const int u = rmq[level][a], v = rmq[level][b + 1 - (std::size_t{1} << level)];
        return depth[u] <= depth[v] ? u : v;
    };
    std::vector<std::vector<std::size_t>> byTop(count);
    for (std::size_t j = 0; j < candidates.size(); ++j) {
        const auto& move = candidates[j];
        if (!inRange(move.cut) || !inRange(move.targetNear) ||
            degree[move.cut] != 3 || degree[move.targetNear] != 3)
            throw std::invalid_argument("SPR selection: resource endpoints must be internal vertices");
        byTop[lca(move.cut, move.targetNear)].push_back(j);
    }

    // B(v)=sum D(child), delta(v)=D(v)-B(v).
    // For a candidate P with top v, its off-path optimum is
    // B(v)-sum_{u in P, u != v} delta(u). A single subtree walk computes all
    // endpoint penalties for this top, regardless of the number/length of P.
    const std::size_t none = candidates.size();
    std::vector<Score> best(count, Score{}), delta(count, Score{}), cumulative(count, Score{});
    std::vector<std::size_t> choice(count, none);
    pending.reserve(count);
    for (const int v : postorder) {
        Score baseline{};
        for (int i = 0; i < childCount[v]; ++i)
            baseline = baseline + best[children[v][i]];
        if (!byTop[v].empty()) {
            cumulative[v] = Score{};
            pending.push_back(v);
            while (!pending.empty()) {
                const int u = pending.back();
                pending.pop_back();
                for (int i = childCount[u] - 1; i >= 0; --i) {
                    const int c = children[u][i];
                    cumulative[c] = cumulative[u] + delta[c];
                    pending.push_back(c);
                }
            }
            for (const std::size_t j : byTop[v]) {
                const auto& move = candidates[j];
                const Score penalty = cumulative[move.cut] + cumulative[move.targetNear];
                // Compare first to avoid forming a negative difference for
                // unsigned nonnegative score types; signed negative gains are
                // also naturally rejected by this comparison.
                if (!(move.gain > penalty)) continue;
                const Score improvement = move.gain - penalty;
                if (improvement > delta[v]) {
                    delta[v] = improvement;
                    choice[v] = j;
                }
            }
        }
        best[v] = baseline + delta[v];
    }

    // Selected paths do not intersect, so marking them and visiting their
    // off-path components scans at most all augmented-tree vertices once.
    std::vector<std::size_t> selected;
    std::vector<unsigned char> occupied(count, 0);
    std::vector<int> path;
    pending.push_back(root);
    while (!pending.empty()) {
        const int v = pending.back();
        pending.pop_back();
        const std::size_t j = choice[v];
        if (j == none) {
            for (int i = childCount[v] - 1; i >= 0; --i)
                pending.push_back(children[v][i]);
            continue;
        }
        selected.push_back(j);
        path.clear();
        path.push_back(v);
        occupied[v] = 1;
        for (const int endpoint : {candidates[j].cut, candidates[j].targetNear}) {
            for (int u = endpoint; u != v; u = parent[u]) {
                path.push_back(u);
                occupied[u] = 1;
            }
        }
        for (const int u : path)
            for (int i = childCount[u] - 1; i >= 0; --i) {
                const int c = children[u][i];
                if (!occupied[c]) pending.push_back(c);
            }
    }
    std::sort(selected.begin(), selected.end());
    return selected;
}

} // namespace spr_v1
