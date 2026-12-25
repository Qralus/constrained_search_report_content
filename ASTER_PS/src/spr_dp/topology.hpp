#ifndef SPR_V1_TOPOLOGY_HPP
#define SPR_V1_TOPOLOGY_HPP

#include "../common.hpp"
#include <array>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace spr_v1 {

template<class Score> struct Candidate;

// A frozen, leaf-labelled, unrooted binary tree.  The two children of the
// display root become the ends of rootEdge; no biological rooting is imposed.
class Topology {
public:
    using Tree = common::AnnotatedBinaryTree;
    static constexpr std::size_t NO_TAXON = std::numeric_limits<std::size_t>::max();

    std::vector<std::array<int, 3>> neighbors;
    std::vector<std::size_t> taxon;
    std::array<int, 2> rootEdge{-1, -1};

    explicit Topology(const Tree& tree) {
        if (tree.empty()) return;
        std::vector<const Tree::Node*> originalNodes;
        const auto* root = tree.root();
        if (root->isLeaf()) {
            if (root->rightChild()) fail("one-child display root");
            append(root, originalNodes);
            rootEdge = {0, -1};
            validateGraph(neighbors, taxon, rootEdge);
            return;
        }
        if (!root->leftChild() || !root->rightChild()) fail("nonbinary display root");
        rootEdge = {append(root->leftChild(), originalNodes), append(root->rightChild(), originalNodes)};
        addEdge(neighbors, rootEdge[0], rootEdge[1]);
        std::vector<int> stack{rootEdge[1], rootEdge[0]};
        while (!stack.empty()) {
            const int v = stack.back();
            stack.pop_back();
            const auto* node = originalNodes[v];
            if (node->isLeaf()) {
                if (node->rightChild()) fail("one-child node");
                continue;
            }
            if (!node->leftChild() || !node->rightChild()) fail("nonbinary node");
            const int left = append(node->leftChild(), originalNodes);
            const int right = append(node->rightChild(), originalNodes);
            addEdge(neighbors, v, left);
            addEdge(neighbors, v, right);
            stack.push_back(right);
            stack.push_back(left);
        }
        validateGraph(neighbors, taxon, rootEdge);
    }

    bool isLeaf(int v) const {
        checkVertex(v, neighbors.size());
        return taxon[v] != NO_TAXON;
    }

    // Validate the frozen public representation too: callers must not mutate it
    // while reusing candidates or a score table made for this topology.
    void validate() const { validateGraph(neighbors, taxon, rootEdge); }

    template<class Score>
    Tree apply(const std::vector<Candidate<Score>>& candidates,
               const std::vector<std::size_t>& selected) const {
        validate();
        if (selected.empty()) return toTree(neighbors, rootEdge);
        if (neighbors.size() < 4) fail("SPR requires a nontrivial binary tree");

        const int n = static_cast<int>(neighbors.size());
        // One fixed orientation only for finding paths in O(path length).
        // It is not a new output root or a restriction on source directions.
        std::vector<int> parent(n, -2), depth(n, 0), stack{rootEdge[0]};
        parent[rootEdge[0]] = -1;
        while (!stack.empty()) {
            const int v = stack.back(); stack.pop_back();
            for (int w : neighbors[v]) if (w >= 0 && w != parent[v]) {
                parent[w] = v;
                depth[w] = depth[v] + 1;
                stack.push_back(w);
            }
        }

        struct Block {
            std::vector<int> path; // cut ... targetNear, inclusive
            int source, targetFar, side;
        };
        std::vector<Block> blocks;
        blocks.reserve(selected.size());
        std::vector<int> owner(n, -1);
        for (std::size_t index : selected) {
            if (index >= candidates.size()) fail("selected candidate index out of range");
            const auto& c = candidates[index];
            checkVertex(c.sourceInside, n);
            checkVertex(c.cut, n);
            checkVertex(c.targetNear, n);
            checkVertex(c.targetFar, n);
            slot(neighbors, c.sourceInside, c.cut);
            slot(neighbors, c.targetNear, c.targetFar);
            auto path = vertexPath(c.cut, c.targetNear, parent, depth);
            if (path.size() < 2) fail("original-position SPR alias is not a move");
            if (path[1] == c.sourceInside) fail("target lies in the moved component");
            if (path[path.size() - 2] == c.targetFar)
                fail("target edge is oriented toward the cut");
            const int blockId = static_cast<int>(blocks.size());
            for (int v : path) {
                if (taxon[v] != NO_TAXON) fail("SPR interior contains a leaf");
                if (owner[v] != -1) fail("selected SPR interiors overlap");
                owner[v] = blockId;
            }
            int side = -1;
            for (int w : neighbors[c.cut])
                if (w != c.sourceInside && w != path[1]) side = w;
            if (side < 0) fail("cut has no side branch");
            blocks.push_back({std::move(path), c.sourceInside, c.targetFar, side});
        }

        // Each original edge has TWO separately owned ports.  A node-wide
        // old->new map cannot represent a module replacement correctly.
        std::vector<std::array<int, 3>> port(n);
        for (int v = 0; v < n; ++v) port[v] = {v, v, v};
        std::vector<std::pair<int, int>> internalEdges;
        internalEdges.reserve(n);
        bool rootWasSuppressed = false;
        std::array<int, 2> rootBoundary{-1, -1};
        bool rootCutWasLeft = false;
        for (const auto& block : blocks) {
            const auto& p = block.path;
            const int cut = p.front(), next = p[1], near = p.back();
            // Reuse cut as the newly inserted vertex at the target.  Its old
            // side branch attaches to next, and its target port moves to cut.
            port[cut][slot(neighbors, cut, block.side)] = next;
            port[near][slot(neighbors, near, block.targetFar)] = cut;
            for (std::size_t i = 1; i + 1 < p.size(); ++i)
                internalEdges.emplace_back(p[i], p[i + 1]);
            internalEdges.emplace_back(near, cut);

            if ((rootEdge[0] == cut && rootEdge[1] == next) ||
                (rootEdge[1] == cut && rootEdge[0] == next)) {
                // The display root was on the edge merged when cut was
                // suppressed. Follow that merged edge, not the reused ID.
                rootWasSuppressed = true;
                rootBoundary = {cut, block.side};
                rootCutWasLeft = rootEdge[0] == cut;
            }
        }

        std::vector<std::array<int, 3>> graph(n, {-1, -1, -1});
        for (int v = 0; v < n; ++v) {
            for (int w : neighbors[v]) if (w > v) {
                if (owner[v] >= 0 && owner[v] == owner[w]) continue;
                addEdge(graph, port[v][slot(neighbors, v, w)],
                               port[w][slot(neighbors, w, v)]);
            }
        }
        for (const auto& [v, w] : internalEdges) addEdge(graph, v, w);

        std::array<int, 2> display;
        if (rootWasSuppressed) {
            const int cut = rootBoundary[0], side = rootBoundary[1];
            const int inside = port[cut][slot(neighbors, cut, side)];
            const int outside = port[side][slot(neighbors, side, cut)];
            display = rootCutWasLeft ? std::array<int, 2>{outside, inside}
                                     : std::array<int, 2>{inside, outside};
        } else {
            display = {port[rootEdge[0]][slot(neighbors, rootEdge[0], rootEdge[1])],
                       port[rootEdge[1]][slot(neighbors, rootEdge[1], rootEdge[0])]};
        }
        validateGraph(graph, taxon, display);
        return toTree(graph, display);
    }

private:

    [[noreturn]] static void fail(const char* message) {
        throw std::invalid_argument(std::string("spr_v1 topology: ") + message);
    }
    static void checkVertex(int v, std::size_t n) {
        if (v < 0 || static_cast<std::size_t>(v) >= n) fail("vertex out of range");
    }
    int append(const Tree::Node* node, std::vector<const Tree::Node*>& originalNodes) {
        if (neighbors.size() >= static_cast<std::size_t>(std::numeric_limits<int>::max()))
            fail("too many vertices");
        const int id = static_cast<int>(neighbors.size());
        neighbors.push_back({-1, -1, -1});
        originalNodes.push_back(node);
        if (node->isLeaf()) {
            if (!node->has<std::size_t>(Tree::LEAF_ID)) fail("leaf has no size_t LEAF_ID");
            const auto leaf = node->get<std::size_t>(Tree::LEAF_ID);
            if (leaf == NO_TAXON) fail("reserved leaf ID");
            taxon.push_back(leaf);
        } else taxon.push_back(NO_TAXON);
        return id;
    }
    static int slot(const std::vector<std::array<int, 3>>& graph, int v, int w) {
        for (int i = 0; i < 3; ++i) if (graph[v][i] == w) return i;
        fail("missing edge");
    }
    static void addEdge(std::vector<std::array<int, 3>>& graph, int v, int w) {
        checkVertex(v, graph.size()); checkVertex(w, graph.size());
        if (v == w) fail("self loop");
        int sv = -1, sw = -1;
        for (int i = 0; i < 3; ++i) {
            if (graph[v][i] == w || graph[w][i] == v) fail("duplicate edge");
            if (sv < 0 && graph[v][i] < 0) sv = i;
            if (sw < 0 && graph[w][i] < 0) sw = i;
        }
        if (sv < 0 || sw < 0) fail("degree exceeds three");
        graph[v][sv] = w; graph[w][sw] = v;
    }
    static std::vector<int> vertexPath(int a, int b, const std::vector<int>& parent,
                                       const std::vector<int>& depth) {
        std::vector<int> left, right;
        while (a != b) {
            if (depth[a] >= depth[b]) { left.push_back(a); a = parent[a]; }
            else { right.push_back(b); b = parent[b]; }
        }
        left.push_back(a);
        left.insert(left.end(), right.rbegin(), right.rend());
        return left;
    }

    // Fixed-width integer radix sorting keeps duplicate-label validation linear
    // even for sparse size_t taxon IDs, without allocating max(taxon)+1 entries.
    static void checkUniqueTaxa(std::vector<std::size_t> labels) {
        if (labels.size() < 2) return;
        std::vector<std::size_t> scratch(labels.size());
        for (std::size_t byte = 0; byte < sizeof(std::size_t); ++byte) {
            std::array<std::size_t, 256> counts{};
            const unsigned shift = static_cast<unsigned>(8 * byte);
            for (auto x : labels) ++counts[(x >> shift) & 255];
            std::size_t offset = 0;
            for (auto& count : counts) { auto c = count; count = offset; offset += c; }
            for (auto x : labels) scratch[counts[(x >> shift) & 255]++] = x;
            labels.swap(scratch);
        }
        for (std::size_t i = 1; i < labels.size(); ++i)
            if (labels[i - 1] == labels[i]) fail("duplicate leaf ID");
    }
    static void validateGraph(const std::vector<std::array<int, 3>>& graph,
                              const std::vector<std::size_t>& labels,
                              std::array<int, 2> display) {
        const auto n = graph.size();
        if (labels.size() != n) fail("label/vertex size mismatch");
        if (!n) {
            if (display != std::array<int, 2>{-1, -1}) fail("invalid empty root");
            return;
        }
        std::vector<std::size_t> taxa;
        std::size_t degreeSum = 0;
        for (std::size_t v = 0; v < n; ++v) {
            int degree = 0;
            for (int i = 0; i < 3; ++i) {
                const int w = graph[v][i];
                if (w == -1) continue;
                checkVertex(w, n);
                if (w == static_cast<int>(v)) fail("self loop");
                for (int j = 0; j < i; ++j) if (graph[v][j] == w) fail("duplicate neighbor");
                slot(graph, w, static_cast<int>(v));
                ++degree;
            }
            const bool leaf = labels[v] != NO_TAXON;
            if (degree != (leaf ? (n == 1 ? 0 : 1) : 3)) fail("nonbinary graph degree");
            if (leaf) taxa.push_back(labels[v]);
            degreeSum += degree;
        }
        checkUniqueTaxa(std::move(taxa));
        if (degreeSum != 2 * (n - 1)) fail("graph edge count is not a tree");
        std::vector<unsigned char> seen(n, 0);
        std::vector<int> stack{0}; seen[0] = 1;
        std::size_t reached = 0;
        while (!stack.empty()) {
            const int v = stack.back(); stack.pop_back(); ++reached;
            for (int w : graph[v]) if (w >= 0 && !seen[w]) {
                seen[w] = 1; stack.push_back(w);
            }
        }
        if (reached != n) fail("disconnected graph");
        if (n == 1) {
            if (display != std::array<int, 2>{0, -1}) fail("invalid one-leaf root");
        } else {
            checkVertex(display[0], n); checkVertex(display[1], n);
            slot(graph, display[0], display[1]);
        }
    }

    Tree toTree(const std::vector<std::array<int, 3>>& graph,
                std::array<int, 2> display) const {
        Tree result;
        if (graph.empty()) return result;
        if (graph.size() == 1) {
            result.emplaceRoot(Tree::LEAF_ID, taxon[0]);
            return result;
        }
        const int n = static_cast<int>(graph.size());
        std::vector<int> parent(n, -2), order, stack{display[1], display[0]};
        parent[display[0]] = display[1]; parent[display[1]] = display[0];
        while (!stack.empty()) {
            const int v = stack.back(); stack.pop_back(); order.push_back(v);
            // Reverse stack pushes preserve the original left/right ordering
            // on an unchanged graph rooted at the same display edge.
            for (int i = 2; i >= 0; --i) {
                int w = graph[v][i];
                if (w >= 0 && w != parent[v]) { parent[w] = v; stack.push_back(w); }
            }
        }
        std::vector<Tree> subtrees(n);
        for (auto it = order.rbegin(); it != order.rend(); ++it) {
            const int v = *it;
            // Only the taxon ID survives. Branch annotations and scores refer to the old topology.
            if (taxon[v] != NO_TAXON) subtrees[v].emplaceRoot(Tree::LEAF_ID, taxon[v]);
            else {
                for (int w : graph[v]) if (w >= 0 && w != parent[v])
                    subtrees[v].regraftRoot(subtrees[w]);
            }
        }
        result.regraftRoot(subtrees[display[0]]);
        result.regraftRoot(subtrees[display[1]]);
        return result;
    }
};

} // namespace spr_v1
#endif
