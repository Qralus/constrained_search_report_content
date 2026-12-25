#ifndef CONSTRAINED_SEARCH_PLACEMENT_PLUGIN_HPP
#define CONSTRAINED_SEARCH_PLACEMENT_PLUGIN_HPP

#include "constraints.hpp"
#include "../src/placement_algorithm.hpp"
#include <algorithm>
#include <cstdlib>
#include <stdexcept>
#include <unordered_map>

namespace constrained_search {

struct NoLegalPlacement : std::runtime_error { using std::runtime_error::runtime_error; };
struct CompletionFailure : std::runtime_error { using std::runtime_error::runtime_error; };

// The upstream scorer is inherited unchanged. Only the selection of an already
// scored insertion position is constrained. No backend or color operation lives here.
template<class Base> class Placement : public Base {
public:
    using Tree = common::AnnotatedBinaryTree;
    using Node = Tree::Node;
    using Color = typename Base::Color;
    using ThreadPool = typename Base::ThreadPool;
    using score_t = typename Base::score_t;
    struct Candidate { score_t score; Node* branch; };
private:
    Tree& tree_;

    score_t over(Node* v, std::unordered_map<Node*, score_t>& values) const {
        if (v->isLeaf()) return values[v] = Base::ZERO;
        return values[v] = over(v->leftChild(), values) + over(v->rightChild(), values)
            + v->template get<score_t>(Base::PLACE_ABOVE);
    }
    void collect(Node* v, score_t outside, std::unordered_map<Node*, score_t> const& values,
                 PlacementMask const& mask, std::vector<Candidate>& result) const {
        if (mask.allowed(v))
            result.push_back({outside + values.at(v) + v->template get<score_t>(Base::NEW_NODE), v});
        if (v->isLeaf()) return;
        collect(v->leftChild(), outside + values.at(v->rightChild())
            + v->template get<score_t>(Base::PLACE_LEFT), values, mask, result);
        collect(v->rightChild(), outside + values.at(v->leftChild())
            + v->template get<score_t>(Base::PLACE_RIGHT), values, mask, result);
    }
public:
    Placement(Color& color, ThreadPool& pool, Tree& tree, int verbose = common::LogInfo::DEFAULT_VERBOSE)
        : Base(color, pool, tree, verbose), tree_(tree) {}

    std::vector<Candidate> rankedLegalPlacements(size_t taxon) {
        // This calls the original scoring and original maximization without editing either.
        Node* originalBest = Base::optimalPlacement(taxon);
        PlacementMask mask(tree_, taxon);
        std::unordered_map<Node*, score_t> values;
        over(tree_.root(), values);
        std::vector<Candidate> candidates;
        collect(tree_.root(), Base::ZERO, values, mask, candidates);
        std::stable_sort(candidates.begin(), candidates.end(), [](auto const& a, auto const& b) {
            return a.score > b.score;
        });
        // Preserve the original winner (and original floating point/tie decisions)
        // whenever it is feasible; the remaining order is only used for alternatives.
        auto best = std::find_if(candidates.begin(), candidates.end(),
            [originalBest](auto const& c) { return c.branch == originalBest; });
        if (best != candidates.end()) std::rotate(candidates.begin(), best, best + 1);
        return candidates;
    }

    Node* optimalPlacement(size_t taxon) noexcept {
        if (!config.active()) return Base::optimalPlacement(taxon);
        auto candidates = rankedLegalPlacements(taxon);
        return candidates.empty() ? nullptr : candidates.front().branch;
    }
    void place(size_t taxon) noexcept {
        Node* target = optimalPlacement(taxon);
        if (!target) {
            std::cerr << "[constrained_search] No legal insertion; use checkpoint placement.\n";
            std::exit(2);
        }
        target->emplaceAbove(Tree::LEAF_ID, taxon);
    }
};

inline void requirePlacement(common::AnnotatedBinaryTree::Node* node) {
    if (!node) throw NoLegalPlacement("No legal insertion position on the current backbone");
}

template<class PlacementAlgorithm> bool completePlacement(
    typename PlacementAlgorithm::Color& color, typename PlacementAlgorithm::ThreadPool& pool,
    common::AnnotatedBinaryTree& tree, std::vector<size_t> const& order,
    size_t next, size_t& backtracks, int verbose) {
    using Tree = common::AnnotatedBinaryTree;
    if (next == order.size()) { validate(tree, false, "Checkpoint placement result"); return true; }
    size_t taxon = order[next];
    if (tree.leaves().size() < 3) {
        tree.emplaceRoot(Tree::LEAF_ID, taxon);
        return completePlacement<PlacementAlgorithm>(color, pool, tree, order, next + 1, backtracks, verbose);
    }
    auto candidates = [&] {
        PlacementAlgorithm placement(color, pool, tree, verbose);
        return placement.rankedLegalPlacements(taxon);
    }();
    for (auto const& candidate : candidates) {
        std::vector<bool> path;
        for (auto* v = candidate.branch; !v->isRoot(); v = v->parent())
            path.push_back(v == v->parent()->leftChild());
        Tree trial = tree.deepCopy();
        auto* target = trial.root();
        for (auto it = path.rbegin(); it != path.rend(); ++it)
            target = *it ? target->leftChild() : target->rightChild();
        target->emplaceAbove(Tree::LEAF_ID, taxon);
        if (completePlacement<PlacementAlgorithm>(color, pool, trial, order, next + 1, backtracks, verbose)) {
            tree = std::move(trial);
            return true;
        }
        ++backtracks;
        ++config.stats.backtracks;
        if (config.backtrackLimit && backtracks >= config.backtrackLimit)
            throw CompletionFailure("Checkpoint backtrack limit reached; feasibility is undecided");
    }
    return false;
}

template<class PlacementAlgorithm, class Range> common::AnnotatedBinaryTree& checkpointPlacement(
    typename PlacementAlgorithm::Color& color, typename PlacementAlgorithm::ThreadPool& pool,
    common::AnnotatedBinaryTree& tree, Range const& taxa, int verbose) {
    validate(tree, false, "Checkpoint starting tree");
    std::vector<size_t> order;
    for (size_t taxon : taxa) order.push_back(taxon);
    auto checkpoint = tree.deepCopy();
    size_t backtracks = 0;
    if (!completePlacement<PlacementAlgorithm>(color, pool, checkpoint, order, 0, backtracks, verbose))
        throw CompletionFailure("No constraint-compatible completion for this starting tree and insertion set");
    tree = std::move(checkpoint);
    return tree;
}

// TwoStep's candidate is temporary until the complete sequence of merges and
// orphan insertions succeeds. A failed construction never enters the DP pool.
template<class PlacementAlgorithm, class Range, class Build> common::AnnotatedBinaryTree guardedTwoStep(
    typename PlacementAlgorithm::Color& color, Range const& taxa, size_t threads,
    size_t begin, size_t end, int verbose, Build&& build) {
    if (!config.active()) return build(taxa);
    try {
        auto tree = build(taxa);
        validate(tree, false, "TwoStep result");
        return tree;
    } catch (std::runtime_error const& error) {
        // Only this temporary topology is discarded; score backends are untouched.
        std::cerr << "[constrained_search] TwoStep checkpoint fallback: " << error.what() << '\n';
    }
    typename PlacementAlgorithm::ThreadPool pool(threads, begin, end);
    common::AnnotatedBinaryTree tree;
    checkpointPlacement<PlacementAlgorithm>(color, pool, tree, taxa, verbose);
    return tree;
}

template<class DP> void addLegalTree(DP& pool, common::AnnotatedBinaryTree const& tree) {
    if (config.active()) validate(tree, true, "DP input tree");
    pool.addTree(tree);
}

} // namespace constrained_search
#endif
