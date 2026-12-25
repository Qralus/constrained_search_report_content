#pragma once

#include "../stepwise_colorable.hpp"
#include "../threadpool.hpp"
#include "selection.hpp"
#include "topology.hpp"
#include "scoring.hpp"
#include "../../constrained_search/spr_mask.hpp"

namespace spr_v1 {

struct RunStatistics {
    std::size_t total = 0, legal = 0, selected = 0;
    long double best = 0, gain = 0;
};
inline thread_local RunStatistics last_run;
inline thread_local bool single_only = false;

// The search interface is independent of SPR44's branch-support annotator.
template<class T>
concept SearchPlugin = requires(typename T::Color& color, typename T::ThreadPool& pool,
                                common::AnnotatedBinaryTree& tree, T& plugin, int verbose) {
    T{color, pool, tree, verbose};
    { plugin.spr_place() } -> std::same_as<void>;
};

template<stepwise_colorable::QUADRIPARTITION_STEPWISE_COLORABLE Backend>
class Search : public common::LogInfo {
public:
    using Color = Backend;
    using score_t = typename Color::score_t;
    using ThreadPool = thread_pool::ThreadPool<std::array<score_t, 3>, thread_pool::SimpleScheduler>;
    using Tree = common::AnnotatedBinaryTree;

    Search(Color& color, ThreadPool& pool, Tree& tree, int verbose = common::LogInfo::DEFAULT_VERBOSE)
        : common::LogInfo(verbose), color_(color), pool_(pool), tree_(tree) {}

    void spr_place() {
        last_run = {};
        const Topology topology(tree_);
        if (topology.neighbors.size() < 6) return; // An unrooted quartet has six vertices.
        constrained_search::DirectedSprMask mask(topology.taxon);
        // Nonpositive gains cannot improve a vertex-disjoint packing.
        const auto candidates = scoreMoves(color_, pool_, topology, &mask, true);
        last_run.total = mask.total;
        last_run.legal = mask.legal;
        std::vector<std::size_t> selected;
        if (!candidates.empty()) {
            const auto best = std::max_element(candidates.begin(), candidates.end(),
                [](auto const& a, auto const& b) { return b.gain > a.gain; });
            last_run.best = static_cast<long double>(best->gain);
            if (single_only) selected.push_back(static_cast<std::size_t>(best - candidates.begin()));
            else selected = selectMoves(topology.neighbors, topology.rootEdge, candidates);
        }
        score_t gain = Color::ZERO;
        for (auto index : selected) gain += candidates[index].gain;
        last_run.selected = selected.size();
        last_run.gain = static_cast<long double>(gain);
        this->log() << (single_only ? "SPR single" : "SPR DP") << ": candidates=" << last_run.total
                    << " legal=" << last_run.legal << " selected=" << selected.size()
                    << " quartet_gain=" << std::setprecision(12) << gain << std::endl;
        if (!selected.empty()) {
            auto next = topology.apply(candidates, selected);
            if (constrained_search::config.active())
                constrained_search::validate(next, true, "SPR reconstruction");
            tree_ = std::move(next);
        }
    }

private:
    Color& color_;
    ThreadPool& pool_;
    Tree& tree_;
};

} // namespace spr_v1
