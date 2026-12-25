#pragma once

#include "constraints.hpp"
#include <array>

namespace constrained_search {

// Adapter for the directed, unrooted SPR scan. The caller supplies the same
// temporary parent-before-child order as the scorer, without changing the
// displayed root. The input is a legal tree. No score or search state is read.
class DirectedSprMask {
    const size_t generation_ = config.generation();
    Counts total_, moved_, joined_;
    std::vector<Counts> below_;
    std::vector<std::int64_t> violations_;
public:
    size_t total = 0, legal = 0;

    explicit DirectedSprMask(const std::vector<size_t>& taxon) {
        if (!config.active()) return;
        const size_t width = 2 * config.groups().size();
        total_.resize(width);
        moved_.resize(width);
        joined_.resize(width);
        below_.assign(taxon.size(), Counts(width));
        violations_.resize(taxon.size());
        // Leaf rows never change. A taxon can contribute to several groups.
        for (size_t v = 0; v < taxon.size(); ++v) {
            if (taxon[v] == std::numeric_limits<size_t>::max()) continue;
            for (size_t i : config.membership(taxon[v])) {
                ++below_[v][i];
                ++total_[i];
            }
        }
    }

    void beginPrune(const std::vector<int>& order,
                    const std::vector<std::array<int, 2>>& children) {
        if (generation_ != config.generation())
            throw std::runtime_error("Stale directed SPR constraint mask");
        // Two children of cut represent the same original edge and are
        // omitted from the scorer's candidate list, as is cut itself.
        const size_t targets = order.size() - 3;
        total += targets;
        if (total_.empty()) {
            legal += targets;
            return;
        }
        const int cut = order.front();
        const size_t width = total_.size();
        for (auto it = order.rbegin(); it != order.rend(); ++it) {
            const int v = *it;
            const auto [l, r] = children[v];
            if (l < 0) continue;
            for (size_t i = 0; i < width; ++i)
                below_[v][i] = below_[l][i] + below_[r][i];
        }
        for (size_t i = 0; i < width; ++i)
            moved_[i] = total_[i] - below_[cut][i];
        for (int v : children[cut]) violations_[v] = 0;
        size_t rejected = 0;
        for (int v : order) {
            if (v == cut || children[v][0] < 0) continue;
            // Sliding across v replaces one split: Y_v becomes R union Y_u.
            // Count all bad (edge, group) pairs. Keep traversing through
            // rejected edges so every successor retains the correct baseline.
            const auto old = detail::bad(below_[v], total_);
            for (int u : children[v]) {
                for (size_t i = 0; i < width; ++i)
                    joined_[i] = moved_[i] + below_[u][i];
                violations_[u] = violations_[v] - old + detail::bad(joined_, total_);
                if (violations_[u] < 0)
                    throw std::runtime_error("Directed SPR violation count below zero");
                rejected += violations_[u] != 0;
            }
        }
        legal += targets - rejected;
        config.stats.sprPrunes.fetch_add(1, std::memory_order_relaxed);
        config.stats.sprChecks.fetch_add(targets, std::memory_order_relaxed);
        config.stats.sprRejected.fetch_add(rejected, std::memory_order_relaxed);
    }

    bool allowed(int targetFar) const {
        return total_.empty() || violations_[targetFar] == 0;
    }
};

} // namespace constrained_search
