#ifndef SPR_V1_SCORING_HPP
#define SPR_V1_SCORING_HPP

#include "selection.hpp"
#include "topology.hpp"
#include "../stepwise_colorable.hpp"
#include "../threadpool.hpp"
#include <type_traits>

namespace spr_v1 {

// Gains use the backend's native FOUR-color units, exactly as SPR44 does.
// They are not necessarily in Placement::scoreTree() units (e.g. SISTER and
// CASTER have a fixed positive normalization factor). No quartet enumeration
// or backend-specific weighting/normalization is performed here.
// Precondition: Color has no currently colored taxa; Pool covers the desired
// elements and reduces arrays of three scores. Every source scan clears all
// colors before returning. Topology and the original displayed root are read-only.
template<class Color, class Pool, class Mask = void>
std::vector<Candidate<typename Color::score_t>>
scoreMoves(Color& color, Pool& pool, const Topology& topology,
           Mask* mask = nullptr, bool positiveOnly = false) {
    static_assert(stepwise_colorable::QUADRIPARTITION_STEPWISE_COLORABLE<Color>);
    using Score = typename Color::score_t;
    using Quad = std::array<Score, 3>;
    using Instr = thread_pool::Instruction<Quad>;
    const int n = static_cast<int>(topology.neighbors.size());
    const auto noTaxon = std::numeric_limits<std::size_t>::max();
    std::vector<Candidate<Score>> candidates;
    if (n < 4) return candidates;
    if constexpr (!std::is_void_v<Mask>)
        if (!mask) throw std::invalid_argument("SPR scoring received a null mask");

    struct ModeGuard {
        Color& color;
        explicit ModeGuard(Color& c) : color(c) {
            if constexpr (stepwise_colorable::SET_QUADRIPARTITION_MODE<Color>)
                color.setQuadripartitionMode(true);
        }
        ~ModeGuard() {
            if constexpr (stepwise_colorable::SET_QUADRIPARTITION_MODE<Color>)
                color.setQuadripartitionMode(false);
        }
    } mode(color);

    for (int inside = 0; inside < n; ++inside) {
        for (int cut : topology.neighbors[inside]) {
            if (cut < 0 || topology.taxon[cut] != noTaxon) continue;

            // Build a temporary orientation of the residual component. This
            // does not reroot or edit the input tree or the selection DP.
            std::vector<int> parent(n, -2), order;
            std::vector<std::array<int, 2>> children(n, {-1, -1});
            std::vector<std::size_t> size(n, 0), begin(n, 0), end(n, 0);
            parent[cut] = inside;
            order.push_back(cut);
            for (std::size_t i = 0; i < order.size(); ++i) {
                const int v = order[i];
                int count = 0;
                for (int w : topology.neighbors[v]) {
                    if (w < 0 || w == parent[v]) continue;
                    if (count == 2 || parent[w] != -2)
                        throw std::runtime_error("SPR scoring requires a binary acyclic topology");
                    children[v][count++] = w;
                    parent[w] = v;
                    order.push_back(w);
                }
                if ((topology.taxon[v] == noTaxon && count != 2) ||
                    (topology.taxon[v] != noTaxon && count != 0))
                    throw std::runtime_error("SPR scoring found an invalid residual vertex");
            }
            for (auto it = order.rbegin(); it != order.rend(); ++it) {
                const int v = *it;
                if (children[v][0] < 0) size[v] = 1;
                else {
                    int& l = children[v][0];
                    int& r = children[v][1];
                    size[v] = size[l] + size[r];
                    if (size[l] < size[r]) std::swap(l, r);
                }
            }
            if (size[cut] < 3) continue; // only original-position aliases exist
            if constexpr (!std::is_void_v<Mask>) mask->beginPrune(order, children);

            // Euler intervals share one leaf array: no quadratic collection
            // of subtree leaf-vector copies on a caterpillar tree.
            std::vector<std::size_t> residual, moved;
            struct Visit { int v; bool leave; };
            std::vector<Visit> visits{{cut, false}};
            while (!visits.empty()) {
                const Visit visit = visits.back(); visits.pop_back();
                const int v = visit.v;
                if (visit.leave) { end[v] = residual.size(); continue; }
                begin[v] = residual.size();
                if (children[v][0] < 0) {
                    residual.push_back(topology.taxon[v]);
                    end[v] = residual.size();
                } else {
                    visits.push_back({v, true});
                    visits.push_back({children[v][1], false});
                    visits.push_back({children[v][0], false});
                }
            }
            std::vector<std::pair<int, int>> stack{{inside, cut}};
            while (!stack.empty()) {
                const auto [v, p] = stack.back(); stack.pop_back();
                if (topology.taxon[v] != noTaxon) moved.push_back(topology.taxon[v]);
                for (int w : topology.neighbors[v])
                    if (w >= 0 && w != p) stack.emplace_back(w, v);
            }

            Instr instr;
            auto setOrClear = [&](const std::vector<std::size_t>& taxa,
                                  std::size_t c, bool set) {
                const auto* list = &taxa;
                instr.mapFuncs.emplace_back([&color, list, c, set](std::size_t e) {
                    for (std::size_t taxon : *list) {
                        if (set) color.elementSetTaxonColor(e, taxon, c);
                        else color.elementClearTaxonColor(e, taxon, c);
                    }
                });
            };
            auto recolor = [&](int v, std::size_t from, std::size_t to) {
                const std::size_t first = begin[v], last = end[v];
                instr.mapFuncs.emplace_back([&color, &residual, first, last, from, to](std::size_t e) {
                    for (std::size_t i = first; i < last; ++i) {
                        const std::size_t taxon = residual[i];
                        if constexpr (stepwise_colorable::ELEMENT_CLEAR_AND_SET_TAXON_COLOR<Color>)
                            color.elementClearAndSetTaxonColor(e, taxon, from, to);
                        else {
                            color.elementClearTaxonColor(e, taxon, from);
                            color.elementSetTaxonColor(e, taxon, to);
                        }
                    }
                });
            };
            std::vector<int> queryNodes;
            auto query = [&](int v) {
                queryNodes.push_back(v);
                instr.mapFuncs.emplace_back(std::function<Quad(std::size_t)>(
                    [&color](std::size_t e) { return color.elementQuadripartitionScores(e); }));
                instr.reduceFuncs.emplace_back([](Quad a, Quad b) {
                    return Quad{a[0] + b[0], a[1] + b[1], a[2] + b[2]};
                });
                instr.zeros.push_back({Color::ZERO, Color::ZERO, Color::ZERO});
            };
            setOrClear(residual, 0, true);
            setOrClear(moved, 3, true);

            // At a query: O=0, right=1, left=2, fixed moving component S=3.
            // Thus quad[0], quad[1], quad[2] are the attachment scores toward
            // left, right, and parent. A completed subtree is entirely color 2.
            // Recolor only the smaller child; each residual leaf is recolored
            // O(log n) times. The stack avoids recursion-depth dependence.
            struct Event { int v; int phase; };
            std::vector<Event> events{{cut, 0}};
            while (!events.empty()) {
                const Event event = events.back(); events.pop_back();
                const int v = event.v;
                const int l = children[v][0], r = children[v][1];
                if (l < 0) { recolor(v, 0, 2); continue; }
                if (event.phase == 0) {
                    events.push_back({v, 1}); events.push_back({r, 0});
                } else if (event.phase == 1) {
                    recolor(r, 2, 0);
                    events.push_back({v, 2}); events.push_back({l, 0});
                } else {
                    recolor(r, 0, 1);
                    if (v != cut) query(v); // at cut the outside group is empty
                    recolor(r, 1, 2);
                }
            }
            setOrClear(moved, 3, false);
            setOrClear(residual, 2, false);
            const auto values = pool(instr); // all referenced arrays stay alive
            if (values.size() != queryNodes.size())
                throw std::runtime_error("SPR scoring received an inconsistent score queue");

            std::vector<Quad> quads(n, {Color::ZERO, Color::ZERO, Color::ZERO});
            for (std::size_t i = 0; i < values.size(); ++i) quads[queryNodes[i]] = values[i];
            std::vector<Score> gain(n, Color::ZERO);
            // The two edges incident to the old attachment vertex cut are
            // aliases of the same suppressed edge: their gain is exactly zero.
            for (int v : order) {
                if (children[v][0] < 0) continue;
                const auto q = quads[v];
                gain[children[v][0]] = gain[v] + q[0] - q[2];
                gain[children[v][1]] = gain[v] + q[1] - q[2];
            }
            for (int v : order) {
                if (v == cut || parent[v] == cut) continue;
                if constexpr (!std::is_void_v<Mask>) if (!mask->allowed(v)) continue;
                if (positiveOnly && !(gain[v] > Color::ZERO)) continue;
                candidates.push_back({inside, cut, parent[v], v, gain[v]});
            }
        }
    }
    return candidates;
}

} // namespace spr_v1
#endif
