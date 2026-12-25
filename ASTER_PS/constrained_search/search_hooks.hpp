#ifndef CONSTRAINED_SEARCH_SEARCH_HOOKS_HPP
#define CONSTRAINED_SEARCH_SEARCH_HOOKS_HPP

#include <algorithm>
#include "constraints.hpp"

namespace constrained_search {

// Preserve max_element's first-on-ties rule and the original candidate order.
// SPRContext keeps the original placement (and its structural aliases) legal,
// so a nonempty SPR candidate range always retains its no-move baseline.
template<class Iterator, class Compare>
Iterator selectBestLegal(Iterator first, Iterator last, Compare less,
                        SPRContext const& context) {
    if (!config.active()) return std::max_element(first, last, less);
    Iterator best = last;
    for (Iterator candidate = first; candidate != last; ++candidate) {
        if (!context.allowed(candidate->second)) continue;
        if (best == last || less(*best, *candidate)) best = candidate;
    }
    return best;
}

} // namespace constrained_search

#endif
