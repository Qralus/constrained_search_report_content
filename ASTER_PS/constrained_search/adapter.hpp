#ifndef CONSTRAINED_SEARCH_ADAPTER_HPP
#define CONSTRAINED_SEARCH_ADAPTER_HPP

#include "placement_plugin.hpp"
#include "../src/optimization_algorithm.hpp"

namespace constrained_search {
template<class Color, class Random> struct TaxonOrder {
    std::vector<size_t> operator()(Random& random, size_t count, int verbose) const {
        auto order = optimization_algorithm::TaxonOrderGenerator<Color, Random>{}(random, count, verbose);
        config.prioritize(order);
        return order;
    }
};
template<class Color> struct Attributes : optimization_algorithm::DefaultProcedureAttributes<Color> {
    using Base = optimization_algorithm::DefaultProcedureAttributes<Color>;
    using Placement = constrained_search::Placement<typename Base::Placement>;
    using TaxonOrder = constrained_search::TaxonOrder<Color, typename Base::Random>;
};
} // namespace constrained_search

// This upstream checkout declares TAXON_ORDER but supplies no out-of-class definition.
// Keep the required template definition outside the original search implementation.
template<class Attributes>
inline typename optimization_algorithm::Procedure<Attributes>::TaxonOrder const
    optimization_algorithm::Procedure<Attributes>::TAXON_ORDER{};

#endif
