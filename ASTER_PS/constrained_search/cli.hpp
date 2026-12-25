#ifndef CONSTRAINED_SEARCH_CLI_HPP
#define CONSTRAINED_SEARCH_CLI_HPP
#include "constraints.hpp"

namespace constrained_search {
inline void addArguments() {
    ARG.addArgument('\0', "constraints", "string",
        "Hard isolation groups: TSV id<TAB>A_species_comma_list<TAB>B_species_comma_list", 5, true, false);
    ARG.addArgument('\0', "constraint-backtrack-limit", "integer",
        "Checkpoint backtracks per construction; 0 means unlimited", 2, true, true, "0");
}
inline void configure(size_t taxa) {
    config.load(ARG.has("constraints") ? ARG.get<std::string>("constraints") : "", taxa);
    config.backtrackLimit = ARG.get<size_t>("constraint-backtrack-limit");
    if (config.active()) ARG.log() << "[constrained_search] Constraints loaded; checkpoint limit = "
        << config.backtrackLimit << std::endl;
}
inline void validateOutput(common::AnnotatedBinaryTree const& tree) {
    if (!config.active()) return;
    validate(tree, true, "Final output tree");
    ARG.log() << "Constraint validation: PASS (independent separating-edge witnesses)" << std::endl;
    ARG.log() << "Checkpoint backtracks: " << config.stats.backtracks.load() << std::endl;
}
} // namespace constrained_search
#endif
