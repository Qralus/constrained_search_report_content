#pragma once

// Optional offline check for a saved NJ guide and a preorder block plan.
// This file is not part of the production search.
#include "plan.hpp"
#include <istream>
#include <string>

namespace ada_divide {
inline void verify_first_plan(common::AnnotatedBinaryTree const& guide, size_t n,
                              std::istream& input) {
    Planner planner;
    planner.initialize(guide,n);
    auto p=planner.next(1);
    coalesce(p,n);
    auto check=[&](auto&& self, Plan const& node)->void {
        std::string token;
        if (!(input>>token)) throw std::runtime_error("Truncated partition plan");
        if (node.left) {
            if (token!="+") throw std::runtime_error("Different partition structure");
            self(self,*node.left);
            self(self,*node.right);
            return;
        }
        if (token!=std::to_string(node.taxa.size()))
            throw std::runtime_error("Different terminal block size");
        std::vector<std::string> actual,expected;
        for (auto id:node.taxa) {
            actual.push_back(common::taxonName2ID[id]);
            if (!(input>>token)) throw std::runtime_error("Truncated block label list");
            expected.push_back(token);
        }
        // Within a block, the placement order is determined separately by TAXON_ORDER.
        std::sort(actual.begin(),actual.end());
        std::sort(expected.begin(),expected.end());
        if (actual!=expected) throw std::runtime_error("Different block membership");
    };
    check(check,*p);
    std::string extra;
    if (input>>extra) throw std::runtime_error("Trailing partition plan data");
}
} // namespace ada_divide
