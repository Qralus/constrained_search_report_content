#ifndef ADA_V2_CONSTRAINED_SEARCH_CONSTRAINTS_HPP
#define ADA_V2_CONSTRAINED_SEARCH_CONSTRAINTS_HPP

#include "../src/common.hpp"
#include <atomic>
#include <cstdint>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <unordered_set>

// This module depends only on leaf IDs and topology, never on a scoring backend.
namespace constrained_search {
using Tree = common::AnnotatedBinaryTree;
using Node = Tree::Node;
using Counts = std::vector<size_t>; // A0, B0, A1, B1, ...
using Bits = std::vector<std::uint64_t>;

struct Group { std::string id; std::vector<size_t> a, b; };
struct Statistics {
    std::atomic<size_t> placementChecks{0}, placementRejected{0};
    std::atomic<size_t> nniChecks{0}, nniRejected{0};
    std::atomic<size_t> sprPrunes{0}, sprChecks{0}, sprRejected{0};
    std::atomic<size_t> validations{0}, backtracks{0};
    void reset() noexcept {
        placementChecks = 0; placementRejected = 0;
        nniChecks = 0; nniRejected = 0;
        sprPrunes = 0; sprChecks = 0; sprRejected = 0;
        validations = 0; backtracks = 0;
    }
};

inline std::string trim(std::string const& s) {
    auto first = s.find_first_not_of(" \t\r\n");
    return first == std::string::npos ? std::string{} :
        s.substr(first, s.find_last_not_of(" \t\r\n") - first + 1);
}
inline std::vector<std::string> fields(std::string const& s, char delimiter) {
    std::vector<std::string> result;
    size_t begin = 0;
    for (;;) {
        auto end = s.find(delimiter, begin);
        result.push_back(trim(s.substr(begin, end == std::string::npos ? end : end - begin)));
        if (end == std::string::npos) return result;
        begin = end + 1;
    }
}

class Config {
    size_t nTaxa_ = 0, generation_ = 0;
    bool initialized_ = false;
    std::string source_;
    std::vector<Group> groups_;
    std::vector<std::vector<size_t>> membership_;
public:
    // Set before starting search. Group data are read-only between load() calls.
    size_t backtrackLimit = 100000; // 0 means unlimited
    Statistics stats;
    bool active() const noexcept { return !groups_.empty(); }
    size_t nTaxa() const noexcept {
        return initialized_ ? nTaxa_ : common::taxonName2ID.nTaxa();
    }
    size_t generation() const noexcept { return generation_; }
    std::string const& source() const noexcept { return source_; }
    std::vector<Group> const& groups() const noexcept { return groups_; }
    std::vector<size_t> const& membership(size_t id) const { return membership_.at(id); }
    void load(std::string const& path, size_t nTaxa) {
        if (nTaxa > common::taxonName2ID.nTaxa())
            throw std::runtime_error("Constraint species domain exceeds registered species IDs");
        std::vector<Group> parsed;
        std::vector<std::vector<size_t>> membership(nTaxa);
        if (!path.empty()) {
            std::ifstream input(path, std::ios::binary);
            if (!input) throw std::runtime_error("Cannot open constraint file: " + path);
            std::unordered_map<std::string, size_t> names;
            for (size_t i = 0; i < nTaxa; ++i) names.emplace(common::taxonName2ID[i], i);
            std::unordered_set<std::string> ids;
            std::string line;
            size_t lineNumber = 0;
            while (std::getline(input, line)) {
                ++lineNumber;
                if (lineNumber == 1 && line.compare(0, 3, "\xEF\xBB\xBF") == 0) line.erase(0, 3);
                auto content = trim(line);
                if (content.empty() || content.front() == '#') continue;
                // Do not trim the whole TSV row: leading/trailing empty columns are errors.
                auto row = fields(line, '\t');
                if (row == std::vector<std::string>{"id", "A", "B"} ||
                    row == std::vector<std::string>{"A", "B"}) continue;
                auto fail = [&](std::string const& message) {
                    throw std::runtime_error("Constraint file line " + std::to_string(lineNumber) + ": " + message);
                };
                if (row.size() != 2 && row.size() != 3) fail("expected A<TAB>B or id<TAB>A<TAB>B");
                size_t offset = row.size() == 3 ? 1 : 0;
                Group group{offset ? row[0] : "G" + std::to_string(parsed.size() + 1), {}, {}};
                if (group.id.empty() || !ids.insert(group.id).second) fail("empty or duplicate group ID");
                auto parseSide = [&](std::string const& text, std::vector<size_t>& side) {
                    std::unordered_set<size_t> seen;
                    for (auto const& label : fields(text, ',')) {
                        if (label.empty()) fail("empty species name");
                        auto it = names.find(label);
                        if (it == names.end()) fail("unknown species: " + label);
                        if (!seen.insert(it->second).second) fail("duplicate species in one side: " + label);
                        side.push_back(it->second);
                    }
                    if (side.size() < 2) fail("each side must contain at least two distinct species");
                };
                parseSide(row[offset], group.a); parseSide(row[offset + 1], group.b);
                std::unordered_set<size_t> a(group.a.begin(), group.a.end());
                for (size_t id : group.b) if (a.contains(id)) fail("the two sides must be disjoint");
                parsed.push_back(std::move(group));
            }
            if (input.bad()) throw std::runtime_error("Error reading constraint file: " + path);
        }
        for (size_t i = 0; i < parsed.size(); ++i) {
            for (size_t id : parsed[i].a) membership[id].push_back(2 * i);
            for (size_t id : parsed[i].b) membership[id].push_back(2 * i + 1);
        }
        // Commit atomically with respect to parse failures; never mutate during search.
        nTaxa_ = nTaxa; source_ = path; groups_ = std::move(parsed);
        membership_ = std::move(membership); initialized_ = true; ++generation_;
        stats.reset();
    }
    void prioritize(std::vector<size_t>& taxa) const {
        if (!active()) return;
        for (size_t id : taxa) if (id >= nTaxa_) throw std::runtime_error("Unknown taxon in insertion order");
        std::stable_partition(taxa.begin(), taxa.end(), [&](size_t id) { return !membership_[id].empty(); });
    }
};
inline Config config;

namespace detail {
inline bool bit(Bits const& bits, size_t id) { return (bits[id / 64] >> (id % 64)) & 1U; }
struct Shape {
    Node* root = nullptr;
    std::vector<Node*> nodes; // parents precede children
    std::vector<bool> present;
    size_t nLeaves = 0;
};
inline Shape inspect(Tree const& tree, bool requireComplete) {
    Shape shape; shape.root = tree.root(); shape.present.assign(config.nTaxa(), false);
    std::vector<std::pair<Node*, Node*>> stack;
    if (shape.root) stack.emplace_back(shape.root, nullptr);
    std::unordered_set<Node*> seen;
    while (!stack.empty()) {
        auto [node, parent] = stack.back(); stack.pop_back();
        if (!seen.insert(node).second) throw std::runtime_error("Tree has a cycle or repeated node");
        if (node->parent() != parent) throw std::runtime_error("Tree has inconsistent parent pointers");
        shape.nodes.push_back(node);
        Node* left = node->leftChild(); Node* right = node->rightChild();
        if (bool(left) != bool(right)) throw std::runtime_error("Internal tree node must have exactly two children");
        if (!left) {
            if (!node->has<size_t>(Tree::LEAF_ID)) throw std::runtime_error("Tree leaf has no species ID");
            size_t id = node->get<size_t>(Tree::LEAF_ID);
            if (id >= shape.present.size()) throw std::runtime_error("Tree contains an unknown species ID");
            if (shape.present[id]) throw std::runtime_error("Tree contains duplicate species ID " + std::to_string(id));
            shape.present[id] = true; ++shape.nLeaves;
        } else {
            if (node->has<size_t>(Tree::LEAF_ID)) throw std::runtime_error("Internal tree node carries a species ID");
            stack.emplace_back(right, node); stack.emplace_back(left, node);
        }
    }
    if (requireComplete && shape.nLeaves != config.nTaxa())
        throw std::runtime_error("Tree does not contain the complete species set");
    return shape;
}
inline std::int64_t bad(Counts const& side, Counts const& total) {
    std::int64_t result = 0;
    for (size_t i = 0; i < total.size(); i += 2)
        result += side[i] > 0 && side[i] < total[i] && side[i + 1] > 0 && side[i + 1] < total[i + 1];
    return result;
}
inline Counts plus(Counts const& a, Counts const& b) {
    Counts result(a.size()); for (size_t i = 0; i < a.size(); ++i) result[i] = a[i] + b[i]; return result;
}
inline Counts minus(Counts const& a, Counts const& b) {
    Counts result(a.size());
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i] < b[i]) throw std::runtime_error("Constraint count cache is inconsistent");
        result[i] = a[i] - b[i];
    }
    return result;
}
struct CountIndex {
    Node* root = nullptr;
    std::vector<Node*> nodes;
    std::vector<bool> present;
    std::unordered_map<Node*, Counts> counts;
    Counts total;
    size_t generation = 0;
    void build(Tree const& tree, bool requireLegal) {
        auto shape = inspect(tree, false);
        root = shape.root; nodes = std::move(shape.nodes); present = std::move(shape.present);
        counts.clear(); generation = config.generation();
        size_t width = 2 * config.groups().size();
        for (auto it = nodes.rbegin(); it != nodes.rend(); ++it) {
            Node* node = *it;
            Counts value(width);
            if (node->isLeaf()) {
                for (size_t dim : config.membership(node->get<size_t>(Tree::LEAF_ID))) ++value[dim];
            } else value = plus(counts.at(node->leftChild()), counts.at(node->rightChild()));
            counts.emplace(node, std::move(value));
        }
        total = root ? counts.at(root) : Counts(width);
        if (requireLegal) for (auto const& entry : counts)
            if (bad(entry.second, total)) throw std::runtime_error("Constraint local search requires a legal starting tree");
    }
    void checkGeneration() const {
        if (generation != config.generation()) throw std::runtime_error("Constraint configuration changed during cached search");
    }
};
} // namespace detail

struct GroupResult {
    std::string id;
    bool satisfied = false, inactive = false;
    std::vector<size_t> aSideSpecies;
};
struct Validation {
    bool passed = true;
    std::string reason;
    std::vector<GroupResult> groups;
};

// Independent validator: explicit leaf sets and real separating-edge witnesses.
// It does not use the simultaneously-split predicate or any search cache.
inline Validation evaluate(Tree const& tree, bool requireComplete) {
    auto shape = detail::inspect(tree, requireComplete);
    Validation result;
    if (!config.active()) return result;
    size_t words = (config.nTaxa() + 63) / 64;
    std::unordered_map<Node*, Bits> leaves;
    for (auto it = shape.nodes.rbegin(); it != shape.nodes.rend(); ++it) {
        Node* node = *it; Bits set(words);
        if (node->isLeaf()) {
            size_t id = node->get<size_t>(Tree::LEAF_ID); set[id / 64] |= std::uint64_t(1) << (id % 64);
        } else {
            auto const& l = leaves.at(node->leftChild()); auto const& r = leaves.at(node->rightChild());
            for (size_t w = 0; w < words; ++w) set[w] = l[w] | r[w];
        }
        leaves.emplace(node, std::move(set));
    }
    for (auto const& group : config.groups()) {
        GroupResult checked; checked.id = group.id;
        std::vector<size_t> a, b;
        for (size_t id : group.a) if (shape.present[id]) a.push_back(id);
        for (size_t id : group.b) if (shape.present[id]) b.push_back(id);
        checked.inactive = a.empty() || b.empty();
        checked.satisfied = checked.inactive;
        if (!checked.inactive) for (Node* node : shape.nodes) {
            if (node == shape.root) continue; // the display root has no real parent edge
            auto const& side = leaves.at(node);
            bool aIn = true, aOut = true, bIn = true, bOut = true;
            for (size_t id : a) { bool in = detail::bit(side, id); aIn &= in; aOut &= !in; }
            for (size_t id : b) { bool in = detail::bit(side, id); bIn &= in; bOut &= !in; }
            bool forward = aIn && bOut, reverse = aOut && bIn;
            if (!forward && !reverse) continue;
            checked.satisfied = true;
            for (size_t id = 0; id < shape.present.size(); ++id)
                if (shape.present[id] && detail::bit(side, id) == forward) checked.aSideSpecies.push_back(id);
            break;
        }
        if (!checked.satisfied) {
            result.passed = false;
            if (result.reason.empty()) result.reason = "No separating edge for constraint " + group.id;
        }
        result.groups.push_back(std::move(checked));
    }
    return result;
}
inline void validate(Tree const& tree, bool requireComplete, std::string context = {}) {
    config.stats.validations.fetch_add(1, std::memory_order_relaxed);
    try {
        auto result = evaluate(tree, requireComplete);
        if (!result.passed) throw std::runtime_error(result.reason);
    } catch (std::runtime_error const& error) {
        throw std::runtime_error(context.empty() ? error.what() : context + ": " + error.what());
    }
}

class PlacementMask {
    bool active_ = false;
    size_t generation_ = 0;
    std::unordered_map<Node*, bool> mask_;
public:
    PlacementMask(Tree const& tree, size_t taxon) : active_(config.active()), generation_(config.generation()) {
        if (!active_) return;
        detail::CountIndex index; index.build(tree, false);
        if (taxon >= index.present.size()) throw std::runtime_error("Unknown species requested for placement");
        if (index.present[taxon]) throw std::runtime_error("Placement species already occurs in the tree");
        if (!index.root) { mask_[nullptr] = true; return; }
        Counts extra(index.total.size()); for (size_t dim : config.membership(taxon)) ++extra[dim];
        Counts total = detail::plus(index.total, extra);
        std::int64_t rootBad = 0;
        for (auto const& item : index.counts) rootBad += detail::bad(item.second, total);
        std::unordered_map<Node*, std::int64_t> badAt;
        badAt[index.root] = rootBad;
        for (Node* node : index.nodes) {
            auto value = badAt.at(node); mask_[node] = value == 0;
            if (node->isLeaf()) continue;
            auto removed = detail::bad(index.counts.at(node), total);
            for (Node* child : {node->leftChild(), node->rightChild()}) {
                auto inserted = detail::bad(detail::plus(extra, index.counts.at(child)), total);
                badAt[child] = value - removed + inserted;
                if (badAt[child] < 0) throw std::runtime_error("Negative placement violation count");
            }
        }
    }
    bool allowed(Node* node) const {
        if (!active_) return true;
        if (generation_ != config.generation()) throw std::runtime_error("Stale placement constraint mask");
        bool result = mask_.contains(node) && mask_.at(node);
        config.stats.placementChecks.fetch_add(1, std::memory_order_relaxed);
        if (!result) config.stats.placementRejected.fetch_add(1, std::memory_order_relaxed);
        return result;
    }
};

class NNIContext {
    detail::CountIndex index_;
    bool ready_ = false, pending_ = false;
    Node* moved_ = nullptr;
    Node* grandparent_ = nullptr;
    Counts oldGrandparent_;
    bool check(Node* x) const {
        if (!ready_) throw std::runtime_error("NNI constraint context has not been prepared");
        index_.checkGeneration();
        if (!x || !index_.counts.contains(x) || x->isRoot() || x->parent()->isRoot()) return false;
        Node* g = x->parent()->parent();
        return !detail::bad(detail::minus(index_.counts.at(g), index_.counts.at(x)), index_.total);
    }
public:
    void prepare(Tree const& tree) {
        ready_ = false; pending_ = false;
        if (!config.active()) return;
        index_.build(tree, true); ready_ = true;
    }
    bool allow(Node* x) const {
        if (!config.active()) return true;
        bool result = check(x);
        config.stats.nniChecks.fetch_add(1, std::memory_order_relaxed);
        if (!result) config.stats.nniRejected.fetch_add(1, std::memory_order_relaxed);
        return result;
    }
    void before(Node* x) {
        if (!config.active()) return;
        if (pending_) throw std::runtime_error("Unfinished NNI constraint update");
        if (!check(x)) throw std::runtime_error("Attempted forbidden NNI move");
        moved_ = x; grandparent_ = x->parent()->parent(); oldGrandparent_ = index_.counts.at(grandparent_);
        // pruneAbove deletes p. Erase before deletion, including possible address reuse by the new h.
        index_.counts.erase(x->parent()); pending_ = true;
    }
    void after(Node* x) {
        if (!config.active()) return;
        if (!pending_ || x != moved_) throw std::runtime_error("NNI update does not match the prepared move");
        index_.checkGeneration();
        Node* h = x->parent();
        if (!h || grandparent_->parent() != h ||
            !((h->leftChild() == x && h->rightChild() == grandparent_) ||
              (h->rightChild() == x && h->leftChild() == grandparent_)))
            throw std::runtime_error("Unexpected topology after NNI move");
        index_.counts[grandparent_] = detail::minus(oldGrandparent_, index_.counts.at(x));
        index_.counts[h] = std::move(oldGrandparent_);
        if (index_.root == grandparent_) index_.root = h;
        // h inherits old g's complete leaf set. Ancestor counts are unchanged.
        pending_ = false; moved_ = nullptr; grandparent_ = nullptr;
    }
};

class SPRContext {
    detail::CountIndex index_;
    bool ready_ = false, pruneReady_ = false;
    std::unordered_map<Node*, bool> mask_;
public:
    void prepare(Tree const& tree) {
        ready_ = false; pruneReady_ = false;
        if (!config.active()) return;
        index_.build(tree, true); ready_ = true;
    }
    void beginPrune(Node* slice) {
        if (!config.active()) return;
        if (!ready_) throw std::runtime_error("SPR constraint context has not been prepared");
        index_.checkGeneration();
        if (!slice || !index_.counts.contains(slice)) throw std::runtime_error("Unknown SPR prune node");
        pruneReady_ = false; mask_.clear();
        config.stats.sprPrunes.fetch_add(1, std::memory_order_relaxed);
        Counts const& s = index_.counts.at(slice);
        Counts remainder = detail::minus(index_.total, s);
        std::unordered_set<Node*> ancestors;
        for (Node* node = slice; node; node = node->parent()) ancestors.insert(node);
        auto residual = [&](Node* node) -> Counts {
            if (ancestors.contains(node)) return detail::minus(index_.counts.at(node), s);
            return index_.counts.at(node);
        };
        std::unordered_map<Node*, std::int64_t> z;
        std::vector<Node*> stack{index_.root};
        z[index_.root] = 0;
        while (!stack.empty()) {
            Node* node = stack.back(); stack.pop_back();
            if (node == slice || node->isLeaf()) continue;
            Node* left = node->leftChild(); Node* right = node->rightChild();
            Counts l = residual(left), r = residual(right);
            Counts outside = detail::minus(remainder, detail::plus(l, r));
            auto up = detail::bad(detail::plus(s, outside), index_.total);
            z[left] = z.at(node) - up + detail::bad(detail::plus(s, l), index_.total);
            z[right] = z.at(node) - up + detail::bad(detail::plus(s, r), index_.total);
            stack.push_back(right); stack.push_back(left);
        }
        auto baseline = z.at(slice);
        for (auto const& entry : z) {
            if (entry.second < baseline) throw std::runtime_error("SPR violation count is below the legal baseline");
            mask_[entry.first] = entry.second == baseline;
        }
        // Includes the original position and parent/sibling aliases; structural flags decide whether to move.
        pruneReady_ = true;
    }
    bool allowed(Node* node) const {
        if (!config.active()) return true;
        if (!pruneReady_) throw std::runtime_error("SPR prune constraint mask has not been prepared");
        index_.checkGeneration();
        bool result = mask_.contains(node) && mask_.at(node);
        config.stats.sprChecks.fetch_add(1, std::memory_order_relaxed);
        if (!result) config.stats.sprRejected.fetch_add(1, std::memory_order_relaxed);
        return result;
    }
};
} // namespace constrained_search
#endif
