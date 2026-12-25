// Build with C++20 and -static. Optionally pass an absolute path to move_groups.tsv.
#include <filesystem>
#include "../src/astral.hpp"
#include "../src/newick.hpp"
#include "../src/placement_algorithm.hpp"
#include "../src/spr_dp/plugin.hpp"

using Tree = common::AnnotatedBinaryTree;
using Color = astral::Color<astral::StepwiseColorDefaultAttributes<long long, false, false>>;
using Placement = placement_algorithm::StepwiseColorPlacement<
    placement_algorithm::StepwiseColorPlacementDefaultAttributes<Color>>;

static void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

static Tree parse(const std::string& text) {
    newick::Newick nwk(text);
    nwk.arbitrarilyResolve();
    std::vector<std::unique_ptr<Tree::BinaryCladogram>> nodes;
    return Tree(*newick::detail::buildCladogram(nwk.root(), nodes));
}

// Independent oracle: enumerate disjoint paths as vertex bitsets on eight leaves.
static unsigned path(const spr_v1::Topology& t, int from, int to, int skip = -1) {
    if (from == to) return 1u << from;
    for (int v : t.neighbors[from]) {
        if (v < 0 || v == skip) continue;
        auto rest = path(t, v, to, from);
        if (rest) return rest | (1u << from);
    }
    return 0;
}

static long long brute(const std::vector<std::pair<unsigned, long long>>& items,
                       size_t start = 0, unsigned used = 0) {
    long long best = 0;
    for (size_t i = start; i < items.size(); ++i) {
        auto [vertices, score] = items[i];
        if (!(vertices & used))
            best = std::max(best, score + brute(items, i + 1, used | vertices));
    }
    return best;
}

int main(int argc, char** argv) try {
    const auto file = argc > 1 ? std::string(argv[1]) :
        (std::filesystem::absolute(argv[0]).parent_path().parent_path() /
         "tests" / "move_groups.tsv").string();
    for (char c = 'a'; c <= 'h'; ++c) common::taxonName2ID[std::string(1, c)];
    const std::string reference = "((((a,c),b),d),(e,(g,(f,h))));";
    std::string_view input(reference);
    astral::DriverHelper::Node gene(input);
    gene.huffman();
    Color::SharedConstData data;
    data.nTaxa = common::taxonName2ID.nTaxa();
    data.elements.emplace_back();
    data.elements.back().root.reset(gene.convert<Color>(0., 1.));
    Color color(data);
    Placement::ThreadPool full(1, 0, data.nElements());
    spr_v1::Search<Color>::ThreadPool quad(1, 0, data.nElements());
    auto score = [&](Tree& t) { return Placement(color, full, t).scoreTree(); };
    size_t checked = 0, rejected = 0, runs = 0;
    bool jointImprovement = false;
    for (bool active : {false, true}) {
        constrained_search::config.load(active ? file : "", data.nTaxa);
        for (const std::string& nwk : std::vector<std::string>{
             "((((a,b),c),d),(e,(f,(g,h))));", "(a,(b,(c,(d,(e,(f,(g,h)))))));",
             "(((a,c),(b,d)),((e,f),(g,h)));", reference}) {
            Tree original = parse(nwk);
            constrained_search::validate(original, true);
            auto base = score(original);
            spr_v1::Topology topology(original);
            const auto all = spr_v1::scoreMoves(color, quad, topology);
            constrained_search::DirectedSprMask mask(topology.taxon);
            const auto filtered = spr_v1::scoreMoves(color, quad, topology, &mask);
            check(all.size() == 120 && mask.total == all.size(), "Incorrect candidate count");
            check(mask.legal == filtered.size(), "Incorrect legal count");
            size_t legal = 0;
            long long best = 0;
            std::vector<std::pair<unsigned, long long>> items;
            for (size_t i = 0; i < all.size(); ++i) {
                const auto& m = all[i];
                Tree moved = topology.apply(all, {i});
                check(score(moved) - base == m.gain, "Single move gain mismatch");
                ++checked;
                if (!constrained_search::evaluate(moved, true).passed) {
                    ++rejected;
                    continue;
                }
                const auto& f = filtered.at(legal++);
                check(m.cut == f.cut && m.sourceInside == f.sourceInside &&
                      m.targetNear == f.targetNear && m.targetFar == f.targetFar &&
                      m.gain == f.gain, "Directed mask disagrees with real separating edges");
                best = std::max(best, m.gain);
                if (m.gain > 0) items.emplace_back(path(topology, m.cut, m.targetNear), m.gain);
            }
            check(legal == mask.legal, "Unexpected mask entries");
            const auto optimal = brute(items);
            if (active && optimal > best) jointImprovement = true;
            for (bool single : {false, true}) {
                auto tree = original.deepCopy();
                spr_v1::single_only = single;
                spr_v1::Search<Color>(color, quad, tree).spr_place();
                const auto s = spr_v1::last_run;
                constrained_search::validate(tree, true);
                check(s.total == all.size() && s.legal == legal, "Search mask count mismatch");
                check(s.best == best && s.gain == (single ? best : optimal), "Selection mismatch");
                check((!single || s.selected <= 1) && (s.selected == 0) == (best == 0),
                      "Wrong move count");
                check(score(tree) - base == s.gain, "Reconstructed joint gain mismatch");
                ++runs;
            }
        }
    }
    check(rejected && jointImprovement, "Test failed to exercise constraints or packing");
    // The reference disagrees with the required four-versus-four split.
    // Its only improving step is forbidden, even in single-move mode.
    std::string_view discordant("((((a,b),c),e),(d,(f,(g,h))));");
    astral::DriverHelper::Node altered(discordant);
    altered.huffman();
    Color::SharedConstData other;
    other.nTaxa = data.nTaxa;
    other.elements.emplace_back();
    other.elements.back().root.reset(altered.convert<Color>(0., 1.));
    Color conflict(other);
    for (bool active : {false, true}) {
        constrained_search::config.load(active ? file : "", data.nTaxa);
        auto tree = parse("((((a,b),c),d),(e,(f,(g,h))));");
        spr_v1::single_only = true;
        spr_v1::Search<Color>(conflict, quad, tree).spr_place();
        check((spr_v1::last_run.best == 0) == active, "Forbidden gain was not excluded");
        constrained_search::validate(tree, true);
    }
    std::cout << "PASS candidates=" << checked << " rejected=" << rejected
              << " selection_runs=" << runs << '\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr << "FAIL " << e.what() << '\n';
    return 1;
}
