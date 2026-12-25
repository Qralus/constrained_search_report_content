#pragma once
#include <chrono>
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace aster_ps {
inline void addArguments() {
    ARG.addArgument('\0', "no-divide", "flag", "Omit the extra divide-and-join candidate for an ablation", 2, true);
    ARG.addArgument('\0', "spr-single", "flag", "Choose only the best legal move from the same SPR scan", 2, true);
    ARG.addArgument('\0', "max-batches", "integer", "Optional batch cap (0 = run until no improvement)", 2, true, true, "0");
    ARG.addArgument('\0', "v3-log", "string", "Path to the per-stage TSV (scores, moves, trees)", 2, true, false);
}
struct Trace {
    using Clock = std::chrono::steady_clock;
    size_t batch = 0;
    std::ofstream file;
    Clock::time_point start = Clock::now();

    void begin() {
        batch = 0;
        if (file.is_open()) file.close();
        if (ARG.has("v3-log")) {
            file.open(ARG.get<std::string>("v3-log"));
            if (!file) throw std::runtime_error("Cannot open --v3-log");
            file << "batch\tstage\tindex\tbefore\tscore\tseconds\ttotal\tlegal\tselected\tbest_local\tplanned_local\ttree\n";
        }
        start = Clock::now();
    }
    template<class Score>
    void record(char const* stage, size_t i, Score before, Score after, common::AnnotatedBinaryTree& tree, bool spr=false) {
        auto end = Clock::now();
        if (file.is_open()) {
            auto v = spr ? spr_v1::last_run : spr_v1::RunStatistics{};
            file << std::setprecision(20) << batch << '\t' << stage << '\t' << i << '\t' << before << '\t' << after << '\t'
                 << std::chrono::duration<double>(end-start).count() << '\t' << v.total << '\t' << v.legal << '\t'
                 << v.selected << '\t' << v.best << '\t' << v.gain << '\t';
            tree.displaySimpleNewick(file) << std::endl;
            if (!file) throw std::runtime_error("Cannot write --v3-log");
        }
        start = Clock::now();
    }
};
inline thread_local Trace trace;
}
