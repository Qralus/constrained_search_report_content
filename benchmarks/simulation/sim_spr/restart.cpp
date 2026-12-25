// Re-enter the whole-tree refinement step of ASTER-PS, without any placement
// or new DP. Preserve ordered Newick throughout, including the displayed root.
#include "../constrained_search/adapter.hpp"
#include "driver.hpp"
#include "newick.hpp"
#include "astral.hpp"
#include <sstream>

using Color = astral::Color<astral::StepwiseColorDefaultAttributes<long long,false,false>>;
using Alg = optimization_algorithm::Procedure<constrained_search::Attributes<Color>>;
using Tree = common::AnnotatedBinaryTree;

int main(int argc,char** argv) try {
    if (argc != 8)
        throw std::invalid_argument("restart genes groups|- dp9.nw expected_F threads max_rounds combo|single|score|nni");
    const long long expected = std::stoll(argv[4]);
    const size_t nThreads = std::stoull(argv[5]), limit = std::stoull(argv[6]);
    const std::string mode = argv[7];
    if ((mode!="combo" && mode!="single" && mode!="score" && mode!="nni")
            || nThreads==0 || nThreads>1000 || limit==0 || limit>10000)
        throw std::invalid_argument("Invalid mode, thread count or limit");
    ARG.set("input",std::string(argv[1]));
    ARG.set("mode",size_t(4));
    ARG.set("v3-log",std::string("stages.tsv"));
    auto data = astral::DriverHelper::read<Color::SharedConstData>();
    const auto nElements=data.nElements();
    if ((data.nTaxa!=200 && data.nTaxa!=1000) || nElements!=1000)
        throw std::invalid_argument("Unexpected simulation size");
    constrained_search::config.load(std::string(argv[2])=="-"?"":argv[2],data.nTaxa);
    auto trees = newick::readGuideTrees(argv[3]);
    if (trees.size()!=1) throw std::runtime_error("Expected a single DP tree");
    auto& tree = trees.front();
    std::ifstream input(argv[3]);
    std::string line;
    std::getline(input,line);
    std::ostringstream saved;
    tree.displaySimpleNewick(saved);
    if (line!=saved.str()) throw std::runtime_error("Newick reader changed the orientation");
    std::vector<size_t> ids;
    for (auto* leaf:tree.leaves()) ids.push_back(leaf->get<size_t>(Tree::LEAF_ID));
    std::sort(ids.begin(),ids.end());
    if (ids.size()!=data.nTaxa) throw std::runtime_error("Unexpected leaf count");
    for (size_t i=0;i<ids.size();++i)
        if (ids[i]!=i) throw std::runtime_error("Unexpected leaf ID");
    spr_v1::single_only = mode=="single";
    Color color(data);
    auto& trace = aster_ps::trace;
    trace.begin();
    trace.batch=1;
    constexpr int verbose=1;
    auto score = [&](Tree t) {
        Alg::TP_ST job(Alg::prereq_TP_ST(nThreads,0,nElements,verbose+1));
        return job(color,t);
    };
    auto nni = [&](Tree t) {
        Alg::TP3_NNI job(Alg::prereq_TP3_NNI(nThreads,0,nElements,verbose+1));
        t=job(color,t);
        return score(t);
    };
    auto value = [](Tree& t){return t.get<Color::score_t>(Tree::SCORE);};
    // This call also applies the production makeLeftHeavyByLeafCount step.
    Tree current=score(tree);
    if (value(current)!=expected) throw std::runtime_error("DP score mismatch");
    trace.record("pool_dp",0,Color::ZERO,value(current),current);
    if (mode!="score") {
        for (size_t round=1;round<=limit;++round) {
            const auto start=value(current);
            Tree next=nni(current.deepCopy());
            trace.record("nni",round,start,value(next),next);
            if (value(next)>start+Color::EPSILON) current=next;
            if (mode=="nni") break;
            const auto before=value(current);
            Tree trial=current.deepCopy();
            {
                spr_v1::Search<Color>::ThreadPool pool(nThreads,0,nElements);
                spr_v1::Search<Color> search(color,pool,trial,verbose+1);
                search.spr_place();
            }
            if (spr_v1::last_run.selected) {
                trial=score(trial);
                if (value(trial)>before+Color::EPSILON) current=trial;
            }
            trace.record("spr",round,before,value(current),current,true);
            if (!(value(current)>start+Color::EPSILON)) break;
        }
    }
    if(constrained_search::config.active()) constrained_search::validate(current,true,"Refinement result");
    trace.record("final",0,value(current),value(current),current);
    current.displaySimpleNewick(std::cout)<<std::endl;
    return 0;
} catch (std::exception const& error) {
    std::cerr<<error.what()<<std::endl;
    return 2;
}
