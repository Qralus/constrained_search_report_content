// Frozen candidate experiment. Use the production pool gate and original DP.
// Hold the ordered placement/NNI outputs and all tripartition weights fixed.
#include "../constrained_search/adapter.hpp"
#include "driver.hpp"
#include "newick.hpp"
#include "astral.hpp"
#include "../divide/plan_check.hpp"
#include <filesystem>
#include <sstream>
using C=astral::Color<astral::StepwiseColorDefaultAttributes<long long,false,false>>;
using Alg=optimization_algorithm::Procedure<constrained_search::Attributes<C>>;
using Tree=common::AnnotatedBinaryTree;
long long restore(Tree::Node* u, std::istream& stream) {
    if(u->isLeaf())return 0;
    long long q;
    if(!(stream>>q))throw std::runtime_error("truncated scores");
    u->set(Tree::TRIPARTITION_SCORE,q);
    auto l=restore(u->leftChild(),stream);
    return l+restore(u->rightChild(),stream)+(u->isRoot()?0:q);
}
int main(int argc,char** argv) try {
    if(argc!=4)throw std::invalid_argument("replay genes groups|- pool9");
    ARG.set("input",std::string(argv[1]));ARG.set("mode",size_t(4));
    auto data=astral::DriverHelper::read<C::SharedConstData>();
    constrained_search::config.load(std::string(argv[2])=="-"?"":argv[2],data.nTaxa);
    std::string base=argv[3];
    auto folder=std::filesystem::path(base).parent_path();
    std::ifstream plan(folder/"plan.txt");
    auto guide=newick::readGuideTrees((folder.parent_path()/"guide.nw").string());
    ada_divide::verify_first_plan(guide.at(0),data.nTaxa,plan);
    auto trees=newick::readGuideTrees(base+".nw");
    if(trees.size()!=18)throw std::runtime_error("pool length");
    std::ifstream scores(base+".scores"), strings(base+".nw");
    for(size_t count:{16,18}) {
        scores.clear();scores.seekg(0);strings.clear();strings.seekg(0);
        Alg::Random gen; Alg::ConstrainedDP dp(gen,data.nTaxa,1);
        for(size_t j=0;j<count;++j){
            auto& t=trees.at(j);
            std::string line;strings>>line;
            std::ostringstream os;t.displaySimpleNewick(os);
            if(os.str()!=line || t.leaves().size()!=data.nTaxa)throw std::logic_error("orientation or leaf set changed");
            long long raw;
            if(!(scores>>raw) || restore(t.root(),scores)!=raw)throw std::runtime_error("score mismatch");
            constrained_search::addLegalTree(dp,t);
        }
        auto out=dp.optimalUnrootedTree(C::ZERO);
        out.displaySimpleNewick(std::cout<<count/2<<'\t')<<std::endl;
    }
    return 0;
} catch(std::exception const& e){ std::cerr<<e.what()<<std::endl;return 2; }
