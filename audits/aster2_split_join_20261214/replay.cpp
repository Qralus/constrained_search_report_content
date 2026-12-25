#include "optimization_algorithm.hpp"
#include "driver.hpp"
#include "newick.hpp"
#include "astral.hpp"
#include "caster.hpp"
#include <bit>

using namespace std;
using Tree = common::AnnotatedBinaryTree;

// Slots 0..7 always have exactly one raw candidate + its NNI refinement.
// There are C(8,4) ways to keep four ordinary and four divided orders.
template<class Data>
void replay(Data const& data, string const& path) {
    using Color=typename Data::ParentClass;
    using Alg=optimization_algorithm::Procedure<optimization_algorithm::DefaultProcedureAttributes<Color>>;
    size_t n=common::taxonName2ID.nTaxa();
    Color color(data);
    typename Alg::ThreadPool pool(1,0,data.nElements());
    auto score=[&](Tree& t){
        typename Alg::Placement pl(color,pool,t,1);
        return pl.scoreTree();
    };
    auto trees=newick::readGuideTrees(path);
    if(trees.size()!=32 || n!=common::taxonName2ID.nTaxa())
        throw runtime_error("Expected two batches of eight raw and eight NNI trees");
    for (auto& t:trees) {
        set<size_t> ids;
        for(auto* u:t.leaves()) ids.insert(u->get<size_t>(Tree::LEAF_ID));
        if(ids.size()!=n || t.leaves().size()!=n) throw runtime_error("Bad leaves");
        score(t);
    }
    cout<<setprecision(16);
    for(unsigned mask=0; mask<256; ++mask) {
        if (popcount(mask)!=4 && mask!=0 && mask!=255) continue;
        typename Alg::Random rng;
        typename Alg::ConstrainedDP dp(rng,n,1);
        for(unsigned i=0;i<8;++i) {
            unsigned j=(mask>>i&1u)*16+2*i;
            dp.addTree(trees[j]); dp.addTree(trees[j+1]);
        }
        Tree t=dp.optimalUnrootedTree(Color::ZERO);
        cout<<mask<<'\t'<<score(t)<<'\t';
        t.displaySimpleNewick(cout)<<'\n';
    }
}
int main(int argc,char** argv) try {
    if(argc!=4) throw invalid_argument("replay mode input trees");
    ARG.set("input",string(argv[2]));
    ARG.set("chunk",size_t(10000));
    using Cast=caster::Color<caster::StepwiseColorDefaultAttributes<unsigned short,unsigned short>>;
    using UW=astral::Color<astral::StepwiseColorDefaultAttributes<long long,false,false>>;
    if(string(argv[1])=="caster") replay(caster::DriverHelper::read<Cast::SharedConstData>(),argv[3]);
    else if(string(argv[1])=="4") replay(astral::DriverHelper::read<UW::SharedConstData>(),argv[3]);
    else throw invalid_argument("unknown replay mode");
    return 0;
} catch(exception const& e) {
    cerr<<e.what()<<'\n';
    return 1;
}
