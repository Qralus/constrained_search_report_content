// Timing replay of five sets of eight saved raw trees. No candidate generation.
#include "optimization_algorithm.hpp"
#include "driver.hpp"
#include "newick.hpp"
#include "astral.hpp"
#include <chrono>
#include <set>
using namespace std;
using Tree = common::AnnotatedBinaryTree;
using UW=astral::Color<astral::StepwiseColorDefaultAttributes<long long,false,false>>;
using Alg=optimization_algorithm::Procedure<optimization_algorithm::DefaultProcedureAttributes<UW>>;
using Timer=chrono::steady_clock;
double delta(Timer::time_point t){return chrono::duration<double>(Timer::now()-t).count();}
int main(int argc,char**argv) try {
    if(argc!=3)throw invalid_argument("replay input raw.nw");
    ARG.set("input",string(argv[1]));
    ARG.set("chunk",size_t(10000));
    auto data=astral::DriverHelper::read<UW::SharedConstData>();
    size_t n=common::taxonName2ID.nTaxa();
    auto trees=newick::readGuideTrees(argv[2]);
    if(trees.size()!=40||common::taxonName2ID.nTaxa()!=n) throw runtime_error("candidate count or names");
    for(auto& t:trees){
        set<size_t> ids;
        for(auto* u:t.leaves())ids.insert(u->get<size_t>(Tree::LEAF_ID));
        if(ids.size()!=n||t.leaves().size()!=n)throw runtime_error("unexpected leaf set");
    }
    UW color(data);
    Alg::ThreadPool pool(1,0,data.nElements());
    Alg::ThreadPool3 pool3(1,0,data.nElements());
    auto score=[&](Tree& t){Alg::Placement pl(color,pool,t,1);return pl.scoreTree();};
    Alg::Random hashes[5];
    vector<unique_ptr<Alg::ConstrainedDP>> pools;
    for(auto& h:hashes)pools.push_back(make_unique<Alg::ConstrainedDP>(h,n,1));
    cout<<setprecision(16);
    // Cycle the starting method in each round. Within each method use original order.
    for(int i=0;i<8;i++)for(int pos=0;pos<5;pos++){
        int g=(pos+i)%5;
        auto& dp=*pools[g];
        auto& t=trees[g*8+i];
        auto start=Timer::now(); auto raw=score(t); double score_s=delta(start);
        start=Timer::now(); dp.addTree(t); double add_s=delta(start);
        start=Timer::now(); {Alg::NNIAlg nni(color,pool3,t,1); nni.performNNI();} double nni_s=delta(start);
        start=Timer::now(); auto after=score(t); score_s+=delta(start);
        start=Timer::now(); dp.addTree(t); add_s+=delta(start);
        cout<<"tree\t"<<g<<'\t'<<i<<'\t'<<raw<<'\t'<<after<<'\t'<<score_s<<'\t'<<nni_s<<'\t'<<add_s<<'\t';
        t.displaySimpleNewick(cout)<<endl;
    }
    for(int g=0;g<5;g++){
        auto start=Timer::now(); auto t=pools[g]->optimalUnrootedTree(UW::ZERO);
        double dp_s=delta(start);
        start=Timer::now(); auto final=score(t); double final_s=delta(start);
        cout<<"dp\t"<<g<<'\t'<<final<<'\t'<<dp_s<<'\t'<<final_s<<'\t';
        t.displaySimpleNewick(cout)<<endl;
    }
    return 0;
}catch(exception const& e){cerr<<e.what()<<endl;return 1;}
