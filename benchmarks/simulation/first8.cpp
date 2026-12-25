// One exact ordinary candidate from ASTER-PS's first batch, or a full-data
// rescore of a production trace. No differences to placement or ASTRAL.
#include "../constrained_search/adapter.hpp"
#include "driver.hpp"
#include "newick.hpp"
#include "astral.hpp"
#include <sstream>
#include <chrono>
using namespace std;
using C=astral::Color<astral::StepwiseColorDefaultAttributes<long long,false,false>>;
using Alg=optimization_algorithm::Procedure<constrained_search::Attributes<C>>;
using Tree=common::AnnotatedBinaryTree;
using Clock=chrono::steady_clock;
double sec(Clock::time_point t){return chrono::duration<double>(Clock::now()-t).count();}
string nw(Tree& t){ostringstream s;t.displaySimpleNewick(s);return s.str();}
long long trip(Tree::Node* u,ostringstream& s){
    if(u->isLeaf())return 0;
    auto q=u->get<long long>(Tree::TRIPARTITION_SCORE);
    s<<' '<<q;
    auto left=trip(u->leftChild(),s);
    return left+trip(u->rightChild(),s)+(u->isRoot()?0:q);
}
int main(int argc,char**argv) try {
    if(argc<5)throw invalid_argument("genes group|- index minimum [trace.nw]");
    ARG.set("input",string(argv[1]));ARG.set("mode",size_t(4));ARG.set("subsample-min",size_t(stoull(argv[4])));
    auto data=astral::DriverHelper::read<C::SharedConstData>();
    const size_t n=data.nTaxa,m=data.nElements();
    constrained_search::config.load(string(argv[2])=="-"?"":argv[2],n);
    size_t id=stoull(argv[3]),minimum=ARG.get<size_t>("subsample-min");
    if(id>=8 || minimum!=5000 || m>=minimum || m<1)throw logic_error("Requires single-partition runs");
    Alg::Random gen;
    Alg::ConstrainedDP dp(gen,n,1);
    C color(data);
    vector<size_t> order;
    for(size_t j=0;j<=id;++j)order=Alg::TAXON_ORDER(gen,n,1);
    cout<<setprecision(15);
    auto score=[&](Tree& t,ostringstream& s){
        Alg::TP_ST job(Alg::prereq_TP_ST(1,0,m,1));
        t=job(color,t);
        constrained_search::addLegalTree(dp,t);
        auto val=t.get<long long>(Tree::SCORE);
        if(trip(t.root(),s)!=val)throw logic_error("Incorrect tripartitions");
        return val;
    };
    auto t0=Clock::now();
    Tree t;vector<Tree> logged;
    if(argc==6) {
        logged=newick::readGuideTrees(argv[5]);
        if(logged.size()!=2)throw invalid_argument("two trees expected");
        t=logged[0];
    }else if(n>=200) {
        Alg::TwoStep proc(1,0,m,1); t=proc(color,order);
    }else{
        Alg::ThreadPool pool(1,0,m);Alg::Recursive rp(1);rp(color,pool,t,order);
    }
    double build=sec(t0);cerr<<"built "<<n<<" "<<m<<" "<<build<<endl;
    ostringstream raw,nn;
    t0=Clock::now();auto a=score(t,raw);double sa=sec(t0);
    auto x=nw(t);t0=Clock::now();
    if(argc==6)t=logged[1];
    else{
        Alg::TP3_NNI job(Alg::prereq_TP3_NNI(1,0,m,1));t=job(color,t);
    }
    double tn=sec(t0);
    t0=Clock::now();auto b=score(t,nn);double sb=sec(t0);
    cout<<"T"<<id<<"\t1\t"<<build<<'\t'<<sa<<'\t'<<tn<<'\t'<<sb<<'\t'<<a<<'\t'<<b<<'\t'<<x<<'\t'<<nw(t)<<'\t'<<raw.str()<<'\t'<<nn.str()<<'\t';
    for(size_t i=0;i<n;++i)cout<<(i?",":"")<<common::taxonName2ID[order[i]];
    auto& stats=constrained_search::config.stats;
    cout<<'\t'<<stats.placementChecks<<'\t'<<stats.placementRejected<<'\t'<<stats.nniChecks<<'\t'<<stats.nniRejected<<'\t'<<stats.sprChecks<<'\t'<<stats.sprRejected<<'\t'<<stats.backtracks<<'\t'<<m<<endl;
    return 0;
}catch(exception const& e){cerr<<e.what()<<endl;return 2;}
