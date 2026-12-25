#include "optimization_algorithm.hpp"
#include "driver.hpp"
#include "astral.hpp"
#include "caster.hpp"
#include "sister.hpp"
#include "affinity.hpp"
#include "sites.hpp"
#include "divide.hpp"
#include "join.hpp"
#include "limb.hpp"
namespace pilot {
using namespace std;
using Clock=chrono::steady_clock;
double seconds(Clock::time_point t){return chrono::duration<double>(Clock::now()-t).count();}
Tree sampleNJ(Matrix d,size_t k,uint64_t seed){
    mt19937_64 gen(seed);
    size_t n=d.size(); List active(n); iota(active.begin(),active.end(),0);
    vector<double> sum(n); vector<Tree> t(n);
    for(size_t i:active){
        t[i].emplaceRoot(Tree::LEAF_ID,i);
        for(size_t j:active) if(j!=i) sum[i]+=d[i][j];
    }
    while(active.size()>2){
        size_t m=active.size(),a=n,b=n;
        double best=numeric_limits<double>::infinity();
        for(size_t z=0;z<min(m,k);++z){
            swap(active[z],active[uniform_int_distribution<size_t>(z,m-1)(gen)]);
            size_t i=active[z];
            for(size_t j:active) if(i!=j){
                double q=(m-2)*d[i][j]-sum[i]-sum[j];
                if(q<best){a=i;b=j;best=q;}
            }
        }
        if(a==n) throw runtime_error("invalid Q");
        t[a].regraftRoot(t[b]); sum[a]=0;
        for(size_t j:active) if(j!=a && j!=b){
            double u=(d[a][j]+d[b][j]-d[a][b])/2;
            sum[j]+=u-d[a][j]-d[b][j]; sum[a]+=u;
            d[a][j]=d[j][a]=u;
        }
        active.erase(find(active.begin(),active.end(),b));
    }
    t[active[0]].regraftRoot(t[active[1]]); return move(t[active[0]]);
}
template<class Data> void experiment(Data const& data,uint64_t seed){
    using C=typename Data::ParentClass;
    using Alg=typename Run<C>::Alg; using DP=typename Alg::ConstrainedDP;
    size_t n=common::taxonName2ID.nTaxa();
    auto start=Clock::now(); Matrix p;
    if constexpr(stepwise_colorable::SET_QUADRIPARTITION_MODE<C>) p=affinity(data);
    else p=caster_affinity(data,n);
    double hi=-numeric_limits<double>::infinity();
    for(size_t i=0;i<n;++i) for(size_t j=0;j<i;++j) hi=max(hi,p[i][j]);
    for(size_t i=0;i<n;++i) for(size_t j=0;j<i;++j) p[j][i]=p[i][j]=hi-p[i][j];
    cout<<"setup\t"<<n<<'\t'<<data.nElements()<<'\t'<<seconds(start)<<endl;
    vector<Tree> trees(24); double elapsed[24]; string labels[]={"r32","r64","r8","mix"};
    for(int i=0;i<24;++i){
        auto t0=Clock::now();
        trees[i]=sampleNJ(p,i<8?32:i<16?64:8,seed+i%8);
        elapsed[i]=seconds(t0);
    }
    Run<C> r(data); typename Alg::Random hashes[4]; vector<unique_ptr<DP>> pools;
    for(auto& h:hashes) pools.emplace_back(make_unique<DP>(h,n,1));
    for(int i=0;i<24;++i){
        Tree& t=trees[i]; auto leaves=ids(t); sort(leaves.begin(),leaves.end());
        if(leaves.size()!=n) throw runtime_error("bad leaf count");
        for(size_t j=0;j<n;j++) if(leaves[j]!=j) throw runtime_error("bad leaf id");
        auto add=[&](){pools[i/8]->addTree(t); if(i>=8 && i%8<4) pools[3]->addTree(t);};
        auto t0=Clock::now(); double before=r.score(t); double cost=seconds(t0); add();
        ostringstream raw; t.displaySimpleNewick(raw);
        t0=Clock::now(); r.nni(t); double after=r.score(t); cost+=seconds(t0); add();
        cout<<"tree\t"<<labels[i/8]<<'\t'<<i%8<<'\t'<<elapsed[i]<<'\t'<<before<<'\t'<<after<<'\t'<<raw.str()<<'\t';
        t.displaySimpleNewick(cout)<<'\t'<<cost<<endl;
    }
    for(int j=0;j<4;j++){
        auto t=pools[j]->optimalUnrootedTree(C::ZERO);
        cout<<"dp\t"<<labels[j]<<'\t'<<r.score(t)<<'\t'; t.displaySimpleNewick(cout)<<endl;
    }
}
}
int main(int argc,char** argv) try {
    using namespace std;
    if(argc!=4) throw invalid_argument("pilot mode input seed");
    ARG.set("input",string(argv[2])); ARG.set("chunk",size_t(10000)); cout<<setprecision(16);
    using Cast=caster::Color<caster::StepwiseColorDefaultAttributes<unsigned short,unsigned short>>;
    using UW=astral::Color<astral::StepwiseColorDefaultAttributes<long long,false,false>>;
    if(string(argv[1])=="caster") pilot::experiment(caster::DriverHelper::read<Cast::SharedConstData>(),stoull(argv[3]));
    else if(string(argv[1])=="4") pilot::experiment(astral::DriverHelper::read<UW::SharedConstData>(),stoull(argv[3]));
    else throw invalid_argument("unknown mode");
    return 0;
} catch(std::exception const& e){std::cerr<<e.what()<<std::endl;return 1;}
