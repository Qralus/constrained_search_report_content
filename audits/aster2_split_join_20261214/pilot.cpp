#include "optimization_algorithm.hpp"
#include "driver.hpp"
#include "astral.hpp"
#include "caster.hpp"
#include "sister.hpp"
#include "affinity.hpp"
#include "sites.hpp"
#include "divide.hpp"
#include "join.hpp"

namespace pilot {
using namespace std;
using Clock=chrono::steady_clock;
double seconds(Clock::time_point t) {return chrono::duration<double>(Clock::now()-t).count();}

// Reference: each quartet scored separately using the original backend.
template<class Data>
Matrix enumerate_pairs(Data const& data,size_t n) {
    using C=typename Data::ParentClass;
    C c(data);
    Matrix p(n,vector<double>(n));
    if constexpr (stepwise_colorable::SET_QUADRIPARTITION_MODE<C>) c.setQuadripartitionMode(true);
    for (size_t h=0;h<data.nElements();++h)
    for (size_t a=0;a<n;++a) for (size_t b=a+1;b<n;++b)
    for (size_t d=b+1;d<n;++d) for (size_t e=d+1;e<n;++e) {
        array<size_t,4> x{a,b,d,e};
        if constexpr (is_same_v<C,sister::Color>) {
            auto const& t=data.elements[h].alleleType;
            if (t[a]==t[b] && t[b]==t[d] && t[d]==t[e]) continue;
        }
        for (int j=0;j<4;++j) c.elementSetTaxonColor(h,x[j],j);
        auto q=c.elementQuadripartitionScores(h);
        auto add=[&](size_t i,size_t j,double s){p[i][j]+=s; p[j][i]+=s;};
        add(a,b,q[0]); add(d,e,q[0]);
        add(a,d,q[1]); add(b,e,q[1]);
        add(a,e,q[2]); add(b,d,q[2]);
        for (int j=0;j<4;++j) c.elementClearTaxonColor(h,x[j],j);
    }
    return p;
}

template<class Data>
void validate(Data const& data,Matrix const& p) {
    using C=typename Data::ParentClass;
    const size_t n=p.size();
    if (n!=12) throw runtime_error("validation expects 12 taxa");
    auto ref=enumerate_pairs(data,n);
    double de=0,ae=0,miss=0;
    for(size_t i=0;i<n;++i) for(size_t j=0;j<n;++j)
        de=max(de,abs(p[i][j]-ref[i][j]));
    Run<C> r(data);
    constexpr int factor=stepwise_colorable::SET_QUADRIPARTITION_MODE<C>?1:4;
    size_t combos=0,nonflat=0;
    common::Random<mt19937_64> rng(703ULL);
    for (size_t k=2;k<=n/2;++k) {
        auto o=rng.randomTaxonOrder(n);
        Tree a=r.insert(List(o.begin(),o.begin()+k)), b=r.insert(List(o.begin()+k,o.end()));
        auto ca=scan(r.color,r.m,a,ids(b)), cb=scan(r.color,r.m,b,ids(a));
        auto calc=[&](Choice const& x,Choice const& y){
            Tree t=combine(at(x.edge),at(y.edge));
            return r.score(t);
        };
        double base=calc(ca[0],cb[0]), opt=base, low=base;
        for(auto const& x:ca) for(auto const& y:cb) {
            double s=calc(x,y);
            ae=max(ae,abs((s-base)-factor*(x.gain+y.gain)));
            opt=max(opt,s); low=min(low,s);
            ++combos;
        }
        if(opt-low>1e-8) ++nonflat;
        miss=max(miss,abs(opt-calc(best(ca),best(cb))));
    }
    cout<<"check\t"<<n<<'\t'<<n*(n-1)/2<<'\t'<<de<<'\t'<<combos<<'\t'<<ae<<'\t'<<miss<<'\t'<<nonflat<<'\t'<<factor<<endl;
    if (combos!=285 || nonflat!=5 || !(de<1e-7 && ae<1e-7 && miss<1e-7))
        throw runtime_error("failed pair or reconnection check");
}

template<class Data>
void experiment(Data const& data,size_t reps,size_t cap) {
    using C=typename Data::ParentClass;
    using Alg=typename Run<C>::Alg;
    using DP=typename Alg::ConstrainedDP;
    size_t n=common::taxonName2ID.nTaxa();
    auto start=Clock::now();
    Matrix p;
    if constexpr (is_same_v<C,sister::Color>) p=sister_affinity(data,n);
    else if constexpr (stepwise_colorable::SET_QUADRIPARTITION_MODE<C>) p=affinity(data);
    else p=caster_affinity(data,n);
    if (!reps) return validate(data,p);
    double hi=-numeric_limits<double>::infinity(),lo=numeric_limits<double>::infinity();
    for(size_t i=0;i<n;i++) for(size_t j=0;j<i;j++) {
        hi=max(hi,p[i][j]); lo=min(lo,p[i][j]);
    }
    if (!(hi>lo)) throw runtime_error("no variation in pair score");
    for(size_t i=0;i<n;i++) for(size_t j=0;j<i;j++) p[j][i]=p[i][j]=hi-p[i][j];
    double pair_time=seconds(start);
    start=Clock::now();
    Tree guide;
    auto design=plan(p,cap,&guide);
    double plan_time=seconds(start);
    auto desc=[&](auto&& self, Plan const& z)->string {
        if (!z.left) return to_string(z.taxa.size());
        return "("+self(self,*z.left)+","+self(self,*z.right)+")";
    };
    cout<<"setup\t"<<n<<'\t'<<data.nElements()<<'\t'<<pair_time<<'\t'<<plan_time<<'\t'<<lo<<'\t'<<hi<<'\t'<<desc(desc,*design)<<endl;
    Run<C> r(data);
    typename Alg::Random rng(20261214ULL), hash1, hash2, hash3;
    DP original(hash1,n,1), split(hash2,n,1), both(hash3,n,1);
    auto record=[&](Tree t,string label,int seed,double elapsed,DP* target) {
        auto leaves=ids(t);
        sort(leaves.begin(),leaves.end());
        if(leaves!=design->taxa) throw runtime_error("taxon set");
        double before=r.score(t);
        if(target) {target->addTree(t);both.addTree(t);}
        ostringstream raw;
        t.displaySimpleNewick(raw);
        r.nni(t);
        double after=r.score(t);
        if(target) {target->addTree(t);both.addTree(t);}
        cout<<"tree\t"<<label<<'\t'<<seed<<'\t'<<elapsed<<'\t'<<before<<'\t'<<after<<'\t'<<raw.str()<<'\t';
        t.displaySimpleNewick(cout)<<endl;
    };
    record(guide,"nj",-1,0,nullptr);
    for (size_t s=0;s<reps;s++) {
        auto order=rng.randomTaxonOrder(n);
        List rank(n);
        for(size_t i=0;i<n;++i) rank[order[i]]=i;
        auto one=[&](bool test) {
            auto t0=Clock::now();
            Tree t;
            if (test) t=r.build(*design,rank);
            else if(n<200) t=r.insert(order);
            else {
                typename Alg::TwoStep tp(1,0,r.m,1);
                t=tp(r.color,order);
            }
            double elapsed=seconds(t0);
            record(t,test?"split":(n<200?"rp":"two_step"),s,elapsed,test?&split:&original);
        };
        one(s%2!=0);
        one(s%2==0);
    }
    auto dp=[&](DP& pool,string label){
        auto t=pool.optimalUnrootedTree(C::ZERO);
        cout<<"dp\t"<<label<<'\t'<<r.score(t)<<'\t';
        t.displaySimpleNewick(cout)<<endl;
    };
    dp(original,"baseline");dp(split,"split");dp(both,"combined");
}
} // namespace pilot
int main(int argc,char** argv) try {
    using namespace std;
    if (argc!=5) throw invalid_argument("pilot [1..4|caster|sister] input reps cap");
    string mode=argv[1];
    if(!ifstream(argv[2]).good()) throw invalid_argument("missing input");
    ARG.set("input",string(argv[2]));
    ARG.set("chunk",size_t(10000));
    size_t reps=stoull(argv[3]),cap=stoull(argv[4]);
    cout<<setprecision(16);
    using Cast=caster::Color<caster::StepwiseColorDefaultAttributes<unsigned short,unsigned short>>;
    if (mode=="caster") pilot::experiment(caster::DriverHelper::read<Cast::SharedConstData>(),reps,cap);
    else if (mode=="sister") pilot::experiment(sister::DriverHelper::read(),reps,cap);
    else {
        size_t m=stoull(mode);
        if (m<1 || m>4) throw invalid_argument("invalid mode");
        ARG.set("mode",m);
        visit([&](auto const& data){pilot::experiment(data,reps,cap);},astral::Driver<true>::getStepwiseColorSharedConstData());
    }
    return 0;
} catch (std::exception const& e) {
    std::cerr<<"pilot aborted: "<<e.what()<<std::endl;
    return 1;
}
