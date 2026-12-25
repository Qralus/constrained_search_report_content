#pragma once

#include "affinity.hpp"
#include "sites.hpp"
#include "plan.hpp"
#include "join.hpp"
#include "../constrained_search/placement_plugin.hpp"

namespace ada_divide {

template<class Data>
Tree make_guide(const Data& data, size_t n, const Tree& fallback) {
    if (n<=cap) return {};
    Matrix matrix;
    if constexpr (requires { data.elements[0].root->wSupport; data.elements[0].root->wLength; data.nTaxa; }) {
        if (data.nTaxa!=n) return fallback;
        try { matrix=affinity(data); }
        catch (std::invalid_argument const& error) {
            std::cerr<<"[divide] "<<error.what()<<". Using ordinary guide.\n";
            return fallback;
        }
    } else if constexpr (requires { data.elements[0].eqFreqs; data.elements[0].taxon2row; }) {
        matrix=caster_affinity(data,n);
    } else if constexpr (requires { data.elements[0].alleleType; data.elements[0].nType; }) {
        matrix=sister_affinity(data,n);
    } else return fallback;
    double hi=0;
    for (auto const& row:matrix) for (auto v:row) hi=std::max(hi,v);
    for (size_t i=0;i<n;++i)
        for (size_t j=0;j<n;++j) matrix[i][j]=i==j ? 0 : hi-matrix[i][j];
    return neighbor_join(std::move(matrix));
}

template<class Proc>
Tree build(typename Proc::Color& color, typename Proc::Data const& data, size_t nTaxa,
           size_t nThreads, int verbose, size_t batch, Tree const& guide) {
    if (!batch) throw std::invalid_argument("Divide batches are one-based");
    // The guide is immutable throughout the search and is never put into the DP pool.
    static thread_local Planner planner;
    static thread_local typename Proc::Data const* previous=nullptr;
    static thread_local size_t generation=0;
    if (batch<=planner.prev || &data!=previous || generation!=constrained_search::config.generation()) {
        auto t=make_guide(data,nTaxa,guide);
        planner.initialize(t,nTaxa);
        previous=&data;
        generation=constrained_search::config.generation();
    }
    auto plan=planner.next(batch);
    auto moved=coalesce(plan,nTaxa);
    common::LogInfo log(verbose);
    log.log()<<"Divide batch "<<batch<<", migrated taxa "<<moved<<std::endl;
    // Do not consume draws from ordinary placement or restricted DP.
    typename Proc::Random rng(seed);
    List order, rank(nTaxa);
    for (size_t b=0;b<batch;++b) order=Proc::TAXON_ORDER(rng,nTaxa,verbose);
    for (size_t i=0;i<nTaxa;++i) rank[order[i]]=i;
    const size_t m=data.nElements();
    typename Proc::ThreadPool pool(nThreads,0,m);
    auto place=[&](List o)->Tree {
        std::sort(o.begin(),o.end(),[&](size_t i,size_t j){return rank[i]<rank[j];});
        Tree t;
        typename Proc::Recursive rp(verbose);
        rp(color,pool,t,o);
        return t;
    };
    auto attach=[&](Tree& t, List const& other)->Tree {
        if (t.root()->isLeaf()) return t;
        if constexpr (stepwise_colorable::QUADRIPARTITION_STEPWISE_COLORABLE<typename Proc::Color>) {
            auto choices=scan(color,m,t,other);
            return at(best(choices).edge);
        }
        return t;
    };
    auto assemble=[&](auto&& self,const Plan& p)->Tree {
        if (!p.left) return place(p.taxa);
        auto l=self(self,*p.left), r=self(self,*p.right);
        auto left=attach(l,p.right->taxa), right=attach(r,p.left->taxa);
        auto t=combine(left,right);
        if (constrained_search::config.active()) constrained_search::validate(t,false,"Divide join");
        return t;
    };
    Tree result;
    try { result=assemble(assemble,*plan); }
    catch (constrained_search::CompletionFailure const& error) {
        std::cerr<<"[divide] "<<error.what()<<". Retrying whole-tree checkpoint placement.\n";
        result=place(order);
    }
    if (constrained_search::config.active()) constrained_search::validate(result,true,"Divide candidate");
    return result;
}
} // namespace ada_divide
