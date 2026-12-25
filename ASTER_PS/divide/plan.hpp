#pragma once

#include "nj.hpp"
#include "../constrained_search/constraints.hpp"
#include <bit>
#include <map>
#include <random>

namespace ada_divide {

constexpr size_t cap = 32;
constexpr std::uint64_t seed = 20261219;
using Mask = std::vector<std::uint64_t>;

// Big-endian words make the default lexicographic order match unsigned integers.
// The least significant bit belongs to the first species name alphabetically.
struct Planner {
    std::vector<size_t> ids, rank;
    std::vector<Mask> edges;
    std::map<Mask, std::map<Mask, size_t>> uses;
    std::mt19937_64 draw{seed};
    size_t prev = 0;

    static auto& word(auto& s, size_t i) { return s[s.size()-1-i/64]; }
    static bool has(const Mask& s, size_t i) { return (word(s,i) >> (i%64)) & 1; }

    void initialize(const common::AnnotatedBinaryTree& guide, size_t n) {
        using Tree = common::AnnotatedBinaryTree;
        ids.resize(n);
        rank.resize(n);
        std::iota(ids.begin(), ids.end(), size_t{0});
        std::sort(ids.begin(), ids.end(), [](auto i, auto j) {
            return common::taxonName2ID[i] < common::taxonName2ID[j];
        });
        for (size_t i=0; i<n; ++i) rank[ids[i]]=i;
        edges.clear();
        uses.clear();
        draw.seed(seed);
        prev=0;
        if (n<=cap) return;
        if (guide.empty()) throw std::invalid_argument("Missing divide guide");
        auto visit = [&](auto&& self, Tree::Node* u)->Mask {
            if (u->isLeaf()) {
                Mask s((n+63)/64);
                auto i=rank.at(u->get<size_t>(Tree::LEAF_ID));
                word(s,i) |= std::uint64_t{1} << (i%64);
                return s;
            }
            auto a=self(self,u->leftChild()), b=self(self,u->rightChild());
            for (size_t k=0;k<a.size();++k) a[k] |= b[k];
            if (!u->isRoot()) edges.push_back(a);
            return a;
        };
        visit(visit,guide.root());
    }

    std::shared_ptr<Plan> cut(const std::vector<size_t>& taxa, size_t batch) {
        auto p=std::make_shared<Plan>();
        p->taxa=taxa;
        const size_t n=taxa.size();
        if (n<=cap) return p;
        Mask s((ids.size()+63)/64);
        for (auto id : taxa) {
            auto i=rank[id];
            word(s,i) |= std::uint64_t{1} << (i%64);
        }
        // Project to the induced tree. Collapse root aliases and degree-two paths.
        std::map<Mask,size_t> scores;
        size_t best=0;
        for (auto const& edge : edges) {
            Mask a(s.size());
            size_t m=0;
            for (size_t k=0;k<s.size();++k) m+=std::popcount(a[k]=s[k]&edge[k]);
            m=std::min(m,n-m);
            if (m<2) continue;
            if (has(a,rank[taxa.back()]))
                for (size_t k=0;k<s.size();++k) a[k]^=s[k];
            scores.emplace(std::move(a),m);
            best=std::max(best,m);
        }
        if (scores.size()!=n-3) throw std::logic_error("Not a binary divide guide");
        auto& seen=uses[s];
        auto choice=std::find_if(scores.begin(),scores.end(),[&](auto& kv){return kv.second==best;});
        if (batch>1 && 10*best>=3*n) {
            size_t fewest=size_t(-1);
            std::uint64_t weight=0;
            for (auto const& [a,m] : scores) if (10*m>=3*n) {
                if (seen[a]<fewest) { fewest=seen[a]; weight=0; }
                if (seen[a]==fewest) weight+=std::uint64_t(m)*m;
            }
            auto cursor=std::uniform_int_distribution<std::uint64_t>(0,weight-1)(draw);
            for (auto it=scores.begin();it!=scores.end();++it) {
                auto const& [a,m]=*it;
                if (10*m<3*n || seen[a]!=fewest) continue;
                if (cursor<std::uint64_t(m)*m) { choice=it; break; }
                cursor-=std::uint64_t(m)*m;
            }
        }
        ++seen[choice->first];
        std::vector<size_t> l,r;
        for (auto id:taxa) (has(choice->first,rank[id]) ? l : r).push_back(id);
        p->left=cut(l,batch);
        p->right=cut(r,batch);
        return p;
    }

    std::shared_ptr<Plan> next(size_t batch) {
        if (batch<=prev) throw std::invalid_argument("Divide batches must increase");
        std::shared_ptr<Plan> p;
        while (prev<batch) p=cut(ids,++prev);
        return p;
    }
};

// Constraints may overlap. Move each connected component as a whole, choosing
// the terminal block that already contains the most component members.
inline size_t coalesce(std::shared_ptr<Plan>& p, size_t n) {
    if (!constrained_search::config.active() || !p->left) return 0;
    std::vector<Plan*> blocks;
    auto collect=[&](auto&& self, Plan* node)->void {
        if (!node->left) { blocks.push_back(node); return; }
        self(self,node->left.get());
        self(self,node->right.get());
    };
    collect(collect,p.get());
    std::vector<size_t> owner(n),parent(n);
    std::iota(parent.begin(),parent.end(),size_t{0});
    for (size_t b=0;b<blocks.size();++b)
        for (auto id : blocks[b]->taxa) owner[id]=b;
    auto find=[&](size_t x) {
        while (parent[x]!=x) { parent[x]=parent[parent[x]]; x=parent[x]; }
        return x;
    };
    for (auto const& g:constrained_search::config.groups()) {
        size_t head=find(g.a.front());
        for (auto id:g.a) parent[find(id)]=head;
        for (auto id:g.b) parent[find(id)]=head;
    }
    std::vector<std::map<size_t,size_t>> votes(n);
    for (size_t i=0;i<n;++i) ++votes[find(i)][owner[i]];
    std::vector<size_t> winner(n);
    for (size_t i=0;i<n;++i) {
        size_t maxVotes=0;
        for (auto [block,count]:votes[i])
            if (count>maxVotes) { maxVotes=count; winner[i]=block; }
    }
    size_t moved=0;
    for (auto* block:blocks) block->taxa.clear();
    for (auto id:p->taxa) {
        auto dest=winner[find(id)];
        blocks[dest]->taxa.push_back(id);
        moved+=dest!=owner[id];
    }
    // A component can empty an entire block. Contract empty branches and
    // rebuild all internal leaf lists used by the two score scans.
    auto repair=[&](auto&& self, std::shared_ptr<Plan> x)->std::shared_ptr<Plan> {
        if (!x->left) return x->taxa.empty() ? nullptr : x;
        x->left=self(self,x->left);
        x->right=self(self,x->right);
        if (!x->left) return x->right;
        if (!x->right) return x->left;
        x->taxa=x->left->taxa;
        x->taxa.insert(x->taxa.end(),x->right->taxa.begin(),x->right->taxa.end());
        return x;
    };
    p=repair(repair,p);
    return moved;
}
} // namespace ada_divide
