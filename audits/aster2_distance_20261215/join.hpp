#pragma once
// Use an edge as the reference. The artificial root is never a third candidate.
namespace pilot {
using Tree = common::AnnotatedBinaryTree;
using Node = Tree::Node;
using Edge = std::pair<Node*, Node*>;
using List = std::vector<size_t>;
using Matrix = std::vector<std::vector<double>>;

inline Tree combine(Tree a, Tree b) {
    a.regraftRoot(b);
    return a;
}

inline Node* above(Node* u) {
    Node* p = u->parent();
    if (!p->isRoot()) return p;
    return u == p->leftChild() ? p->rightChild() : p->leftChild();
}

inline Tree branch(Node* u, Node* from) {
    if (u->isLeaf()) {
        Tree t;
        t.emplaceRoot(Tree::LEAF_ID, u->get<size_t>(Tree::LEAF_ID));
        return t;
    }
    Node *v = u->leftChild(), *w = u->rightChild();
    if (v == from) v = above(u);
    else if (w == from) w = above(u);
    return combine(branch(v, u), branch(w, u));
}

inline Tree at(Edge e) {
    auto [u,v] = e;
    return combine(branch(u,v), branch(v,u));
}

inline List ids(Tree& t) {
    List out;
    for (auto* u : t.leaves()) out.push_back(u->get<size_t>(Tree::LEAF_ID));
    return out;
}

struct Choice {
    Edge edge;
    double gain;
};
inline const Choice& best(const std::vector<Choice>& v) {
    return *std::max_element(v.begin(),v.end(),[](auto& a,auto& b){return a.gain<b.gain;});
}

// Only X,Y,Z move. W is the complete other tree and stays in color 3.
// Compile one postorder list of operations and replay it by data element.
template<class Color>
std::vector<Choice> scan(Color& c, size_t m, Tree& t, List const& other) {
    using Score = typename Color::score_t;
    t.makeLeftHeavyByLeafCount();
    auto *u=t.root()->leftChild(), *v=t.root()->rightChild();
    if (!u || !v) throw std::logic_error("scan expects >=2 leaves");
    struct Op { List taxa; int from, to; Node* query; };
    std::vector<Op> ops;
    std::unordered_map<Node*,std::array<Score,3>> q;
    auto visit = [&](auto&& self, Node* p)->List {
        if (p->isLeaf()) {
            List a{p->get<size_t>(Tree::LEAF_ID)};
            ops.push_back({a,0,2,nullptr});
            return a;
        }
        List r=self(self,p->rightChild());
        ops.push_back({r,2,0,nullptr});
        List l=self(self,p->leftChild());
        ops.push_back({r,0,1,p});
        ops.push_back({r,1,2,nullptr});
        l.insert(l.end(),r.begin(),r.end());
        q[p]={};
        return l;
    };
    List b=visit(visit,v);
    ops.push_back({b,2,0,nullptr});
    List a=visit(visit,u);
    ops.push_back({b,0,2,nullptr});
    a.insert(a.end(),b.begin(),b.end());
    if constexpr (stepwise_colorable::SET_QUADRIPARTITION_MODE<Color>)
        c.setQuadripartitionMode(true);
    for (size_t h=0;h<m;++h) {
        for (auto i:a) c.elementSetTaxonColor(h,i,0);
        for (auto i:other) c.elementSetTaxonColor(h,i,3);
        for (auto const& op:ops) {
            for (auto i:op.taxa) {
                if constexpr (stepwise_colorable::ELEMENT_CLEAR_AND_SET_TAXON_COLOR<Color>)
                    c.elementClearAndSetTaxonColor(h,i,op.from,op.to);
                else {
                    c.elementClearTaxonColor(h,i,op.from);
                    c.elementSetTaxonColor(h,i,op.to);
                }
            }
            if (op.query) {
                auto s=c.elementQuadripartitionScores(h);
                auto& z=q.at(op.query);
                for (int j=0;j<3;++j) z[j]+=s[j];
            }
        }
        for (auto i:a) c.elementClearTaxonColor(h,i,2);
        for (auto i:other) c.elementClearTaxonColor(h,i,3);
    }
    if constexpr (stepwise_colorable::SET_QUADRIPARTITION_MODE<Color>)
        c.setQuadripartitionMode(false);
    std::vector<Choice> candidates{{{u,v},0}};
    auto walk = [&](auto&& self,Node* p,double d)->void {
        if (p->isLeaf()) return;
        auto [l,r,up]=q.at(p);
        candidates.push_back({{p,p->leftChild()},d+(l-up)});
        candidates.push_back({{p,p->rightChild()},d+(r-up)});
        self(self,p->leftChild(),d+(l-up));
        self(self,p->rightChild(),d+(r-up));
    };
    walk(walk,u,0);
    walk(walk,v,0);
    if (candidates.size()!=2*a.size()-3 || q.size()!=a.size()-2)
        throw std::runtime_error("bad edge count");
    return candidates;
}

template<class Color>
struct Run {
    using Alg = optimization_algorithm::Procedure<optimization_algorithm::DefaultProcedureAttributes<Color>>;
    size_t m;
    Color color;
    typename Alg::ThreadPool pool;
    typename Alg::ThreadPool3 pool3;
    explicit Run(typename Color::SharedConstData const& data) :
        m(data.nElements()),color(data),pool(1,0,m),pool3(1,0,m) {}
    Tree insert(List const& order) {
        Tree t;
        typename Alg::Recursive rp(1);
        rp(color,pool,t,order);
        return t;
    }
    double score(Tree& t) {
        typename Alg::Placement pl(color,pool,t,1);
        return pl.scoreTree();
    }
    void nni(Tree& t) {
        typename Alg::NNIAlg n(color,pool3,t,1);
        n.performNNI();
    }
    Tree build(Plan const& p,List const& rank) {
        if (!p.left) {
            List o=p.taxa;
            std::sort(o.begin(),o.end(),[&](size_t i,size_t j){return rank[i]<rank[j];});
            return insert(o);
        }
        auto a=build(*p.left,rank), b=build(*p.right,rank);
        auto ca=scan(color,m,a,p.right->taxa), cb=scan(color,m,b,p.left->taxa);
        return combine(at(best(ca).edge),at(best(cb).edge));
    }
};
} // namespace pilot
