#pragma once
#include "extraction/rc_mesh.hpp"
#include "node_groups.hpp"
#include "wide_float.hpp"
#include <type_traits>

// Coordinates shared by the RC tree and mesh solvers. In y=B^-1 v,
// the resistive energy is ||y||^2 and storage is M=B^T C B.
namespace mirch::extraction::rc {
struct Cap { int a,b; double c; };

// Size at which to pay extra setup for bounded-depth accumulation,
// series reduction and the smaller first projection.
constexpr int bulk=512;

struct Metric {
    const vector<Cap>& caps;
    int n;
    vector<int> parent;
    Row root_r;
    std::unique_ptr<Mesh> mesh;

    Metric(const vector<Cap>& caps,int n) : caps(caps),n(n),parent(n,-1),root_r(n) {}

    // The tree sweeps are prefix sums and subtree sums. For the
    // lifted modes, carry the error of every addition as a separate
    // tail until the last use. Binary64 residuals already keep two
    // words. In a candidate basis the transpose can also collect
    // every branch of a wide fan-out into a single binary64 row.
    bool long_tree() const { return !mesh && !narrow && n>=bulk; }

    template<class T> static T remainder(T a,T b,T sum) {
        T part=sum-a;
        return (a-(sum-part))+(b-part);
    }

    // B y, then B^T C x. Parents always precede children.
    template<class T> void voltage(const vector<T>& y,vector<T>& x) const {
        if (mesh) return mesh->voltage(mesh->base,y,x);
        if constexpr (std::is_same_v<T,Real>) if (long_tree()) {
            Row tail(n);
            for (int i=0; i<n; ++i) {
                int p=parent[i];
                Real drop=root_r[i]*y[i];
                x[i]=p<0 ? drop : x[p]+drop;
                if (p>=0) tail[i]=tail[p]+remainder(x[p],drop,x[i]);
            }
            for (int i=0; i<n; ++i) x[i]+=tail[i];
            return;
        }
        for (int i=0; i<n; ++i)
            x[i]=T(root_r[i])*y[i]+(parent[i]<0 ? T(0) : x[parent[i]]);
    }

    template<class T> void drops(const vector<T>& x,vector<T>& y) const {
        if (mesh) return mesh->drops(x,y);
        for (int i=0; i<n; ++i)
            y[i]=(x[i]-(parent[i]<0 ? 0 : x[parent[i]]))/T(root_r[i]);
    }

    template<class T> void currents(const vector<T>& v,vector<T>& tmp) const {
        if (mesh) return mesh->currents(v,tmp);
        for (int i=0; i<n; ++i) {
            T z=v[i]/T(root_r[i]);
            tmp[i]=z;
            if (parent[i]>=0) tmp[parent[i]]-=z;
        }
    }

    template<class F> void resistors(F add) const {
        if (mesh) {
            for (size_t k=0; k<mesh->original; ++k) {
                const auto& e=mesh->edges[k];
                if (e.g) add(e.a,e.b,e.g);
            }
        } else for (int i=0; i<n; ++i) {
            double r=double(root_r[i]);
            add(i,parent[i],1/(r*r));
        }
    }

    // Factor the union of the two graphs for a shifted solve.
    // The symbolic order is independent of shift and excitation.
    bool joint(Mesh& graph) const {
        return graph.prepare(n,[&](auto connect) {
            resistors([&](int a,int b,double g) {
                graph.edges[stars::slot(connect(a,b))].g+=g;
            });
            for (auto [a,b,c]:caps) graph.edges[stars::slot(connect(a,b))].c+=c;
        });
    }

    template<class T>
    void shifted(const Mesh& graph,const Mesh::Factor<T>& factor,
                 const vector<T>& v,vector<T>& x,vector<T>& y) const {
        currents(v,x);
        graph.transpose(factor,x);
        graph.voltage(factor,x,x);
        drops(x,y);
    }

    // Known far-plate voltages enter the forcing term only. Every
    // operator application holds them fixed at zero.
    template<bool absolute=false,class T>
    void mass(const vector<T>& v,vector<T>& z,const T* plates=nullptr) const {
        std::fill(z.begin(),z.end(),T(0));
        for (size_t k=0; k<caps.size(); ++k) {
            auto [a,b,c]=caps[k];
            T other=b>=0 ? v[b] : (plates ? plates[k] : T(0));
            T charge=c*(absolute ? v[a]+other : v[a]-other);
            z[a]+=charge;
            if (b>=0) z[b]+=absolute ? charge : -charge;
        }
        transpose(z);
    }

    // The residual may be orders of magnitude smaller than either
    // term. On binary64-only targets keep a second word until after
    // the subtraction. The proposal and the voltages remain unchanged.
    static constexpr bool narrow=std::numeric_limits<Real>::digits==53;
    static constexpr Real eps=std::numeric_limits<Real>::epsilon();
    // TwoSum and the FMA product remainder leave second-order
    // rounding in the two-word operations. Include slack per operation
    // and account for the final single-word cast on the residual.
    static constexpr Real residual_eps=narrow ? 32*eps*eps : eps;

    Row residual(const Row& u,const Row& physical,Real tau,
                 const Row& plates={},const Row& tail={}) const {
        Row r(n);
        if constexpr (narrow) {
            using Wide=detail::DoubleDouble;
            vector<Wide> y(u.begin(),u.end()), x(n), z(n);
            vector<Wide> known(plates.begin(),plates.end());
            if (!tail.empty()) for (int i=0; i<n; ++i) y[i]+=tail[i];
            voltage(y,x);
            mass(x,z,known.empty() ? nullptr : known.data());
            for (int i=0; i<n; ++i) r[i]=double(z[i]-Wide(tau)*y[i]);
        } else {
            mass(physical,r,plates.empty() ? nullptr : plates.data());
            for (int i=0; i<n; ++i) r[i]-=tau*u[i];
        }
        return r;
    }

    template<class T> void transpose(vector<T>& z) const {
        if (mesh) return mesh->transpose(mesh->base,z);
        if constexpr (std::is_floating_point_v<T>) if (n>=bulk) {
            vector<T> tail(n);
            for (int i=n-1; i>=0; --i) {
                if (int p=parent[i]; p>=0) {
                    T sum=z[p]+z[i];
                    tail[p]+=tail[i]+remainder(z[p],z[i],sum);
                    z[p]=sum;
                }
                z[i]=(z[i]+tail[i])*T(root_r[i]);
            }
            return;
        }
        for (int i=n-1; i>=0; --i) {
            if (parent[i]>=0) z[parent[i]]+=z[i];
            z[i]=z[i]*T(root_r[i]);
        }
    }
};

// Carry the physical RHS through B^T. Large opposite injections
// can cancel only after travelling through several junctions. Keep both
// halves of each compensated sum until its last use. At a mesh pivot
// pass the remainder down its strongest branch, so splitting a current
// between floating neighbors cannot create a net current to ground.
struct Injections {
    Row& value;
    Row tail;
    explicit Injections(Row& rhs) : value(rhs),tail(rhs.size()) {}

    void add(int i,Real x) {
        Real a=value[i], next=a+x;
        tail[i]+=std::abs(a)>=std::abs(x) ? (a-next)+x : (x-next)+a;
        value[i]=next;
    }

    void collect(const Metric& t) {
        if (!t.mesh) {
            for (int i=t.n-1; i>=0; --i) {
                if (int p=t.parent[i]; p>=0) {
                    add(p,value[i]);
                    add(p,tail[i]);
                }
                value[i]=(value[i]+tail[i])*t.root_r[i];
            }
            return;
        }
        const auto& m=*t.mesh;
        const auto& f=m.base;
        for (auto [first,_,count]:m.order) {
            int i=m.spokes[first];
            if (!value[i] && !tail[i]) continue;
            size_t last=first, end=first+count;
            for (size_t j=first+1; j<end; ++j)
                if (f.weight[j]>f.weight[last]) last=j;
            auto distribute=[&](Real current) {
                if (!current) return;
                if (last!=first) add(m.neighbor[last],current);
                for (size_t j=first; j<end; ++j) if (j!=last) {
                    Real branch=f.weight[j]*current;
                    if (j!=first) add(m.neighbor[j],branch);
                    if (last!=first) add(m.neighbor[last],-branch);
                }
            };
            distribute(value[i]);
            distribute(tail[i]);
            value[i]=(value[i]+tail[i])*f.root[i];
        }
    }
};

// Remove algebraic directions from a Krylov proposal. A voltage in
// ker(C) is constant on each floating capacitor island and zero on the
// grounded ones. If L expands those island voltages, the corresponding
// y vectors are B^-1 L. Their Gram matrix L^T G L is just the resistive
// graph contracted by island. Never contract the circuit for evaluation.
class ChargeSpace {
    Mesh kernel;
    vector<int> index;
    Vec rhs, potential, drop;

public:
    explicit ChargeSpace(const Metric& t) {
        NodeGroups parts(t.n+1);
        for (auto [a,b,c]:t.caps) parts.join(a,b<0 ? t.n:b);
        const int ref=parts.find(t.n);
        vector<int> id(t.n+1,-1);
        int count=0;
        index.resize(t.n);
        for (int i=0; i<t.n; ++i) {
            int k=parts.find(i);
            if (k!=ref && id[k]<0) id[k]=count++;
            index[i]=id[k];
        }
        if (!count || count==t.n) return;
        vector<Wire> wires;
        t.resistors([&](int a,int b,double g) {
            a=index[a];
            b=b<0 ? -1 : index[b];
            if (a==b) return;
            if (a<0) std::swap(a,b);
            wires.push_back({a,b,-1,g});
        });
        Row scratch(count);
        // High fill or an ill-conditioned quotient leaves the original
        // full-space proposal available with the same residual check.
        if (!kernel.build(count,wires,scratch)) return;
        rhs.resize(count);
        potential.resize(t.n);
        drop.resize(t.n);
    }

    int dimension() const { return int(index.size()-rhs.size()); }

    void remove_static(const Metric& t,Vec& v) {
        if (rhs.empty()) return;
        t.currents(v,potential);
        std::fill(rhs.begin(),rhs.end(),0.);
        for (int i=0; i<t.n; ++i) if (index[i]>=0) rhs[index[i]]+=potential[i];
        kernel.transpose(kernel.base,rhs);
        kernel.voltage(kernel.base,rhs,rhs);
        for (int i=0; i<t.n; ++i) potential[i]=index[i]<0 ? 0 : rhs[index[i]];
        t.drops(potential,drop);
        for (int i=0; i<t.n; ++i) v[i]-=drop[i];
    }
};
} // namespace mirch::extraction::rc
