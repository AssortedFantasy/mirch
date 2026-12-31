#pragma once
#include "extraction/jacobi.hpp"
#include "extraction/rc_mesh.hpp"

// Matrix-free rational Krylov projection for passive RC networks. The
// subspace is only a proposal. Check it in the original equations before
// using any of its poles or reporting a measurement.
namespace mirch::extraction::rc {
struct Cap { int a,b; double c; };

struct Metric {
    const vector<Cap>& caps;
    int n;
    vector<int> parent;
    Row root_r;
    std::unique_ptr<Mesh> mesh;

    Metric(const vector<Cap>& caps,int n) : caps(caps),n(n),parent(n,-1),root_r(n) {}

    // B y, then B^T C x. Parents always precede children.
    template<class T> void voltage(const vector<T>& y,vector<T>& x) const {
        if (mesh) return mesh->voltage(mesh->base,y,x);
        for (int i=0; i<n; ++i)
            x[i]=T(root_r[i])*y[i]+(parent[i]<0 ? T(0) : x[parent[i]]);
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

    template<class T> void transpose(vector<T>& z) const {
        if (mesh) return mesh->transpose(mesh->base,z);
        for (int i=n-1; i>=0; --i) {
            if (parent[i]>=0) z[parent[i]]+=z[i];
            z[i]*=T(root_r[i]);
        }
    }
};

inline double dot(const Vec& a,const Vec& b) {
    return std::inner_product(a.begin(),a.end(),b.begin(),0.);
}

// For (I + M/s) replace C by its diagonal D only in the preconditioner.
// Minimize ||y-v||² + x^T D x/s subject to x_i=x_parent+sqrt(R_i)y_i.
// Completing squares on each subtree gives two linear sweeps. The actual
// operator in CG still includes both plates of every mutual capacitor.
class Shift {
    const Metric& tree;
    int n;
    Vec d, inverse, load, x;
    std::map<double,Mesh::Factor<double>> shifts;
    Mesh::Factor<double>* active=nullptr;
    void precondition(const Vec& v,Vec& y) {
        if (active) return tree.mesh->precondition(*active,v,y,x);
        std::fill(load.begin(),load.end(),0.);
        for (int i=n-1; i>=0; --i) {
            int p=tree.parent[i];
            if (p>=0)
                load[p]+=(load[i]+d[i]*double(tree.root_r[i])*v[i])*inverse[i];
        }
        for (int i=0; i<n; ++i) {
            double r=tree.root_r[i], a=get(x,tree.parent[i]);
            y[i]=inverse[i]*(v[i]-r*(d[i]*a+load[i]));
            x[i]=inverse[i]*(a+r*(v[i]-r*load[i]));
        }
    }
public:
    explicit Shift(const Metric& t) : tree(t),n(t.n),d(n),inverse(n),load(n),x(n) {}

    Vec solve(const Vec& v,double s) {
        std::fill(d.begin(),d.end(),0.);
        for (auto [a,b,c] : tree.caps) {
            d[a]+=c/s;
            if (b>=0) d[b]+=c/s;
        }
        if (tree.mesh) {
            auto [it,added]=shifts.try_emplace(s);
            active=&it->second;
            if (added && !tree.mesh->factor(*active,&d)) active->root.clear();
            if (active->root.empty()) return Vec(n);
        } else for (int i=n-1; i>=0; --i) {
            double r=tree.root_r[i];
            inverse[i]=1/(1+r*r*d[i]);
            if (int p=tree.parent[i]; p>=0) d[p]+=d[i]*inverse[i];
        }
        Vec y(n), residual=v, z(n), action(n);
        precondition(residual,z);
        Vec direction=z;
        double rho=dot(residual,z), target=1e-28*rho;
        for (int j=0; j<192 && rho>target; ++j) {
            tree.voltage(direction,x);
            tree.mass(x,action);
            for (int i=0; i<n; ++i) action[i]=direction[i]+action[i]/s;
            double a=rho/dot(direction,action);
            for (int i=0; i<n; ++i) {
                y[i]+=a*direction[i];
                residual[i]-=a*action[i];
            }
            precondition(residual,z);
            double next=dot(residual,z), b=next/rho;
            for (int i=0; i<n; ++i) direction[i]=z[i]+b*direction[i];
            rho=next;
        }
        return y;
    }
};

// Alternate finite shifts across the decades below the slowest pole with
// a polynomial step for the slow poles. The choice affects cost and
// acceptance, never the error budget. No dense n-by-n matrix is formed.
constexpr int max_order=126;
constexpr int receiver_order=150;
struct Projection {
    vector<Vec> basis, transform;
    Row tau;

    bool build(const Metric& t,const Row& drive,int limit=max_order) {
        const int n=t.n;
        auto insert=[&](Vec v) {
            double initial=dot(v,v);
            if (!(initial>0) || !std::isfinite(initial)) return false;
            for (int pass=0; pass<2; ++pass) for (const auto& q : basis) {
                double a=dot(v,q);
                for (int i=0; i<n; ++i) v[i]-=a*q[i];
            }
            double square=dot(v,v);
            if (!(square>1e-28*initial)) return false;
            double scale=1/std::sqrt(square);
            for (double& a : v) a*=scale;
            basis.push_back(std::move(v));
            return true;
        };
        if (!insert(Vec(drive.begin(),drive.end()))) return false;
        Shift shift(t);
        // Estimate the slow end of B^T |C| B. Using the absolute
        // stencil keeps an in-phase drive from hiding a coupling mode.
        Vec x(n,1.),z(n);
        double slow=0;
        for (int i=0; i<4; ++i) {
            t.voltage(x,z);
            t.mass<true>(z,x);
            slow=*std::max_element(x.begin(),x.end());
            if (!(slow>0) || !std::isfinite(slow)) return false;
            for (double& a:x) a/=slow;
        }
        constexpr double scales[]={1,.1,.01,.001,.0001,.00001,.000001};
        for (int k=1; k<std::min(limit,n); ++k) {
            const Vec& q=basis.back();
            if (k%11 && insert(shift.solve(q,(slow/12)*scales[(k-1)%7]))) continue;
            t.voltage(q,x);
            t.mass(x,z);
            if (!insert(z)) break;
        }
        const int m=int(basis.size());
        vector<Vec> h(m,Vec(m));
        transform.assign(m,Vec(m));
        double trace=0;
        for (int i=0; i<m; ++i) {
            t.voltage(basis[i],x);
            t.mass(x,z);
            for (int j=0; j<=i; ++j) h[j][i]=h[i][j]=dot(z,basis[j]);
            trace+=h[i][i];
        }
        if (!(trace>0) || !std::isfinite(trace) ||
            !diagonalize(h,transform,std::numeric_limits<double>::epsilon()*trace)) return false;
        for (int i=0; i<m; ++i) tau.push_back(std::max(0.,h[i][i]));
        return true;
    }

    Row lift(int k) const {
        Vec v(basis.front().size());
        for (size_t j=0; j<basis.size(); ++j) {
            double alpha=transform[k][j];
            for (size_t i=0; i<v.size(); ++i) v[i]+=alpha*basis[j][i];
        }
        return Row(v.begin(),v.end());
    }
};
} // namespace mirch::extraction::rc
