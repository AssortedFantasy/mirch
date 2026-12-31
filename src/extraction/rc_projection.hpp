#pragma once
#include "extraction/jacobi.hpp"
#include "extraction/rc_metric.hpp"

// Matrix-free rational Krylov projection for passive RC networks. The
// subspace is only a proposal. Check it in the original equations before
// using any of its poles or reporting a measurement.
namespace mirch::extraction::rc {
// Many identical branches can have a large common component. A
// serial dot product can lose small differences during the two
// orthogonalization passes. Split large sums into balanced blocks.
// Within a block keep independent lanes for vectorization.
inline double block_dot(const double* a,const double* b,int n) {
    if (n>128) {
        const int k=n/2;
        return block_dot(a,b,k)+block_dot(a+k,b+k,n-k);
    }
    double sum[8]{};
    int i=0;
    for (;i+8<=n;i+=8)
        for (int j=0;j<8;++j) sum[j]+=a[i+j]*b[i+j];
    for (;i<n;++i) sum[0]+=a[i]*b[i];
    return ((sum[0]+sum[1])+(sum[2]+sum[3]))+((sum[4]+sum[5])+(sum[6]+sum[7]));
}
inline double dot(const Vec& a,const Vec& b) {
    return a.size()<bulk ? std::inner_product(a.begin(),a.end(),b.begin(),0.) :
                          block_dot(a.data(),b.data(),int(a.size()));
}

// For (I + M/s) replace C by its diagonal D only in the preconditioner.
// Minimize ||y-v||² + x^T D x/s subject to x_i=x_parent+sqrt(R_i)y_i.
// Completing squares on each subtree gives two linear sweeps. The actual
// operator in CG still includes both plates of every mutual capacitor.
class Shift {
    const Metric& tree;
    int n;
    Vec d, inverse, load, x;
    bool diagonal;
    std::map<double,Mesh::Factor<double>> shifts;
    Mesh::Factor<double>* active=nullptr;
    // For hard shifts, include both plates in the factor. The union
    // may be much denser than either original graph, so respect the
    // sparse work and memory limits and keep CG available.
    bool attempted=false;
    std::unique_ptr<Mesh> joint;
    std::map<double,Mesh::Factor<double>> full;

    bool prepare() {
        if (attempted) return bool(joint);
        attempted=true;
        auto m=std::make_unique<Mesh>();
        if (!m->prepare(n,[&](auto connect) {
            tree.resistors([&](int a,int b,double g) {
                m->edges[stars::slot(connect(a,b))].g+=g;
            });
            for (auto [a,b,c]:tree.caps) m->edges[stars::slot(connect(a,b))].c+=c;
        })) return false;
        joint=std::move(m);
        return true;
    }

    void apply(const Mesh& graph,const Mesh::Factor<double>& factor,const Vec& v,Vec& y) {
        tree.currents(v,x);
        graph.transpose(factor,x);
        graph.voltage(factor,x,x);
        tree.drops(x,y);
    }

    bool direct(const Vec& v,double s,Vec& y) {
        if (!prepare()) return false;
        auto [it,added]=full.try_emplace(s);
        auto& factor=it->second;
        if (added && !joint->factor<double>(factor,nullptr,1/s)) factor.root.clear();
        if (factor.root.empty()) return false;
        apply(*joint,factor,v,y);
        return true;
    }

    void precondition(const Vec& v,Vec& y) {
        if (active) return apply(*tree.mesh,*active,v,y);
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
    explicit Shift(const Metric& t) : tree(t),n(t.n),d(n),inverse(n),load(n),x(n),
        diagonal(std::all_of(t.caps.begin(),t.caps.end(),[](auto cap){return cap.b<0;})) {}

    Vec solve(const Vec& v,double s) {
        if (joint) {
            Vec answer(n);
            if (direct(v,s,answer)) return answer;
        }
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
        Vec z(n);
        precondition(v,z);
        // When every far plate is prescribed, D=C. This is the
        // shifted solve itself. Any rounding still contributes to
        // the residual of the proposed modes in the original system.
        if (diagonal) return z;
        Vec y(n), residual=v, action(n);
        Vec direction=z;
        double rho=dot(residual,z), target=1e-28*rho;
        for (int j=0; j<192 && rho>target; ++j) {
            if (j==20 && direct(v,s,y)) return y;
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

// The coordinate system and shifted factors depend on the network
// alone. Reuse them for all input or receiver projections in the region.
struct Workspace {
    const Metric& system;
    ChargeSpace space;
    Shift shift;
    explicit Workspace(const Metric& t) : system(t),space(t),shift(t) {}
};

// Alternate finite shifts across the decades below the slowest pole with
// a polynomial step for the slow poles. The choice affects cost and
// acceptance, never the error budget. No dense n-by-n matrix is formed.
constexpr int max_order=126;
constexpr int receiver_order=150;
struct Projection {
    vector<Vec> basis, transform;
    Row tau;

    bool build(Workspace& work,const Row& drive,int limit=max_order) {
        const auto& t=work.system;
        const int n=t.n;
        auto insert=[&](Vec v) {
            double initial=dot(v,v);
            if (!(initial>0) || !std::isfinite(initial)) return false;
            // Reproject on both passes. A nearly dependent new
            // direction can amplify even roundoff-sized static terms.
            for (int pass=0; pass<2; ++pass) {
                work.space.remove_static(t,v);
                for (const auto& q : basis) {
                    double a=dot(v,q);
                    for (int i=0; i<n; ++i) v[i]-=a*q[i];
                }
            }
            double square=dot(v,v);
            if (!(square>1e-28*initial)) return false;
            double scale=1/std::sqrt(square);
            for (double& a : v) a*=scale;
            basis.push_back(std::move(v));
            return true;
        };
        Vec seed(drive.begin(),drive.end());
        if (!insert(seed)) {
            // A sensor across an uncharged resistor can lie entirely
            // in the static space. Propose the affine response alone.
            // Its missing dynamic forcing is checked by the caller.
            double initial=dot(seed,seed);
            return work.space.dimension()<n && initial>0 && std::isfinite(initial);
        }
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
        // A distributed path can have a diffusion time millions of
        // local RC times long. Estimate a representative local time
        // by tr(C)/tr(G). Extra shifts resolve fast internal modes
        // without changing the projection dimension or acceptance.
        constexpr double scales[]={1,.1,.01,.001,.0001,.00001,.000001,1e-7,1e-8,1e-9,1e-10};
        int count=7;
        if (n>=bulk && limit>=max_order) {
            Real storage=0, conductance=0;
            for (auto [a,b,c]:t.caps) storage+=b<0 ? c : 2*Real(c);
            t.resistors([&](int,int b,double g) {conductance+=b<0 ? g : 2*Real(g);});
            while (count<int(std::size(scales)) && slow*scales[count-1]*conductance>12*storage)
                ++count;
        }
        for (int k=1; k<std::min(limit,work.space.dimension()); ++k) {
            const Vec& q=basis.back();
            // Keep the polynomial step coprime to the cycle length.
            int period=count==11 ? 13 : 11;
            if (k%period && insert(work.shift.solve(q,(slow/12)*scales[(k-1)%count]))) continue;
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
        // Bound the off-diagonal Frobenius norm at the scale of
        // epsilon times the trace, even as the order grows.
        if (!(trace>0) || !std::isfinite(trace) ||
            !diagonalize(h,transform,std::numeric_limits<double>::epsilon()*trace/m)) return false;
        for (int i=0; i<m; ++i) tau.push_back(std::max(0.,h[i][i]));
        return true;
    }

    // The cumulative rotations and lift need not leave U exactly
    // orthonormal. Two projection passes on the actual lifted vectors
    // suppress the O(||I-U^T U||) spurious component in the missing
    // forcing. This especially matters for long, high-impedance paths.
    // The residual check still includes everything left out.
    template<class Basis> static Row coordinates(const Basis& basis,const Row& seed) {
        Row left=seed, weight(basis.size());
        for (int pass=0; pass<2; ++pass) {
            for (size_t k=0; k<basis.size(); ++k) {
                const auto& u=basis[k];
                Real a=std::inner_product(left.begin(),left.end(),u.begin(),Real(0));
                weight[k]+=a;
                if (!pass) for (size_t i=0; i<u.size(); ++i) left[i]-=a*u[i];
            }
        }
        return weight;
    }

    // Rotate in-place, one tile of the original coordinates at a
    // time. All rows must read the old tile before writing any of
    // the lifted modes. Preserve accumulation order within each row.
    void lift() {
        if (basis.empty()) return;
        constexpr size_t tile=128;
        const size_t n=basis.front().size(), m=basis.size();
        vector<Vec> tmp(m,Vec(tile));
        for (size_t a=0; a<n; a+=tile) {
            size_t len=std::min(n-a,tile);
            for (size_t k=0; k<m; ++k) {
                double* z=tmp[k].data();
                std::fill_n(z,len,0.);
                for (size_t j=0; j<m; ++j) {
                    const double* v=basis[j].data()+a;
                    double alpha=transform[k][j];
                    for (size_t i=0; i<len; ++i) z[i]+=alpha*v[i];
                }
            }
            for (size_t k=0; k<m; ++k)
                std::copy_n(tmp[k].data(),len,basis[k].data()+a);
        }
    }
};
} // namespace mirch::extraction::rc
