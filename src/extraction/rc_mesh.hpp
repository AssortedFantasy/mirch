#pragma once
#include "ac_stars.hpp"
#include "extraction/spectrum.hpp"

// A resistive mesh can use the same RC coordinates as a tree. At a
// star of conductance g with neighbor weights w, completing the square
// leaves g (v_i - sum w_ij v_j)^2 and positive pair conductances
// g w_ij w_ik. In elimination order this gives G = B^-T B^-1.
// Do not eliminate a capacitor or approximate the resistive topology.
namespace mirch::extraction::rc {
struct Wire { int a,b,rail; double g; };

struct Mesh : stars::Plan {
    vector<int> neighbor; // slot in spokes -> remaining free node
    template<class T> struct Factor {
        vector<T> weight, root;
    };
    Factor<Real> base;

    template<class T> bool factor(Factor<T>& f,const vector<T>* shunt=nullptr) const {
        vector<T> g(edges.size());
        for (size_t i=0; i<original; ++i) g[i]=T(edges[i].g);
        if (shunt)
            for (size_t i=0; i<shunt->size(); ++i) g[i]+=(*shunt)[i];
        f.weight.resize(spokes.size());
        f.root.resize(order.size());
        for (auto [first,pair,count]:order) {
            const int i=spokes[first];
            const size_t end=first+count;
            T sum=0;
            for (size_t j=first; j<end; ++j) sum+=g[stars::slot(spokes[j])];
            if (!(sum>0) || !std::isfinite(sum)) return false;
            f.root[i]=1/std::sqrt(sum);
            for (size_t j=first; j<end; ++j) {
                T w=f.weight[j]=g[stars::slot(spokes[j])]/sum;
                for (size_t k=j+1; k<end; ++k)
                    g[stars::slot(pairs[pair++])]+=w*g[stars::slot(spokes[k])];
            }
        }
        return true;
    }

    bool build(int n,const vector<Wire>& wires,Row& gain2) {
        if (!compile(n,vector<bool>(n),0,[&](auto connect) {
            for (auto [a,b,_,g]:wires) edges[stars::slot(connect(a,b))].g+=g;
            original=edges.size();
        }) || !factor(base)) return false;
        neighbor.resize(spokes.size());
        for (auto it=order.rbegin(); it!=order.rend(); ++it) {
            int i=spokes[it->first];
            Real bound=0;
            for (size_t j=it->first+1; j<it->first+it->count; ++j) {
                const auto& e=edges[stars::slot(spokes[j])];
                int k=neighbor[j]=e.a==i ? e.b : e.a;
                bound+=base.weight[j]*std::sqrt(gain2[k]);
            }
            // Row i has a new orthogonal coordinate and a weighted
            // sum of parent rows. This bounds the observation norm.
            gain2[i]=base.root[i]*base.root[i]+bound*bound;
        }
        return true;
    }

    template<class T,class U>
    void voltage(const Factor<U>& f,const vector<T>& y,vector<T>& x) const {
        for (auto it=order.rbegin(); it!=order.rend(); ++it) {
            int i=spokes[it->first];
            T value=T(f.root[i])*y[i];
            for (size_t j=it->first+1; j<it->first+it->count; ++j)
                value+=T(f.weight[j])*x[neighbor[j]];
            x[i]=value;
        }
    }

    template<class T,class U>
    void transpose(const Factor<U>& f,vector<T>& z) const {
        for (auto [first,_,count]:order) {
            int i=spokes[first];
            for (size_t j=first+1; j<first+count; ++j)
                z[neighbor[j]]+=T(f.weight[j])*z[i];
            z[i]*=T(f.root[i]);
        }
    }

    // Number of rounded operations on a longest dependency path in
    // B followed by B^T. The caller includes the intervening C stamp.
    void depth(vector<int>& operations) const {
        for (auto [first,_,count]:order)
            for (size_t j=first+1; j<first+count; ++j)
                operations[neighbor[j]]+=2;
        for (auto it=order.rbegin(); it!=order.rend(); ++it) {
            int parent=0;
            for (size_t j=it->first+1; j<it->first+it->count; ++j)
                parent=std::max(parent,operations[neighbor[j]]);
            operations[spokes[it->first]]+=2*it->count+parent;
        }
    }

    // With D the capacitive diagonal, precondition by
    // B^-1 (G+D/s)^-1 B^-T. Use the same symbolic order on every shift.
    void precondition(const Factor<double>& shifted,const Vec& v,Vec& y,Vec& tmp) const {
        std::fill(tmp.begin(),tmp.end(),0.);
        for (auto [first,_,count]:order) {
            int i=spokes[first];
            double z=v[i]/double(base.root[i]);
            tmp[i]+=z;
            for (size_t j=first+1; j<first+count; ++j)
                tmp[neighbor[j]]-=double(base.weight[j])*z;
        }
        transpose(shifted,tmp);
        voltage(shifted,tmp,tmp);
        for (auto [first,_,count]:order) {
            int i=spokes[first];
            double z=tmp[i];
            for (size_t j=first+1; j<first+count; ++j)
                z-=double(base.weight[j])*tmp[neighbor[j]];
            y[i]=z/double(base.root[i]);
        }
    }
};
} // namespace mirch::extraction::rc
