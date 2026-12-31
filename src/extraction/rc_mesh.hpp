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

    // A previous pivot p contributes g_pi * w_pj to every remaining
    // neighbor j of i. Sort each row by elimination order, then read
    // just the suffix after i. This left-looking factor stores one link
    // per filled edge rather than one index per arithmetic operation.
    struct Update { int first, at, end; };
    vector<vector<Update>> previous;

    template<class T> bool factor(Factor<T>& f,const vector<T>* shunt=nullptr,T rate=0) const {
        auto value=[&](size_t k) { return T(edges[k].g)+rate*T(edges[k].c); };
        vector<T> g(order.size()), raw(spokes.size());
        f.weight.resize(spokes.size());
        f.root.resize(order.size());
        for (auto [first,_,count]:order) {
            const int i=spokes[first];
            const size_t end=first+count;
            T ground=value(i)+(shunt ? (*shunt)[i] : 0);
            for (size_t j=first+1; j<end; ++j)
                g[neighbor[j]]=value(stars::slot(spokes[j]));
            for (auto [src,at,last]:previous[i]) {
                T value=raw[at];
                ground+=value*f.weight[src];
                for (int k=at+1; k<last; ++k) g[neighbor[k]]+=value*f.weight[k];
            }
            T sum=ground;
            for (size_t j=first+1; j<end; ++j) sum+=g[neighbor[j]];
            if (!(sum>0) || !std::isfinite(sum)) return false;
            f.root[i]=1/std::sqrt(sum);
            f.weight[first]=ground/sum;
            for (size_t j=first+1; j<end; ++j) {
                raw[j]=g[neighbor[j]];
                f.weight[j]=raw[j]/sum;
            }
        }
        return true;
    }

    template<class Stamp> bool prepare(int n,Stamp stamp) {
        if (!compile<512,false>(n,vector<bool>(n),0,[&](auto connect) {
            stamp(connect);
            original=edges.size();
        })) return false;
        neighbor.resize(spokes.size());
        vector<int> rank(n);
        previous.resize(n);
        for (int k=0; k<n; ++k) rank[spokes[order[k].first]]=k;
        auto other=[&](int slot) {
            auto& e=edges[stars::slot(slot)];
            return slot<0 ? e.a : e.b;
        };
        for (auto [first,_,count]:order) {
            const size_t end=first+count;
            std::sort(spokes.begin()+first+1,spokes.begin()+end,[&](int a,int b) {
                return rank[other(a)]<rank[other(b)];
            });
            for (size_t j=first+1; j<end; ++j) {
                int k=neighbor[j]=other(spokes[j]);
                previous[k].push_back({int(first),int(j),int(end)});
            }
        }
        return true;
    }

    bool build(int n,const vector<Wire>& wires,Row& gain2) {
        if (!prepare(n,[&](auto connect) {
            for (auto [a,b,_,g]:wires) edges[stars::slot(connect(a,b))].g+=g;
        }) || !factor(base)) return false;
        for (auto it=order.rbegin(); it!=order.rend(); ++it) {
            int i=spokes[it->first];
            Real bound=0;
            for (size_t j=it->first+1; j<it->first+it->count; ++j) {
                bound+=base.weight[j]*std::sqrt(gain2[neighbor[j]]);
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
            z[i]=z[i]*T(f.root[i]);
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

    // Inverse of the base voltage transform and its transpose.
    template<class T> void drops(const vector<T>& x,vector<T>& y) const {
        for (auto [first,_,count]:order) {
            int i=spokes[first];
            T z=x[i];
            for (size_t j=first+1; j<first+count; ++j)
                z-=T(base.weight[j])*x[neighbor[j]];
            y[i]=z/T(base.root[i]);
        }
    }

    template<class T> void currents(const vector<T>& v,vector<T>& tmp) const {
        std::fill(tmp.begin(),tmp.end(),0.);
        for (auto [first,_,count]:order) {
            int i=spokes[first];
            T z=v[i]/T(base.root[i]);
            tmp[i]+=z;
            for (size_t j=first+1; j<first+count; ++j)
                tmp[neighbor[j]]-=T(base.weight[j])*z;
        }
    }
};
} // namespace mirch::extraction::rc
