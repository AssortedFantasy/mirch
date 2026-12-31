#pragma once
#include "ac_stars.hpp"
#include "extraction/rc_separator.hpp"

namespace mirch::extraction::rc {

// One eliminated node makes its remaining neighbors a clique. Store
// that set once in the factor row itself. Any older clique meeting
// the pivot is subsumed by the new row, so its references can expire.
// This avoids enumerating pairs and hashing every entry of a dense
// separator merely to learn the symbolic elimination pattern.
struct Ordering {
    vector<stars::Edge> edges;
    vector<stars::Star> order;
    vector<int> spokes, neighbor;
    size_t original=0;

    template<class Stamp> void pattern(int n,Stamp stamp) {
        std::unordered_map<uint64_t,int> ids;
        for (int i=0;i<n;++i) edges.push_back({i,-1});
        stamp([&](int i,int j) {
            if (i<j) std::swap(i,j);
            if (j<0) return i;
            auto [it,added]=ids.try_emplace((uint64_t(i)<<32)|unsigned(j),int(edges.size()));
            if (added) edges.push_back({i,j});
            return it->second;
        });
        original=edges.size();
    }

    bool eliminate(int n,bool partition=false) {
        vector<vector<int>> rows(n);
        for (size_t s=n;s<original;++s) {
            auto [i,j,g,c]=edges[s];
            rows[i].push_back(j);
            rows[j].push_back(i);
        }
        // After removing a degree-d pivot, every touched vertex has
        // at least max(old degree - 1, d - 1) neighbors. Update this
        // lower bound in O(1), and measure the exact union only when
        // that vertex next reaches the head of the queue.
        constexpr int limit=1536;
        vector<int> head(limit+1,-1), prev(n,-1), next(n,-1), bound(n), marked(n,-1);
        vector<bool> retired(n);
        vector<int> priority;
        vector<vector<int>> waiting;
        if (partition) {
            Separators cuts(rows);
            if (!cuts.last) return false;
            priority=std::move(cuts.level);
            waiting.resize(cuts.last+1);
            for (int i=0;i<n;++i) waiting[priority[i]].push_back(i);
        }
        int stage=0,least=limit;
        auto pending=[&](int i){return partition && priority[i]>stage;};
        auto offer=[&](int i,int d) {
            bound[i]=d;
            if (d>limit || pending(i)) return;
            prev[i]=-1;
            next[i]=head[d];
            if (head[d]>=0) prev[head[d]]=i;
            head[d]=i;
            least=std::min(least,d);
        };
        auto unlink=[&](int i) {
            int d=bound[i];
            if (d>limit || pending(i)) return;
            if (prev[i]<0) head[d]=next[i];
            else next[prev[i]]=next[i];
            if (next[i]>=0) prev[next[i]]=prev[i];
        };
        for (int i=0;i<n;++i) offer(i,int(rows[i].size()));
        // The store scales as sum(degree), numeric factorizations
        // as sum(degree^2). Bound each independently, including
        // on sparse graphs with a small, dense core.
        vector<int> neighbors;
        size_t work=0, released=partition ? waiting[0].size() : size_t(n);
        while (order.size()<size_t(n)) {
            while (order.size()==released) {
                ++stage;
                for (int i:waiting[stage]) offer(i,bound[i]);
                released+=waiting[stage].size();
            }
            while (least<=limit && head[least]<0) ++least;
            if (least>limit) return false;
            int i=head[least];
            unlink(i);
            neighbors.clear();
            auto visit=[&](int j) {
                if (bound[j]>=0 && j!=i && marked[j]!=i) {
                    marked[j]=i;
                    neighbors.push_back(j);
                }
            };
            size_t active=0;
            for (int ref:rows[i]) {
                if (ref>=0) {
                    if (bound[ref]<0) continue;
                    visit(ref);
                } else {
                    if (retired[~ref]) continue;
                    auto [first,_,count]=order[~ref];
                    for (int k=1;k<count;++k) visit(neighbor[first+k]);
                }
                rows[i][active++]=ref;
            }
            rows[i].resize(active);
            for (int j:neighbors) marked[j]=-1;
            int d=int(neighbors.size());
            if (d>least) { offer(i,d); continue; }
            work+=size_t(d)*(d+1)/2;
            if (work>std::min<size_t>(2048*original,1u<<29) ||
                neighbor.size()+d+1>std::min<size_t>(64*original,1u<<23)) return false;
            for (int ref:rows[i]) if (ref<0) retired[~ref]=true;
            bound[i]=-1;
            int clique=~int(order.size());
            order.push_back({neighbor.size(),0,d+1});
            neighbor.push_back(i);
            for (int j:neighbors) {
                neighbor.push_back(j);
                if (d>1) rows[j].push_back(clique);
                unlink(j);
                offer(j,std::max(bound[j],d)-1);
            }
        }
        return true;
    }

    template<class Stamp> bool arrange(int n,Stamp stamp) {
        pattern(n,stamp);
        // A local choice can turn a narrow strip into an expensive
        // dense front. Try a nested dissection before declining the
        // factor. The two orders pay the same storage and work caps.
        if (!eliminate(n)) {
            order.clear();
            neighbor.clear();
            if (!eliminate(n,true)) return false;
        }
        // Only original edges carry g and c. Fill entries share
        // one zero slot. Keep rows sorted by pivot rank so numeric
        // assembly can walk each contributing suffix in order.
        vector<int> rank(n);
        for (int k=0;k<n;++k) rank[neighbor[order[k].first]]=k;
        auto before=[&](int a,int b){return rank[a]<rank[b];};
        edges.push_back({-1,-1});
        spokes.assign(neighbor.size(),int(original));
        for (auto [first,_,count]:order) {
            spokes[first]=neighbor[first];
            std::sort(neighbor.begin()+first+1,neighbor.begin()+first+count,before);
        }
        for (size_t s=n;s<original;++s) {
            int i=edges[s].a, j=edges[s].b;
            if (before(j,i)) std::swap(i,j);
            auto [first,_,count]=order[rank[i]];
            auto end=neighbor.begin()+first+count;
            auto pos=std::lower_bound(neighbor.begin()+first+1,end,j,before);
            if (pos==end || *pos!=j) return false;
            spokes[pos-neighbor.begin()]=int(s);
        }
        return true;
    }
};
} // namespace mirch::extraction::rc
