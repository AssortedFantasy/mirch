#pragma once
#include <algorithm>
#include <cstdlib>
#include <vector>

// Delay separator vertices while minimum degree eliminates their
// interiors. No geometry is required. Adjacent vertices differ by at
// most one BFS level. Removing a whole level therefore disconnects
// the two sides, including any branches that hang off the separator.
namespace mirch::extraction::rc {
struct Separators {
    const std::vector<std::vector<int>>& rows;
    std::vector<int> depth,level;
    int last=0;
    explicit Separators(const std::vector<std::vector<int>>& graph)
        : rows(graph),depth(rows.size(),-1),level(rows.size()) {
        for (int i=0;i<int(rows.size());++i) if (depth[i]==-1)
            last=std::max(last,(partition(i)+1)/2);
    }

private:
    // -1 is unvisited. -2 is either a boundary or a completed block.
    void traverse(int start,std::vector<int>& part) {
        part.clear();
        part.push_back(start);
        depth[start]=0;
        for (size_t k=0;k<part.size();++k) {
            int i=part[k];
            for (int j:rows[i]) if (depth[j]==-1) {
                depth[j]=depth[i]+1;
                part.push_back(j);
            }
        }
    }

    int partition(int seed) {
        std::vector<int> part;
        traverse(seed,part);
        const int n=int(part.size());
        if (n<512) {
            for (int i:part) depth[i]=-2;
            return 0;
        }
        int end=part.back();
        for (int i:part) depth[i]=-1;
        traverse(end,part);
        // Isolate at least a third on either side. Prefer the
        // thinnest eligible frontier, then the most even split.
        int cut=-1,width=n/8,imbalance=n;
        for (int a=0,b; a<n; a=b) {
            b=a+1;
            while (b<n && depth[part[b]]==depth[part[a]]) ++b;
            if (3*std::min(a,n-b)<n) continue;
            int gap=std::abs(a+b-n);
            if (b-a<width || (b-a==width && gap<imbalance)) {
                width=b-a;
                imbalance=gap;
                cut=a;
            }
        }
        if (cut<0) {
            for (int i:part) depth[i]=-2;
            return 0;
        }
        for (int i:part) depth[i]=-1;
        for (int k=cut;k<cut+width;++k) depth[part[k]]=-2;
        int height=0;
        for (int i:part) if (depth[i]==-1)
            height=std::max(height,partition(i));
        // Let adjacent levels compete on degree. Forcing every
        // separator to finish before its parent can increase fill.
        for (int k=cut;k<cut+width;++k) level[part[k]]=height/2+1;
        return height+1;
    }
};
} // namespace mirch::extraction::rc
