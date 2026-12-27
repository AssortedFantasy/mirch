// Independent resistance tolerances on an n by n unit mesh.
// Approximate transforms only propose potentials and a periodic Green function.
// Every sign decision and the final voltage bracket use integer residuals.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
using Int = std::int64_t;
using Wide = __int128_t;
using std::vector;
using Vec = vector<double>;
using Fixed = vector<Int>;
constexpr Int T = Int(1)<<57;   // volts
constexpr Int A = Int(1)<<40;   // absolute current estimates
constexpr Int G = Int(1)<<54;   // kernel majorants
constexpr Int decimal = 1000000000000LL;

void check(bool ok, const char* what) {
    if (!ok) throw std::runtime_error(what);
}
Wide mag(Wide x) { return x < 0 ? -x : x; }
Int ceil_pos(Wide x, Wide d) {
    check(x >= 0 && d > 0 && x/d < (Wide(1)<<62), "integer bound out of range");
    return Int((x+d-1)/d);
}

struct Edge { int i, j; };
struct Grid {
    const int n, size, percent;
    vector<Edge> edges;
    Grid(int side, int deviation) : n(side), size(n*n), percent(deviation) {
        for (int i=0; i<size; ++i) {
            if (i%n+1<n) edges.push_back({i,i+1});
            if (i+n<size) edges.push_back({i,i+n});
        }
    }
};

// Invert the nominal Neumann Laplacian on the subspace of balanced loads.
// Iterative refinement deals with the changed conductances. The final residual
// against the actual branches controls the error even if refinement stalls.
struct Solver {
    const Grid& g;
    Vec cosine, eigen;
    explicit Solver(const Grid& graph)
        : g(graph), cosine(g.size), eigen(g.size) {
        int n=g.n;
        for (int k=0; k<n; ++k)
            for (int j=0; j<n; ++j) {
                double h=std::numbers::pi/n;
                cosine[k*n+j]=std::sqrt((k?2.:1.)/n)*std::cos(h*k*(j+.5));
                if (j+k) eigen[k*n+j]=1./(4-2*std::cos(h*k)-2*std::cos(h*j));
            }
    }
    Vec inverse(Vec load) const {
        int n=g.n;
        // Row transform composed with transposition. Two passes per direction.
        Vec tmp(g.size);
        for (int pass=0; pass<4; ++pass) {
            std::fill(tmp.begin(),tmp.end(),0.);
            for (int k=0; k<n; ++k)
                for (int j=0; j<n; ++j) {
                    double c=cosine[pass<2?k*n+j:j*n+k];
                    for (int i=0; i<n; ++i) tmp[k*n+i]+=c*load[j*n+i];
                }
            for (int j=0; j<n; ++j)
                for (int i=0; i<n; ++i) load[j*n+i]=tmp[i*n+j];
            if (pass==1)
                for (int i=0; i<g.size; ++i) load[i]*=eigen[i];
        }
        return load;
    }

    struct State {
        Fixed u; // potential times T
        Int err; // bound on error of any edge drop times T
    };
    State solve(int source, const vector<int>& setting) const {
        int p=g.percent, q=10000-p*p;
        const Wide unit=Wide(T)*q;
        Fixed u(g.size);
        vector<Wide> r(g.size);
        Vec b(g.size);
        for (int step=0; ; ++step) {
            std::fill(r.begin(),r.end(),0);
            r[source]=unit;
            r.back()=-unit;
            for (size_t k=0; k<g.edges.size(); ++k) {
                auto [i,j]=g.edges[k];
                Wide flow=(Wide(u[i])-u[j])*(100*q/(100+setting[k]));
                r[i]-=flow;
                r[j]+=flow;
            }
            Wide sum=0;
            for (Wide t:r) sum+=mag(t);
            // Superpose one injection/sink pair at a time. No branch carries
            // more than the pair's injected current. All R are below 2 ohms.
            if (sum <= Wide(g.size)*q*3 || step==16)
                return {std::move(u),ceil_pos(sum,q)};
            for (int i=0;i<g.size;++i) b[i]=double(r[i])/double(unit);
            auto v=inverse(b);
            for (int i=0;i<g.size;++i) {
                double d=v[i]-v.back();
                check(std::abs(d)<32,"correction out of range");
                Wide next=Wide(u[i])+std::llround(d*T);
                check(mag(next)<32*Wide(T),"potential out of range");
                u[i]=Int(next);
            }
        }
    }
};

// Periodic torus potential with a unit point injection and uniform sink.
// Direct cosine sums propose a rational approximation. Its exact KCL error
// accounts for transform errors without relying on a floating point FFT bound.
Fixed green(int m) {
    // Combine modes k and m-k and use both coordinate reflections and
    // x/y exchange. Only one octant of this square torus has to be solved.
    const int n=m/2, len=n+1;
    vector<long double> c(len*len), tmp(len*len);
    vector<long double> mult(len,2);
    mult[0]=mult[n]=1;
    for (int i=0;i<len;++i)
        for (int j=0;j<len;++j)
            c[i*len+j]=std::cos((2*std::numbers::pi_v<long double>/m)*((i*j)%m));
    for (int a=0;a<len;++a)
        for (int b=0;b<len;++b) if (a+b) {
            long double f=mult[a]*mult[b]/(4-2*c[len+a]-2*c[len+b]);
            for (int x=0;x<len;++x) tmp[a*len+x]+=f*c[b*len+x];
        }
    Fixed out(m*m);
    const Int unit=(Int(1)<<61)/(m*m);
    for (int y=0;y<len;++y)
        for (int x=0;x<=y;++x) {
            long double v=0;
            for (int a=0;a<len;++a) v+=tmp[a*len+x]*c[a*len+y];
            check(std::abs(v*unit)<(Int(1)<<62),"Green function range");
            Int value=std::llround(v*unit);
            for (int i:{x,(m-x)%m})
                for (int j:{y,(m-y)%m})
                    out[i*m+j]=out[j*m+i]=value;
        }
    return out;
}

struct Kernel {
    const Grid& g;
    const int m;
    vector<int> radius;
    Fixed weight;
    Wide row=0;
    // Each primal edge borders two faces. Horizontal edges take a y difference
    // of the face potential, vertical ones an x difference with reversed sign.
    // Store the anchor and its three reflected images for the input.
    struct Image { int x,y,rx,ry; };
    vector<Image> image;

    explicit Kernel(const Grid& graph) : g(graph), m(2*g.n) {
        const Int unit=(Int(1)<<61)/(m*m), scale=unit*m*m;
        auto v=green(m);
        auto at=[&](int x,int y)->Wide { return v[((y+m)%m)*m+(x+m)%m]; };
        Wide err=0;
        for (int y=0;y<m;++y)
            for (int x=0;x<m;++x) {
                Wide lhs=4*at(x,y)-at(x-1,y)-at(x+1,y)-at(x,y-1)-at(x,y+1);
                err+=mag(lhs+unit-((x||y)?0:scale));
            }
        // For the unit torus, one difference has error <= err/2, two <= err.
        Fixed shells(g.n+1);
        for (int y=0;y<m;++y)
            for (int x=0;x<m;++x) {
                int r=std::max(std::min(x,m-x),std::min(y,m-y));
                for (int a=0;a<2;++a)
                    for (int b=0;b<2;++b) {
                        auto f=[&](int i,int j){return at(x+a*i+b*j,y+(1-a)*i+(1-b)*j);};
                        Wide d=mag(f(1,-1)-f(1,0)-f(0,-1)+f(0,0));
                        shells[r]=std::max(shells[r],ceil_pos((d+err)*G,scale));
                    }
            }
        // Constant upper bound per square annulus. Sum it by prefix rectangles.
        int old_area=0;
        for (int lo=0;lo<=g.n;) {
            int hi=std::min(g.n,lo+lo/4);
            radius.push_back(hi);
            weight.push_back(*std::max_element(shells.begin()+lo,shells.begin()+hi+1));
            int len=std::min(m,2*hi+1);
            row+=Wide(weight.back())*(len*len-old_area)*2*g.percent;
            old_area=len*len;
            lo=hi+1;
        }
        for (auto [i,j]:g.edges) {
            int h=(j==i+1), x=i%g.n+h, y=i/g.n+1-h;
            image.push_back({x,y,m-x-1+h,m-y-h});
        }
    }
    bool contracts() const { return row<100*Wide(G); }

    // Positive map B >= (percent/100) |cycle projection|, rounded up.
    // Repeating the torus twice in either direction removes wrap branches.
    Fixed apply(const Fixed& v) const {
        int pitch=2*m+1;
        Fixed integral(pitch*pitch);
        Wide total=0;
        for (size_t k=0;k<v.size();++k) {
            auto [x,y,rx,ry]=image[k];
            total+=v[k];
            // Four images of each input, in four tiles. Bound every prefix
            // by 16 * total < 2^62 before accumulating the next input.
            check(v[k]>=0 && total<(Wide(1)<<58),"current bound too large");
            for (int a:{x,rx})
                for (int b:{y,ry}) integral[(b+1)*pitch+a+1]+=v[k];
        }
        for (int y=1;y<=m;++y) {
            auto p=integral.begin()+y*pitch+1;
            std::copy_n(p,m,p+m);
        }
        std::copy_n(integral.begin()+pitch,m*pitch,integral.begin()+(m+1)*pitch);
        for (int y=1;y<=2*m;++y) {
            Int sum=0;
            for (int x=1;x<=2*m;++x) {
                int index=y*pitch+x;
                sum+=integral[index];
                integral[index]=integral[index-pitch]+sum;
            }
        }
        // Two differently oriented edges may share the same anchor.
        // Reuse that annulus sum on the second visit.
        Fixed result(v.size()), cached((g.n+1)*(g.n+1),-1);
        for (size_t k=0;k<v.size();++k) {
            auto x=image[k].x,y=image[k].y;
            Int& bound=cached[y*(g.n+1)+x];
            if (bound>=0) {
                result[k]=bound;
                continue;
            }
            int i=x+m,j=y+m;
            Wide value=0;
            Int last=0;
            for (size_t u=0;u<radius.size();++u) {
                int r=radius[u],a=i-r,b=i+std::min(r+1,g.n);
                int c=(j-r)*pitch,d=(j+std::min(r+1,g.n))*pitch;
                Int area=integral[d+b]-integral[d+a]-integral[c+b]+integral[c+a];
                value+=Wide(area-last)*weight[u];
                last=area;
            }
            result[k]=bound=ceil_pos(value*g.percent,100*Wide(G));
        }
        return result;
    }

    // Solve w >= B (free + w). A nonnegative geometric tail closes the
    // inequality even when the iteration has not converged to the last bit.
    Fixed uncertainty(const Solver::State& s,const vector<int>& setting) const {
        Fixed free(setting.size()),w(setting.size());
        for (size_t k=0;k<setting.size();++k) if (!setting[k]) {
            auto [i,j]=g.edges[k];
            free[k]=ceil_pos(mag(Wide(s.u[i])-s.u[j])+s.err,T/A);
        }
        // During contraction max(next) <= max(v) < 2^58. The tail
        // is checked separately in ceil_pos and fits below 2^63 with next.
        for (int iteration=0; ; ++iteration) {
            Fixed v=w;
            for (size_t k=0;k<w.size();++k) v[k]+=free[k];
            auto next=apply(v);
            Int diff=0;
            for (size_t k=0;k<w.size();++k) diff=std::max(diff,next[k]-w[k]);
            if (diff<100 || iteration==10) {
                Int tail=ceil_pos(Wide(diff)*row,100*Wide(G)-row);
                for (Int& t:next) t+=tail;
                return next;
            }
            w.swap(next);
        }
    }
};

void voltage(Int value,Int err,int n) {
    Wide noise=2*Wide(n-1)*err;
    Wide out=Wide(value)*decimal;
    auto floor_div=[](Wide x) { return Int(x/T-(x%T<0)); };
    std::cout << ",\"lower_pV\":" << floor_div(out-noise*decimal)
              << ",\"upper_pV\":" << -floor_div(-out-noise*decimal);
}

bool extremum(const Solver& solver,const Kernel& kernel,int drive,int probe,int sense) {
    const Grid& g=solver.g;
    int count=int(g.edges.size());
    vector<int> setting(count);
    std::cout << "{\"remaining\":[" << count;
    for (int round=0;count && round<20 && kernel.contracts();++round) {
        auto x=solver.solve(drive,setting);
        auto z=solver.solve(probe,setting);
        auto a=kernel.uncertainty(x,setting);
        auto b=kernel.uncertainty(z,setting);
        int prev=count;
        for (size_t k=0;k<g.edges.size();++k) if (!setting[k]) {
            auto [i,j]=g.edges[k];
            Wide dx=Wide(x.u[i])-x.u[j],dz=Wide(z.u[i])-z.u[j];
            if (mag(dx)<=x.err+Wide(a[k])*(T/A) || mag(dz)<=z.err+Wide(b[k])*(T/A))
                continue;
            setting[k]=sense*((dx>0)==(dz>0)?1:-1)*g.percent;
            --count;
        }
        std::cout << ',' << count;
        if (count==prev) break;
    }
    std::cout << "],\"status\":\"" << (count?"unresolved":"proved") << "\"";
    if (!count) {
        auto x=solver.solve(drive,setting);
        voltage(x.u[probe],x.err,g.n);
        std::cout << ",\"corner\":\"";
        for (int t:setting) std::cout << (t>0?'+':'-');
        std::cout << '"';
    }
    std::cout << "}";
    return !count;
}
} // namespace

int main(int argc,char** argv) try {
    check(argc>=2 && argc<=5,"usage: corner N [source [probe [percent]]]");
    auto arg=[&](int k,int fallback) {
        if (k>=argc) return fallback;
        std::string s(argv[k]);
        size_t i=0;
        int v=std::stoi(s,&i);
        check(i==s.size(),"invalid integer");
        return v;
    };
    int n=arg(1,0),p=arg(4,1);
    check(n>=2 && n<=128 && p>=1 && p<=99,"require 2 <= n <= 128, 1 <= percent <= 99");
    int drive=arg(2,0),probe=arg(3,n*n-n+n/3);
    check(drive>=0 && drive<n*n-1 && probe>=0 && probe<n*n-1,"terminal out of range");
    Grid g(n,p);
    Solver solver(g);
    Kernel kernel(g);
    std::cout << "{\"n\":" << n << ",\"drive\":" << drive << ",\"probe\":" << probe
              << ",\"percent\":" << p << ",\"min\":";
    bool low=extremum(solver,kernel,drive,probe,-1);
    std::cout << ",\"max\":";
    bool high=extremum(solver,kernel,drive,probe,1);
    std::cout << "}\n";
    return low && high ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 2;
}
