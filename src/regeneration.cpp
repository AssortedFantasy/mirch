#include "regeneration.hpp"
#include "error.hpp"
#include "stamp.hpp"
#include "system.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>

namespace mirch {
namespace {
using Real = long double;
using Row = vector<Real>;

struct Sum {
    Real value = 0, tail = 0;
    void add(Real term) {
        Real next = value+term;
        tail += std::abs(value) >= std::abs(term) ? (value-next)+term : (term-next)+value;
        value = next;
    }
    Real get() const { return value+tail; }
};

// For explicit storage x, C*x' = -F. Project the initial tangent onto an
// expanding direction. No circuit matching. A small eigenvector residual
// is charged to the error allowance instead of assuming an exact mode.
struct Startup {
    vector<int> node;
    Row initial, left;
    vector<std::pair<const Device*,Real>> drive;
    Sum bias;
    Real rate = 0, residual = 0, curvature = 0, floor = 0;
    Real local_curvature = 0, local_radius = infinity;
    int witness = 0;

    bool direction(const vector<Row>& a) {
        int n = node.size();
        Real shift = 0;
        for (const auto& row : a) {
            Real norm = 0;
            for (auto g : row) norm += std::abs(g);
            shift = std::max(shift,norm);
        }
        if (!(shift > 0)) return false;
        // Shifted power iteration on A'. Decline slow convergence or
        // complex dominant pairs. The candidate must pass a residual test.
        for (int i=0; i<n; ++i) left.push_back((i%2 ? -1.L : 1.L)/(i+1));
        Row next(n);
        for (int k=0; k<std::max(96,4*n*n); ++k) {
            std::fill(next.begin(),next.end(),0);
            for (int i=0; i<n; ++i) for (int j=0; j<n; ++j) next[j] += left[i]*a[i][j];
            rate = next[witness]/left[witness];
            residual = 0;
            Real norm = 0;
            for (int i=0; i<n; ++i) {
                residual += std::abs(next[i]-rate*left[i]);
                next[i] += shift*left[i];
                norm += std::abs(next[i]);
            }
            if (k && rate > 0 && residual <= 1e-5L*rate) return true;
            if (!(norm > 0 && std::isfinite(norm))) return false;
            witness = 0;
            for (int i=0; i<n; ++i) {
                left[i] = next[i]/norm;
                if (std::abs(left[i]) > std::abs(left[witness])) witness = i;
            }
        }
        return false;
    }

    bool build(const Circuit& c) {
        // The dense audit is intended for small explicit storage systems.
        // Grounded ideal voltage rails are prescribed, so have no derivative
        // with respect to a storage node. Current drives may be scheduled.
        Vec x(c.size()), cap(c.nodes);
        vector<int> index(c.nodes,-1);
        for (const auto& d : c.devices) {
            auto [p,n,g,b] = d.pin;
            switch (d.kind) {
            case Kind::V: case Kind::C: {
                if (std::min(p,n) >= 0 || std::max(p,n) < 0 || d.source.wave != Wave::DC)
                    return false;
                int i = std::max(p,n);
                if (index[i] != -1) return false;
                if (d.kind == Kind::V) {
                    index[i] = -2;
                    x[i] = p < 0 ? -d.value : d.value;
                } else {
                    if (node.size() == 24) return false;
                    index[i] = int(node.size());
                    x[i] = p < 0 ? -d.ic : d.ic;
                    node.push_back(i);
                    initial.push_back(x[i]);
                    cap[i] = d.value;
                    floor = std::max(floor,Real(std::abs(x[i])));
                }
                break;
            }
            case Kind::NMOS: case Kind::PMOS:
                if (d.model.level != 1 || d.model.gamma || d.model.lambda ||
                    d.model.cgs || d.model.cgd) return false;
                break;
            case Kind::I:
                if (d.source.wave == Wave::Sin) return false; // audit assumes affine drive
                break;
            case Kind::R: case Kind::G: break;
            default: return false;
            }
        }
        if (node.empty() || std::find(index.begin(),index.end(),-1) != index.end()) return false;
        floor = 32*std::numeric_limits<double>::epsilon()*std::max(1.L,floor);
        System sys;
        stamp(c,x,0,sys);
        vector<Row> a(node.size(),Row(node.size()));
        for (auto [i,j,g] : sys.df) if (i < c.nodes && j < c.nodes && index[i] >= 0 && index[j] >= 0)
            a[index[i]][index[j]] -= Real(g)/cap[i];
        if (!direction(a) || !(rate*c.opt.stop > 1)) return false;

        // Evaluate the projection of F at the initial state independently
        // and with compensation. Opposing channel currents can otherwise
        // erase the entire independent drive before the first linear solve.
        auto weight = [&](int i) -> Real {
            return i < 0 || index[i] < 0 ? 0 : left[index[i]]/cap[i];
        };
        vector<Row> quadratic(node.size(),Row(node.size()));
        vector<Sum> tangent(node.size());
        Real scale = 0;
        auto gradient = [&](int i, Real value) {
            if (i >= 0 && index[i] >= 0) {
                tangent[index[i]].add(value);
                scale += std::abs(value);
            }
        };
        for (const auto& d : c.devices) {
            auto [p,n,u,v] = d.pin;
            bool mos = d.kind == Kind::NMOS || d.kind == Kind::PMOS;
            Real gain = weight(mos ? u : n)-weight(p);
            if (!gain) continue;
            if (d.kind == Kind::I) drive.emplace_back(&d,gain);
            if (d.kind == Kind::R) {
                bias.add(gain*(Real(get(x,p))-get(x,n))/d.value);
                gradient(p,gain/d.value);
                gradient(n,-gain/d.value);
            }
            if (d.kind == Kind::G) {
                bias.add(gain*d.value*(Real(get(x,u))-get(x,v)));
                gradient(u,gain*d.value);
                gradient(v,-gain*d.value);
            }
            if (!mos) continue;
            // The level-1 channel in all regions, including reversal, is
            // the difference of two squared positive overdrives. Each
            // overdrive moves by <= 2*rho. The derivative of [u]+^2/2
            // is 1-Lipschitz, giving <= 4*beta*rho^2 total remainder.
            int sign = d.kind == Kind::NMOS ? 1 : -1;
            auto over = [&](int pin) {
                return std::max(0.L,sign*(Real(get(x,n))-get(x,pin)-d.model.vto));
            };
            Real low = over(u), high = over(p);
            Real beta = Real(d.model.kp)*d.w/d.l;
            bias.add(gain*sign*beta*(low-high)*(low+high)/2);
            curvature += std::abs(gain)*4*beta;

            // Until the nearest overdrive changes sign, each active
            // channel term is a quadratic in the state voltages. Sum its
            // projected coefficients before bounding the remainder. This
            // keeps a common-mode displacement from hiding a much smaller
            // signal when the projected nonlinear terms cancel.
            auto collect = [&](int terminal, Real factor) {
                int i = n < 0 ? -1 : index[n];
                int j = terminal < 0 ? -1 : index[terminal];
                if ((i < 0 && j < 0) || i == j) return;
                Real overdrive = sign*(Real(get(x,n))-get(x,terminal)-d.model.vto);
                int moving = (i >= 0)+(j >= 0);
                local_radius = std::min(local_radius,std::abs(overdrive)/moving);
                if (overdrive <= 0) return;
                gradient(n,2*sign*factor*overdrive);
                gradient(terminal,-2*sign*factor*overdrive);
                if (i >= 0) quadratic[i][i] += factor;
                if (j >= 0) quadratic[j][j] += factor;
                if (i >= 0 && j >= 0) {
                    quadratic[i][j] -= factor;
                    quadratic[j][i] -= factor;
                }
            };
            collect(u,gain*sign*beta/2);
            collect(p,-gain*sign*beta/2);
        }
        for (const auto& row : quadratic) for (auto q : row) local_curvature += std::abs(q);
        // The binary64 Jacobian found a candidate. Measure its defect
        // against the same compensated device expansion as the drive.
        rate = tangent[witness].get()/left[witness];
        residual = 64*std::numeric_limits<Real>::epsilon()*scale;
        for (size_t i=0; i<node.size(); ++i)
            residual += std::abs(tangent[i].get()-rate*left[i]);
        return rate*c.opt.stop > 1 && residual <= 1e-5L*rate;
    }

    Real forcing(double t) const {
        Sum f = bias;
        for (auto [src,weight] : drive) f.add(weight*src->source.at(t,src->value));
        return f.get();
    }
};
} // namespace

Sample nonlinear_regeneration(const Circuit& c) {
    Startup s;
    if (!s.build(c)) return {};
    const Real start = s.forcing(0);
    return [&c,r=std::move(s),before=start,previous=0.,expected=Real(0),error=Real(0),
            last=Real(0),active=true](double t,const Vec& x) mutable {
        if (!active) return;
        Real observed = 0, motion = 0;
        for (size_t i=0; i<r.node.size(); ++i) {
            Real d = x[r.node[i]]-r.initial[i];
            observed += r.left[i]*d;
            motion = std::max(motion,std::abs(d));
        }
        Real after = r.forcing(t);
        Real z = (Real(t)-previous)*r.rate;
        previous = t;
        if (!last && !motion && !expected && !error && !before && !after) return;
        // u = w'*(x-x0), u' = rate*u + affine drive + remainder.
        // Divide by exp(z) to test a long step without overflow.
        Real decay = std::exp(-z), one = -std::expm1(-z);
        Real phi = z < 1e-5L ? z*(0.5L-z/3+z*z/8) : one/z-decay;
        Real predicted = expected+(before*one+(after-before)*phi)/r.rate;
        // Test the hypothesis that the path stayed within twice the
        // displacement seen at the endpoints. A contradiction means
        // either an inaccurate state or a missed interior excursion.
        Real radius = 2*std::max(last,motion)+r.floor;
        Real curvature = radius < r.local_radius ? r.local_curvature : r.curvature;
        Real remainder = (r.residual+curvature*radius)*radius;
        Real envelope = error+one*remainder/r.rate;
        Real budget = 16*c.opt.atol*decay+std::clamp(64*c.opt.rtol,0.005,0.25)*std::abs(predicted);
        if (std::abs(predicted-decay*observed) > envelope+budget) {
            std::ostringstream out;
            out << std::setprecision(12) << "At " << t << " s, the startup mode near "
                << c.names[r.node[r.witness]] << " grows at " << r.rate << " per second. "
                   "Accepted motion of " << motion << " V disagrees with projected drive "
                   "or misses a larger excursion. Check current cancellation, initial bias "
                   "and timestep. A smaller step alone may lose increments below voltage resolution.";
            throw Error("E_GROWTH",out.str());
        }
        if (decay == 0 || envelope > decay*1e6L) {
            active = false;
            return;
        }
        error = envelope/decay;
        expected = predicted/decay;
        before = after;
        last = motion;
    };
}
} // namespace mirch
