#include "vswitch.hpp"
#include "diagnose.hpp"
#include "circuit.hpp"
#include "storage.hpp"
#include "bipolar.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cctype>
#include <sstream>

namespace mirch {
namespace {

string number(double x, int digits = 8) {
    char text[64];
    auto end = digits ? std::to_chars(text,text+sizeof(text),x,std::chars_format::general,digits)
                      : std::to_chars(text,text+sizeof(text),x);
    return string(text,end.ptr);
}

string label(const Device& d) {
    return d.origin.empty() ? d.name : d.name + " (" + d.origin + ")";
}

string node(const Circuit& c, int i) { return i < 0 ? "0" : c.names[i]; }
string voltage(const Circuit& c, int p, int n) {
    return "v(" + node(c,p) + (n < 0 ? "" : "," + node(c,n)) + ")";
}

bool mos(const Device& d) { return d.kind == Kind::NMOS || d.kind == Kind::PMOS; }
bool bipolar(const Device& d) { return d.kind == Kind::NPN || d.kind == Kind::PNP; }

int pins(const Device& d) {
    if (d.kind == Kind::K || (d.physics && d.physics->model == &thermal_case_model())) return 0;
    if (d.physics && d.physics->model == &jfet_model()) return 3;
    return mos(d) || bipolar(d) || d.kind == Kind::G || d.kind == Kind::E ||
           d.kind == Kind::T || (d.kind == Kind::Switch && d.control < 0) || continuous_switch(d) ? 4 : 2;
}

struct Step {
    int from, to;
    const Device* via;
};

// Rebuild the proof only on request or on failure. Union-find parent
// links compress paths and therefore cannot identify the actual devices.
template<class Eligible>
vector<Step> path(const Circuit& c, int from, int to, Eligible eligible) {
    if (from == to) return {};
    struct Arc { const Device* via; int to, next; };
    vector<Arc> arcs;
    vector<int> head(c.nodes+1, -1);
    auto add = [&](const Device* d, int p, int n) {
        arcs.push_back({d,n,head[p+1]});
        head[p+1] = int(arcs.size())-1;
    };
    for (const auto& d : c.devices) if (eligible(d)) {
        int p = d.pin[0], n = d.pin[1];
        add(&d,p,n);
        add(&d,n,p);
    }
    vector<int> queue{from};
    vector<int> pred(c.nodes+1, -1);
    for (size_t k=0; k<queue.size() && pred[to+1] < 0; ++k) {
        for (int j=head[queue[k]+1]; j>=0; j=arcs[j].next) {
            int n = arcs[j].to;
            if (n == from || pred[n+1] >= 0) continue;
            pred[n+1] = j;
            queue.push_back(n);
        }
    }
    if (pred[to+1] < 0) return {};
    vector<Step> route;
    for (int n=to; n != from;) {
        auto d = arcs[pred[n+1]].via;
        int p = d->pin[0] == n ? d->pin[1] : d->pin[0];
        route.push_back({p,n,d});
        n = p;
    }
    std::reverse(route.begin(),route.end());
    return route;
}

string route_text(const Circuit& c, const vector<Step>& route, bool sources) {
    std::ostringstream out;
    out << node(c,route.front().from);
    for (size_t i=0; i<route.size(); ++i) {
        if (i == 2 && route.size() > 4) {
            i = route.size()-2;
            out << " ... " << i-2 << " more ... " << node(c,route[i].from);
        }
        const auto& step = route[i];
        const auto& d = *step.via;
        out << " -- " << (sources ? label(d) : d.name);
        if (sources && d.kind != Kind::E) {
            double v = d.kind == Kind::V ? d.source.at(0,d.value) : capacitor_device(d) ? d.ic : 0;
            if (v && d.pin[1] == step.from) v = -v;
            out << " [" << number(v,0) << " V]";
        }
        out << " -- " << node(c,step.to);
    }
    return out.str();
}

} // namespace

namespace diagnostic {
bool touches(const Device& d, int pin) {
#ifdef MIRCH_OSDI
    if (d.osdi_binding) {
        const auto& ports = d.osdi_binding->pins;
        return std::find(ports.begin(),ports.end(),pin) != ports.end() ||
               (pin >= d.osdi_start && pin < d.osdi_start + d.osdi_count);
    }
#endif
    if (pin >= 0 && d.physics) {
        if (d.physics->behavior) {
            const auto& ports = d.physics->resolved_pins;
            auto end = ports.begin() + d.physics->model->num_external_ports();
            return std::find(ports.begin(),end,pin) != end;
        }
        int slot = thermal_sink_pin(d);
        if (slot >= 0 && (d.physics_start == pin || d.pin[slot] == pin)) return true;
    }
    auto end = d.pin.begin()+pins(d);
    return std::find(d.pin.begin(),end,pin) != end;
}

bool touches(const Cascade& block, int index) {
    return index == -1 || index == block.left || index == block.right ||
           std::any_of(block.taps.begin(),block.taps.end(),[&](auto t){return t.node == index;});
}

string quantity(double x, const char* unit) {
    static constexpr const char* prefixes[] = {"a","f","p","n","u","m","","k","M","G","T"};
    if (!x || !std::isfinite(x) || std::abs(x) < 1e-18 || std::abs(x) >= 1e15)
        return number(x) + " " + unit;
    int scale = std::clamp(int(std::floor(std::log10(std::abs(x))/3)), -6, 4);
    return number(x/std::pow(1000.,scale)) + " " + prefixes[scale+6] + unit;
}

string connected(const Circuit& c, int row, int limit) {
    string names;
    int count = 0;
    for (const auto& d : c.devices) {
        if (d.branch != row && d.control != row && !touches(d,row)) continue;
        if (++count <= limit) names += (count == 1 ? "" : ", ") + label(d);
    }
    if (count > limit) names += " and " + std::to_string(count-limit) + " more";
    return names;
}

string constraints(const Circuit& c, bool given, const Device& bad, double required,
                   double imposed, bool conflict) {
    auto [a,b,u,v] = bad.pin;
    // DC joins V and L in declaration order. Given ICs join every V
    // before any C, even when a capacitor occurs on line one.
    auto route = path(c,a,b,[&](const Device& d) {
        if (capacitor_device(bad) && d.kind == Kind::V) return true;
        return &d < &bad && (d.kind == Kind::V || (d.kind == Kind::L && !given)
                            || (capacitor_device(d) && capacitor_device(bad)));
    });
    string prefix = given ? "At initialization, " : "At DC, ";
    string msg = prefix + label(bad);
    if (conflict) {
        msg += " requires " + voltage(c,a,b) + " = " + number(required,0) +
               " V. The circuit already fixes it at " + number(imposed,0) + " V.";
    } else {
        msg += " closes an ideal voltage loop. Individual branch currents are undetermined.";
    }
    if (a == b) msg += " Both terminals are tied to " + node(c,a) + ".";
    else if (!route.empty()) msg += " Trace " + route_text(c,route,true) + ".";
    if (capacitor_device(bad))
        return msg + " Check capacitor polarity and the initial voltage on " + bad.name + ".";
    if (!conflict)
        return msg + " Check for duplicate ideal branches or missing physical series resistance.";
    bool shorted = bad.kind == Kind::L || std::any_of(route.begin(),route.end(),
        [](const Step& s){return s.via->kind == Kind::L;});
    if (shorted) return msg + " Inductors are shorts at DC. Check the intended supply path.";
    return msg + " Check the source values and terminal order.";
}

string isolated(const Circuit& c, bool given, int node_index, const vector<bool>& island) {
    auto inside = [&](int n){ return n >= 0 && n < c.nodes && island[n]; };
    int size = 1;
    string names = node(c,node_index);
    for (int n=node_index+1; n<c.nodes; ++n)
        if (inside(n) && ++size <= 3) names += ", " + node(c,n);
    if (size > 3) names += " and " + std::to_string(size-3) + " more";
    string msg = size == 1 ? "Node " + names + " has" : "Nodes " + names + " have";
    msg += given ? " no return path at initialization." : " no DC return path to ground.";

    const Device *local = nullptr, *cap = nullptr, *current = nullptr, *control = nullptr;
    long double net = 0, total = 0;
    int drives = 0;
    bool complete = true, fixed_inductor = false;
    for (const auto& d : c.devices) {
        auto [p,n,u,v] = d.pin;
        if (!local && inside(p) && inside(n) && (pins(d) == 2 || (inside(u) && inside(v))))
            local = &d;
        if (inside(p) != inside(n)) {
            if (capacitor_device(d) && !given && !cap) cap = &d;
            if (d.kind == Kind::I || (given && d.kind == Kind::L)) {
                ++drives;
                fixed_inductor |= d.kind == Kind::L;
                try {
                    double i = d.kind == Kind::I ? d.source.at(0,d.value) : d.ic;
                    net += inside(p) ? -i : i;
                    total += std::abs(i);
                    if (!current || i != 0) current = &d;
                } catch (const Error&) { complete = false; }
            }
        }
        if (!control && ((mos(d) && d.model.level == 1 && (inside(n) || inside(v))) ||
            (bipolar(d) && inside(v) && d.model.bipolar && !d.model.bipolar->iss) ||
            ((d.kind == Kind::G || d.kind == Kind::E) && (inside(u) || inside(v))))) control = &d;
    }
    if (current) {
        msg += " " + label(*current);
        if (drives > 1) msg += " and " + std::to_string(drives-1) +
                (drives == 2 ? " other current constraint" : " other current constraints");
        if (complete && std::abs(net) > 64*std::numeric_limits<double>::epsilon()*total &&
            std::isfinite(double(net))) {
            msg += net > 0 ? " inject" : " draw";
            if (drives == 1) msg += "s";
            msg += " a net " + quantity(std::abs(double(net)),"A") + " with no balancing path.";
        } else msg += " cannot set a reference voltage.";
    }
    if (cap) msg += " " + label(*cap) + " is open at DC.";
    else if (control) {
        msg += " " + label(*control);
        if (mos(*control))
            msg += inside(control->pin[1]) ? " has an insulated gate." : " has no level 1 bulk current.";
        else if (bipolar(*control)) msg += " has no substrate conduction (ISS = 0).";
        else msg += " senses voltage without drawing input current.";
    } else if (!current && local) msg += " " + label(*local) + " connects only within this group.";
    if (fixed_inductor) return msg + " Check the initial inductor currents and source directions.";
    if (c.opt.analysis == Analysis::Tran && !given && cap)
        return msg + " Check the bias connection or specify the initial voltages and currents.";
    return msg + " Check the intended bias connection at " + node(c,node_index) + ".";
}

string unresolved(const Circuit& c, bool given, const LinearFailure& failure,
                  const Entries& matrix, const Vec& x, const vector<const Device*>& caps,
                  double shunt) {
    int i = failure.index;
    if (i < 0 || i >= int(x.size())) return failure.what();
    bool pivot = failure.code == "E_SINGULAR";
    string eq = i < c.nodes ? voltage(c,i,-1) : i < c.size() ? c.names[i] :
        !pivot && i-c.size() < int(caps.size()) ? "initial voltage on " + label(*caps[i-c.size()])
                                              : "a capacitor voltage slope";
    string msg = given ? "Initialization" : "DC bias";
    bool thermal = is_thermal_node(c,i);
    if (shunt) msg += " with temporary shunt " + quantity(shunt,thermal ? "W/K" : "S");
    if (!pivot) {
        string parts = connected(c,i);
        if (!parts.empty()) eq += " near " + parts;
        return msg + " failed at " + eq + ". " + failure.what();
    }
    if (i >= c.nodes && i < c.size()) {
        // Even a dependent voltage source cannot select a circulating
        // loop current if all controls read voltages. A reduced T line
        // can inject branch-controlled currents, so exclude that case.
        const Device* branch = nullptr;
        bool voltage_control = true;
        for (const auto& d : c.devices) {
            if (d.branch == i) branch = &d;
            if (d.control >= 0) voltage_control = false;
            if ((d.kind == Kind::G || d.kind == Kind::E) &&
                (d.pin[2] >= c.nodes || d.pin[3] >= c.nodes)) voltage_control = false;
        }
        auto ideal = [&](const Device& d) {
            return d.kind == Kind::V || d.kind == Kind::E || (!given && d.kind == Kind::L);
        };
        if (voltage_control && branch && ideal(*branch)) {
            auto route = path(c,branch->pin[0],branch->pin[1],
                              [&](const Device& d){return &d != branch && ideal(d);});
            if (!route.empty())
                return msg + " cannot determine " + eq + ". " + label(*branch)
                    + " closes an ideal loop through " + route_text(c,route,true)
                    + ". Even if the voltages agree, the loop current is undetermined."
                      " Check which source should drive these terminals.";
        }
    }
    msg += " could not resolve the pivot for " + eq + ".";
    if (thermal)
        return msg + " Temperature rise " + quantity(x[i],"K") + " at this iterate. Check " +
               connected(c,i) + " for thermal feedback and a path to ambient.";
    if (i < c.nodes) {
        bool flat = std::none_of(matrix.begin(),matrix.end(),
            [i](Entry e){return e.row == i && e.value != 0;});
        if (flat) {
            msg += " Its current balance has zero slope at this iterate (" +
                   quantity(x[i],"V") + ").";
            for (const auto& d : c.devices) {
                auto [drain,gate,source,body] = d.pin;
                if (!mos(d) || d.model.level != 1 || d.model.gamma != 0 ||
                    (i != drain && i != source) || drain == source) continue;
                double sign = d.kind == Kind::NMOS ? 1 : -1;
                int low = sign*(get(x,drain)-get(x,source)) < 0 ? drain : source;
                double bias = get(x,gate)-get(x,low);
                if (sign*(bias-d.model.vto) <= 0) {
                    return msg + " " + label(d) + " is off here, with " + voltage(c,gate,low)
                        + " = " + quantity(bias,"V") + " and VTO = " + quantity(d.model.vto,"V")
                        + ". Check the gate drive and the intended bias path at " + node(c,i) + ".";
                }
            }
        } else if (std::none_of(matrix.begin(),matrix.end(),
                   [i](Entry e){return e.col == i && e.value != 0;})) {
            msg += " No linearized equation responds to changes in this voltage at this iterate.";
        }
    }
    string parts = connected(c,i);
    if (!parts.empty()) msg += " Connected to " + parts + ".";
    if (i >= c.size()) return msg + " Check dependent sources and capacitor voltage constraints.";
    if (i >= c.nodes) return msg + " Check ideal voltage constraints and branch connections.";
    return msg + " Check device bias, connectivity and scaling.";
}

} // namespace diagnostic

void describe_node(const Circuit& c, int index, std::ostream& out) {
    using diagnostic::quantity;
    if (index < -1 || index >= c.nodes) throw Error("E_NAME", "Unknown node index.");
    if (is_thermal_node(c,index)) {
        out << "Temperature rise " << node(c,index) << "  (K above ambient)\n";
        for (const auto& d : c.devices) if (d.physics_start == index) {
            int slot = thermal_sink_pin(d);
            if (slot < 0) continue;
            int parent = d.pin[slot];
            const auto& data = *d.physics;
            auto read = [&](const char* name) { return data.params.at(data.model->find_param(name)); };
            out << "  " << d.name << " to " << (parent < 0 ? "ambient" : node(c,parent))
                << " via " << quantity(read("rth"),"K/W")
                << "  heat capacity " << quantity(read("cth"),"J/K") << '\n';
            break;
        }
        out << "  Connected to " << diagnostic::connected(c,index,8) << '\n';
        return;
    }
    const bool given = c.opt.analysis == Analysis::Tran && c.opt.given;
    out << "Node " << node(c,index);
    if (index == -1) out << "  (ground reference)";
    out << '\n';
    if (index >= 0) {
        auto route = path(c,index,-1,[&](const Device& d) {
            return d.kind == Kind::R || d.kind == Kind::V ||
                   (given ? capacitor_device(d) : d.kind == Kind::L);
        });
        if (route.empty()) {
            out << (given ? "  No route to 0 using only R, independent V and initial capacitor voltages."
                          : "  No route to 0 using only R, independent V and DC inductor shorts.")
                << " Other paths may depend on the model or analysis.\n";
        } else {
            out << (given ? "  Initial-state path  " : "  DC path  ")
                << route_text(c,route,false) << '\n';
        }
    }
    int count = 0;
    constexpr int limit = 8;
    for (const auto& d : c.devices) if (diagnostic::touches(d,index)) {
        if (++count > limit) continue;
        auto [p,n,u,v] = d.pin;
        out << "  " << d.name << "  ";
        if (d.physics && d.physics->behavior) {
            const auto& law = *d.physics->model;
            out << law.id;
            for (int j=0; j<law.num_external_ports(); ++j)
                out << "  " << law.ports[j].name << "=" << node(c,d.physics->resolved_pins.at(j));
        } else if (d.physics && d.physics->model == &jfet_model()) {
            out << "d=" << node(c,p) << "  g=" << node(c,n) << "  s=" << node(c,u)
                << "  model=" << d.model.name;
        } else if (mos(d) || bipolar(d)) {
            static constexpr const char* m[] = {"drain","gate","source","body"};
            static constexpr const char* q[] = {"collector","base","emitter","substrate"};
            const auto* role = mos(d) ? m : q;
            for (int i=0; i<4; ++i) if (d.pin[i] == index) out << role[i] << "  ";
            for (int i=0; i<4; ++i) if (d.pin[i] != index)
                out << role[i] << "=" << node(c,d.pin[i]) << "  ";
            out << "model=" << d.model.name;
        } else if (pins(d) == 4) {
            out << (d.kind == Kind::T ? "near " : "output ") << voltage(c,p,n)
                << (d.kind == Kind::T ? "  far " : "  control ") << voltage(c,u,v);
        } else {
            out << node(c,p) << " to " << node(c,n);
            if (d.kind == Kind::R) out << "  " << quantity(d.value,"Ohm");
            if (d.kind == Kind::D) out << "  diode " << d.model.name;
            if (capacitor_device(d) || d.kind == Kind::L) {
                bool cap = capacitor_device(d);
                if (moving_storage(d)) out << "  time-dependent";
                else if (voltage_cap(d)) out << "  voltage-dependent";
                else out << "  " << quantity(d.value,cap ? "F" : "H");
                if (given) out << "  initial " << quantity(d.ic,cap ? "V" : "A");
                else out << (cap ? "  open at DC" : "  short at DC");
            }
            if (d.kind == Kind::I || d.kind == Kind::V) {
                if (d.source.wave == Wave::DC)
                    out << "  " << quantity(d.value,d.kind == Kind::I ? "A" : "V");
                else out << "  time-dependent source";
            }
        }
        if (!d.origin.empty()) out << "  " << d.origin;
        out << '\n';
    }
    for (const auto& block : c.cascades) if (diagnostic::touches(block,index)) {
        if (++count <= limit)
            out << "  " << block.name << "  " << block.sections << " RC sections  " << block.origin << '\n';
    }
    if (count > limit) out << "  ... " << count-limit << " more connections\n";
}

bool describe_node(const Circuit& c, const string& name, std::ostream& out) {
    for (int k=-1; k<c.nodes; ++k) {
        std::string_view candidate = k == -1 ? std::string_view("0") : std::string_view(c.names[k]);
        if (candidate.size() == name.size() &&
            std::equal(name.begin(),name.end(),candidate.begin(),[](unsigned char a, unsigned char b) {
                return std::tolower(a) == std::tolower(b);
            })) {
            describe_node(c,k,out);
            return true;
        }
    }
    return false;
}
} // namespace mirch
