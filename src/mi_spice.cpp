#include "mi_spice.hpp"
#include "hierarchy.hpp"
#include "passive_input.hpp"
#include "model_library.hpp"
#include "parameter_arithmetic.hpp"

#include <algorithm>
#include <set>

namespace mirch::mi {
namespace {
using input::Cursor;
using input::View;
using input::lower;
using input::fail;
using input::Fields;
using K = Expr::Kind;

SourceSpan location(const input::Line& line) {
    return {line.file->path, size_t(line.line), 1};
}

string identifier(View text) {
    if (!input::is_identifier(text) && !(text.starts_with('_') && input::is_identifier("a" + string(text))))
        fail("expected a checked identifier, got " + string(text), "E_COMPONENT");
    return string(text);
}

// Subcircuit declarations and calls both start with a positional list
// ending before the first key=value pair, with or without 'params:'.
vector<string> positional(Cursor& in) {
    vector<string> names;
    while (!in.empty()) {
        auto saved = in;
        auto id = in.name();
        if (in.eat('=')) {
            in = saved;
            break;
        }
        if (lower(id) == "params:") {
            if (in.empty()) fail("expected parameter assignments after params:", "E_SUBCKT");
            break;
        }
        names.emplace_back(id);
    }
    return names;
}

// An imported expression is a scalar in the SPICE parameter environment.
// Retain its unit conversion at the checked boundary, including for a
// direct edit of a leaf or an expression supplied to a child X instance.
Expr scalar(View token, const string& unit, const SourceSpan& at) {
    if ((token.starts_with('{') && token.ends_with('}')) ||
        (token.starts_with('\'') && token.ends_with('\'')))
        token = token.substr(1,token.size()-2);
    return {K::Spice, string(token), at, {{"unit", {K::Literal, unit, at, {}}, at}}};
}

string default_unit(const string& key, const string& scale) {
    if (key == "w" || key == "l" || key == "width" || key == "length" || key == "total" ||
        key == "pd" || key == "ps" || key == "sa" || key == "sb" || key == "sd" || key == "sc") return scale;
    if (key == "ad" || key == "as") {
        double distance = parse_quantity(scale).value;
        char buf[64];
        auto [end, ec] = std::to_chars(buf,buf+sizeof buf,distance*distance);
        if (ec != std::errc() || !std::isnormal(distance*distance))
            fail("area scale out of range","E_UNIT");
        return string(buf,end) + "[m^2]";
    }
    if (key == "delvto" || key == "delvt0") return "1V";
    return "1";
}

struct Wrappers {
    const ModelImport& source;
    ComponentLibrary& result;
    std::map<string,string> names;
    std::set<string> units_used;
    std::map<string,std::set<string>> local_cards{};

    void parameters(Component& def, Cursor& in, const SourceSpan& at, bool header) {
        Fields fields(in);
        if (!header && fields.items.empty()) fail("empty .param", "E_PARAM");
        for (const auto& [key, value] : fields.items) {
            auto declared = source.units.find(key);
            bool exposed = declared != source.units.end();
            // A checked argument is divided by this unit before SPICE
            // arithmetic. Match the device scale for direct pass-through.
            string unit = exposed ? declared->second : default_unit(key, source.scale);
            if (exposed) units_used.insert(key);
            // A .param in the body is private unless its import explicitly
            // exports it. Public headers retain all their native defaults.
            auto& list = header || exposed ? def.parameters : def.params;
            list.push_back({identifier(key), scalar(value, unit, at), at});
        }
    }

    void device(Component& def, Cursor& in, const SourceSpan& at, std::map<string,string>& nets,
                std::set<string>& devices) {
        Call call;
        call.name = identifier(in.name());
        call.source = at;
        auto name = lower(call.name);
        if (!devices.insert(name).second) fail("duplicate device " + name, "E_DUPLICATE");
        auto pin = [&](const string& key, View node) {
            bool ground = node == "0";
            auto [ref, fresh] = nets.try_emplace(lower(node),string(node));
            if (fresh && !ground) {
                // Numeric internal nodes are names in a SPICE subcircuit.
                // Preserve spelling (01 and 1 are different nets). Ports
                // still require checked names on the caller boundary.
                bool number = node.find_first_not_of("0123456789") == View::npos;
                def.nets.push_back({number ? string(node) : identifier(node),at});
            }
            call.args.push_back({key, {ground ? K::Literal : K::Name,ref->second,at,{}}, at});
        };
        auto field = [&](const string& key, View value, const string& unit) {
            call.args.push_back({key, scalar(value,unit,at),at});
        };
        char tag = name.front();
        if (tag == 'x') {
            auto list = positional(in);
            if (list.empty()) fail("missing subcircuit name","E_SUBCKT");
            auto found = names.find(lower(list.back()));
            if (found == names.end()) fail("unknown wrapper " + list.back(),"E_SUBCKT");
            call.constructor = found->second;
            const auto& child = result.definitions.at(call.constructor);
            if (list.size() != child.ports.size()+1) fail(call.name + " wrong pin count","E_SUBCKT");
            for (size_t i=0; i<child.ports.size(); ++i) pin(child.ports[i].text,list[i]);
            Fields fields(in);
            for (const auto& [key,value] : fields.items) {
                auto it = std::find_if(child.parameters.begin(),child.parameters.end(),
                                       [&](const Param& p){ return p.name == key; });
                if (it == child.parameters.end()) fail(call.name + " unknown parameter " + key,"E_FIELD");
                field(key,value,it->expr.args.at(0).expr.text);
            }
        } else if (tag == 'n') {
            // Private keys cannot shadow an instance field named "model"
            // or "p1". Bind in descriptor order, including thermal nodes.
            call.constructor = ".osdi";
            int count = input::descriptor_pins(in);
            for (int i=0; i<count; ++i) pin("."+std::to_string(i),in.name());
            call.args.push_back({".model",{K::ModelRef,"."+string(in.name()),at,{}},at});
            Fields fields(in);
            for (const auto& [key,value] : fields.items) field(key,value,"1");
        } else if (tag == 'm' || tag == 'd' || tag == 'q') {
            if (tag == 'm') {
                call.constructor = "MOS";
                for (auto key : {"d","g","s","b"}) pin(key,in.name());
            } else if (tag == 'd') {
                call.constructor = "D";
                for (auto key : {"p","n"}) pin(key,in.name());
            } else {
                call.constructor = "BJT";
                for (auto key : {"c","b","e"}) pin(key,in.name());
                Cursor rest = in;
                auto next = rest.name();
                if (input::bipolar_substrate(rest,[&](const string& model) {
                        return local_cards[def.name].contains(model) || source.library->contains(model);
                    })) {
                    pin("s",next);
                    in = rest;
                }
            }
            // A leading dot is private to the binder and denotes this
            // component library's own cards, including local shadowing.
            call.args.push_back({"model",{K::ModelRef,"." + string(in.name()),at,{}},at});
            auto property = [&](string key, View value) {
                if (key=="delvt0") key = "delvto";
                string unit = default_unit(key,source.scale);
                if (tag=='d') {
                    if (key=="perim") key = "pj";
                    if (key=="area") unit = default_unit("ad",source.scale);
                    if (key=="pj" || key=="lm" || key=="wm" || key=="lp" || key=="wp")
                        unit = source.scale;
                    if (key=="dtemp") unit = "1K";
                }
                field(key,value,unit);
            };
            if ((tag=='d' || tag=='q') && input::positional_area(in)) property("area",in.field_value());
            Fields fields(in);
            for (const auto& [key,value] : fields.items) property(key,value);
        } else {
            static const std::map<char,std::pair<string,string>> parts{
                {'r',{"R","1Ohm"}}, {'c',{"C","1F"}}, {'l',{"L","1H"}},
                {'v',{"V","1V"}}, {'i',{"I","1A"}}, {'e',{"E","1"}}, {'g',{"G","1S"}}
            };
            auto part = parts.find(tag);
            if (part == parts.end()) fail("unsupported SPICE wrapper device " + call.name,"E_COMPONENT");
            call.constructor = part->second.first;
            pin("p",in.name());
            pin("n",in.name());
            if (tag == 'e' || tag == 'g') {
                pin("cp",in.name());
                pin("cn",in.name());
            }
            if ((tag == 'v' || tag == 'i') && in.source_keyword() == "dc") in.word();
            if (tag=='r' || tag=='c') {
                Cursor probe = in;
                auto first = lower(probe.field_value());
                auto matches = [&](const Param& p){ return p.name==first; };
                bool known = !probe.eat('=') && input::is_identifier(first) &&
                    (local_cards[def.name].contains(first) || source.library->contains(first)) &&
                    std::none_of(def.parameters.begin(),def.parameters.end(),matches) &&
                    std::none_of(def.params.begin(),def.params.end(),matches);
                auto tokens = input::passive_tokens(in,tag,known);
                if (!tokens.model.empty())
                    call.args.push_back({"model",{K::ModelRef,"."+string(tokens.model),at,{}},at});
                if (!tokens.value.empty()) field("value",tokens.value,part->second.second);
                Fields fields(in);
                for (auto& [key,value] : fields.items) {
                    if (key==string(1,tag)) field("value",value,part->second.second);
                    else if (key=="tc" || key=="tc1r" || key=="tc1") field("tc1",value,"1[1/K]");
                    else if (key=="tc2" || key=="tc2r") field("tc2",value,"1[1/K^2]");
                    else if (key=="tce") field(key,value,"1[1/K]");
                    else field(key,value,key=="dtemp" ? "1K" : default_unit(key,source.scale));
                }
            } else field("value",in.field_value(),part->second.second);
        }
        def.instances.push_back(std::move(call));
    }

    void index() {
        Component* def = nullptr;
        const auto& lines = source.library->definitions();
        // Read signatures first so X calls can use later definitions.
        for (const auto& line : lines) line.parse([&](Cursor& in) {
            auto keyword = lower(in.word());
            auto at = location(line);
            if (keyword == ".subckt") {
                if (def) fail("nested .subckt declarations are unsupported in checked imports", "E_COMPONENT");
                auto name = identifier(in.name());
                if (intrinsic(name) || !names.emplace(lower(name),name).second)
                    fail("duplicate or reserved wrapper " + name,"E_DUPLICATE");
                def = &result.definitions[name];
                def->name = name;
                def->source = at;
                std::set<string> pins;
                for (auto& key : positional(in)) {
                    if (!pins.insert(lower(key)).second) fail("duplicate pin " + key,"E_DUPLICATE");
                    def->ports.push_back({identifier(key), at});
                }
                parameters(*def,in,at,true);
            } else if (keyword == ".ends") {
                if (!in.empty() && lower(in.name()) != lower(def->name))
                    fail(".ends does not match .subckt " + def->name,"E_SUBCKT");
                def = nullptr;
            } else if (keyword == ".param") parameters(*def,in,at,false);
            else {
                if (keyword==".model") local_cards[def->name].insert(lower(in.name()));
                in.text = {};
            }
        });
        for (auto& [key,_] : source.units)
            if (!units_used.contains(key)) fail(source.source.location() + " no wrapper parameter " + key,"E_FIELD");
        std::map<string,string> nets;
        std::set<string> devices;
        for (const auto& line : lines) line.parse([&](Cursor& in) {
            if (!in.text.starts_with('.')) {
                device(*def,in,location(line),nets,devices);
                return;
            }
            if (lower(in.word()) == ".subckt") {
                def = &result.definitions.at(string(in.name()));
                nets.clear();
                devices.clear();
                for (const auto& n : def->ports) nets.emplace(lower(n.text),n.text);
            }
            in.text = {};
        });
    }
};

// Use the native binary64 value at each operation, retaining guard
// digits for the requested directional derivative in SPICE units.
struct Tangent {
    double x;
    long double dx;
    Tangent(double x = 0, long double dx = 0) : x(x), dx(dx) {}

    Tangent checked() const {
        if (!std::isfinite(x) || !std::isfinite(dx))
            fail("non-finite SPICE derivative", "E_SENSITIVITY");
        return *this;
    }

    Tangent operator-() const { return {-x,-dx}; }
    Tangent operator+(Tangent b) const { return {x+b.x,dx+b.dx}; }
    Tangent operator-(Tangent b) const { return {x-b.x,dx-b.dx}; }
    Tangent operator*(Tangent b) const { return {x*b.x,dx*b.x+x*b.dx}; }
    Tangent operator/(Tangent b) const { return {x/b.x,(dx-(x/b.x)*b.dx)/b.x}; }

    static Tangent builtin(const string& name, const vector<Tangent>& args) {
        // The scalar pass already checked arity and domains. At a tie
        // only the winning arguments need to have the same slope.
        if (name == "ln" || name == "log")
            return Tangent{std::log(args[0].x),args[0].dx/args[0].x}.checked();
        auto winner = args.front();
        for (auto a : args)
            if (name == "min" ? a.x < winner.x : a.x > winner.x) winner = a;
        for (auto a : args)
            if (a.x == winner.x && a.dx != winner.dx)
                fail("unequal slopes at a " + name + " tie", "E_SENSITIVITY");
        return winner.checked();
    }

    Tangent power(Tangent b) const {
        // SPICE ^ and ** both evaluate |x|^b. At x=0 this has a
        // two-sided derivative of zero for b>1, but a cusp at b=1.
        double y = std::pow(std::abs(x), b.x);
        if (!x) {
            if (b.x <= 1)
                fail("power at zero has no supported derivative", "E_SENSITIVITY");
            return {y,0};
        }
        if (!std::isnormal(y)) fail("power underflow", "E_SENSITIVITY");
        return Tangent{y, y * (b.x * dx / x + std::log(std::abs(x)) * b.dx)}.checked();
    }
};

struct Direction {
    const ModelLibrary& library;
    const ScalarLookup& lookup;
    const std::map<string,long double>& active;

    Tangent operator()(const string& name) const {
        auto key = lower(name);
        auto it = active.find(key);
        return {lookup(key),it == active.end() ? 0 : it->second};
    }

    void require_builtin(const string& name) const {
        if ((name != "min" && name != "max" && name != "ln" && name != "log") ||
            library.defines_function(name))
            fail("unsupported SPICE derivative for function " + name, "E_SENSITIVITY");
    }
};

} // namespace

long double spice_derivative(const Expr& e, const ModelLibrary& library, const ScalarLookup& lookup,
                             const std::map<string,long double>& active) try {
    // The library has already validated the full expression. Reuse only
    // its scalar grammar so no unsupported call or branch is differentiated.
    input::Functions empty;
    input::FunctionScope scope{empty, {}};
    input::ParameterArithmetic::Evaluation eval{false, 0};
    input::ParameterArithmetic parser{{e.text}, scope, eval};
    auto result = parser.sum(0, Direction{library,lookup,active});
    parser.in.finish();
    return result.checked().dx;
} catch (const Error& ex) {
    if (ex.code != "E_SENSITIVITY")
        throw Error("E_SENSITIVITY", "SPICE derivatives support +, -, *, /, ^, **, min, max, ln and log");
    throw;
}

void index_wrappers(ModelImport& item) {
    auto cells = std::make_shared<ComponentLibrary>();
    Wrappers{item,*cells,{}, {}}.index();
    item.cells = std::move(cells);
}

} // namespace mirch::mi
