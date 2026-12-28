#include "mi_spice.hpp"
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

string terminal_unit(const string& key, const string& scale) {
    if (key == "w" || key == "l" || key == "pd" || key == "ps" ||
        key == "sa" || key == "sb" || key == "sd" || key == "sc") return scale;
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

    void parameters(Component& def, Cursor& in, const SourceSpan& at, bool header) {
        Fields fields(in);
        if (!header && fields.items.empty()) fail("empty .param", "E_PARAM");
        for (const auto& [key, value] : fields.items) {
            auto declared = source.units.find(key);
            bool exposed = declared != source.units.end();
            string unit = key == "total" || key == "width" || key == "length"
                        ? "1m" : terminal_unit(key, "1m");
            if (exposed) {
                units_used.insert(key);
                unit = declared->second;
            }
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
            if (fresh && !ground) def.nets.push_back({identifier(node),at});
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
            }
            // A leading dot is private to the binder and denotes this
            // component library's own cards, including local shadowing.
            call.args.push_back({"model",{K::ModelRef,"." + string(in.name()),at,{}},at});
            Fields fields(in);
            for (const auto& [key,value] : fields.items)
                field(key == "delvt0" ? "delvto" : key,value,terminal_unit(key,source.scale));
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
            field("value",in.field_value(),part->second.second);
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
            else in.text = {};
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

} // namespace

void index_wrappers(ModelImport& item) {
    auto cells = std::make_shared<ComponentLibrary>();
    Wrappers{item,*cells,{}, {}}.index();
    item.cells = std::move(cells);
}

double spice_value(const Expr& expr, const ScalarLookup& lookup) {
    static const input::Functions builtins_only;
    input::FunctionScope scope{builtins_only, [&](View token, int) {
        return lookup(lower(token.substr(1,token.size()-2)));
    }};
    return input::expression(expr.text, scope, false, 0);
}

} // namespace mirch::mi
