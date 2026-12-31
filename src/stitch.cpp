#include "stitch.hpp"

namespace mirch::input {
namespace {
[[noreturn]] void reject(const string& message) { fail(message,"E_STITCH"); }

string atom(Cursor& in) {
    auto key=string(in.name());
    if (key.find('.')!=string::npos || key=="0") reject("invalid terminal name "+key);
    return key;
}
} // namespace

// .stitch Xroute wires net p1=port p2=Xtop.Xrx.D(inv)
// One row per original net. The first binding retains its name for
// existing measurements. Every other binding acquires a private node.
Stitch::Stitch(const vector<Line>& lines,const std::unordered_set<string>& roots,
               const std::unordered_set<string>& globals) {
    std::unordered_set<string> terminals;
    for (const auto& line:lines) line.parse([&](Cursor& in) {
        in.name();
        string instance=atom(in), key=lower(instance), model=atom(in);
        if (key.front()!='x' || key.size()==1) reject("expected a named X instance");
        if (roots.contains(key)) reject(instance+" already exists in this circuit");
        auto [it,fresh]=calls.try_emplace(key,bundles.size());
        if (fresh) bundles.push_back({line,instance,model,{}});
        auto& bundle=bundles[it->second];
        if (lower(bundle.model)!=lower(model)) reject("inconsistent .subckt for "+instance);

        auto net=string(in.name()), logical=lower(net);
        if (logical=="0" || globals.contains(logical))
            reject("cannot split ground or global node "+net);
        auto [entry,added]=original.emplace(logical,false);
        if (!added) reject("repeated logical net "+net);
        bool first=true, attached=false;
        while (!in.empty()) {
            string pin=atom(in), node=bundle.instance+"."+pin;
            if (!bundle.pins.emplace(lower(pin),node).second)
                reject("repeated wire terminal "+node);
            auto& use=used[lower(node)];
            if (first) anchor.emplace(lower(node),net);
            in.require('=');
            auto target=string(in.name());
            if (lower(target)=="port") {
                if (!first) reject("a testbench port must be the first terminal on "+net);
                if (logical.find('.')!=string::npos)
                    reject("a testbench port needs a top-level node, got "+net);
                entry->second=true;
                use.cell=true;
            } else {
                if (!terminals.insert(lower(target)).second) reject("repeated terminal "+target);
                auto dot=target.rfind('.');
                if (!dot || dot==string::npos || dot+1==target.size())
                    reject("expected Xinstance.formal, got "+target);
                auto path=lower(target.substr(0,dot+1));
                auto port=target.substr(dot+1);
                string cell;
                if (in.eat('(')) {
                    cell=atom(in);
                    in.require(')');
                }
                targets[path].push_back({line,port,net,node,cell});
                attached=true;
            }
            first=false;
        }
        if (!attached) reject(net+" needs at least one named cell terminal");
    });
    // A target must belong to the host, even if a later .stitch adds
    // a bundle with child instances that happen to match that path.
    for (const auto& [path,pins]:targets)
        if (calls.contains(path.substr(0,path.find('.'))))
            reject(pins.front().line.origin()+" cannot target a generated wire instance "+path);
}

vector<Line> Stitch::instances(std::deque<string>& generated) const {
    vector<Line> lines;
    for (const auto& b:bundles) {
        // Use the same X call lookup, nesting and expansion limits.
        // connect() installs the actuals by formal name before any
        // device in the extracted subcircuit is bound.
        string call=b.instance;
        for (size_t j=0; j<b.pins.size(); ++j) call+=" 0";
        auto line=b.line;
        line.text=generated.emplace_back(call+" "+b.model);
        lines.push_back(line);
    }
    return lines;
}

void Stitch::connect(View path,View cell,const Map<size_t>& ports,vector<string>& nets) {
    auto key=lower(path);
    if (auto call=calls.find(key.substr(0,key.size()-1)); call!=calls.end()) {
        auto& b=bundles[call->second];
        for (auto& [port,index]:ports) {
            auto it=b.pins.find(port);
            if (it==b.pins.end()) reject(b.instance+" has no binding for "+port);
            nets[index]=it->second;
        }
        return;
    }
    auto edits=targets.find(key);
    if (edits==targets.end()) return;
    for (auto& t:edits->second) {
        auto id=string(path)+t.formal;
        auto origin=t.line.origin()+" "+id;
        if (!t.cell.empty() && lower(t.cell)!=cell)
            reject(origin+" expected cell "+t.cell+", got "+string(cell));
        auto p=ports.find(lower(t.formal));
        if (p==ports.end()) reject(origin+" is absent from .subckt "+string(cell));
        auto& actual=nets[p->second];
        if (used.contains(lower(actual)))
            reject(origin+" is already split at an enclosing terminal ("+actual+")");
        if (lower(actual)!=lower(t.expected))
            reject(origin+" expected net "+t.expected+", got "+actual);
        actual=t.replacement;
        t.found=true;
    }
}

// Keep a private marker even for the first (anchored) terminal until
// expansion reaches a physical pin. This distinguishes an intended use
// inside the connected cell from an unlisted load on the old ideal net.
string Stitch::terminal(string node,View path) {
    auto key=lower(node);
    if (auto found=used.find(key); found!=used.end()) {
        if (lower(path.substr(0,path.find('.')))==key.substr(0,key.find('.')))
            found->second.wire=true;
        else found->second.cell=true;
        if (auto it=anchor.find(key); it!=anchor.end()) return it->second;
    } else if (auto it=original.find(key); it!=original.end() && !(path.empty() && it->second)) {
        reject("unlisted connection to stitched net "+node+
               ". Include this terminal or correct the logical net mapping");
    }
    return node;
}

void Stitch::finish() const {
    for (const auto& [path,pins]:targets)
        for (const auto& t:pins)
            if (!t.found) reject(t.line.origin()+" missing target "+path+t.formal);
    for (const auto& [name,seen]:used)
        if (!seen.wire || !seen.cell)
            reject("stitched terminal "+name+" is unused inside the "+
                   (seen.wire ? "cell" : "wire")+" definition");
}
} // namespace mirch::input
