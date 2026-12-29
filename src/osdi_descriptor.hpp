// Included inside mirch in osdi.cpp, after the OSDI ABI and loader.
// One private evaluator per N instance. No MOS pin assumptions, global
// node numbers or voltage-only cache keys may cross this boundary.
struct OsdiInstance {
    const OsdiDescriptor& api;
    Block model, instance;
    double temperature;
    vector<string> potentials, flows;
    Vec bias, current, charge, prev_state, next_state;
    vector<int> rows;
    uint32_t* map = nullptr;
    struct Entry { uint32_t row, col; };
    vector<Entry> pattern;
    Vec g, c;

    template<class T>
    T* field(uint32_t offset, unsigned count = 1) {
        if (offset > api.instance_size || offset % alignof(T) ||
            count > (api.instance_size - offset) / sizeof(T))
            fail("Invalid OSDI instance layout");
        return reinterpret_cast<T*>(static_cast<char*>(instance.get()) + offset);
    }

    OsdiInstance(const Device& d, double temp)
        : api(*resolve(d.model).desc), model(resolve(d.model).setup(d.model,0)),
          instance(allocate(api.instance_size)), temperature(temp),
          prev_state(api.num_states), next_state(api.num_states),
          g(api.num_jacobian_entries), c(api.num_jacobian_entries) {
        const auto& module = resolve(d.model);
        if (d.osdi_binding->pins.size() != api.num_terminals)
            fail(string(api.name) + " expects " + std::to_string(api.num_terminals) +
                 " terminals, got " + std::to_string(d.osdi_binding->pins.size()));
        if (api.bound_step_offset != UINT32_MAX)
            fail(string(api.name) + " requires unsupported $bound_step control");
        if (*d.model.osdi_module == "psp103va" || *d.model.osdi_module == "pspnqs103va")
            for (auto& [name,value] : *d.model.osdi_params)
                if (name == "default_dta") module.set(model.get(),instance.get(),"dta",value);
        module.check_aliases(d.osdi_binding->parameters);
        for (const auto& [name,value] : d.osdi_binding->parameters)
            module.set(model.get(),instance.get(),name,value);
        Diagnostic log{d.name.c_str()};
        auto sim = parameters();
        OsdiInitInfo result{};
        api.setup_instance(&log,instance.get(),model.get(),temp+273.15,
                           api.num_terminals,&sim,&result);
        module.check(log,result);
        connect();
    }

    void connect() {
        // Zero denotes ground. A representative is either a terminal,
        // the first surviving private node, or ground.
        vector<uint32_t> parent(api.num_nodes+1);
        std::iota(parent.begin(),parent.end(),0);
        auto root = [&](uint32_t j) {
            if (j == UINT32_MAX) return 0u;
            if (j >= api.num_nodes) fail("Invalid OSDI collapse node");
            ++j;
            while (parent[j] != j) {
                parent[j] = parent[parent[j]];
                j = parent[j];
            }
            return j;
        };
        if (api.num_collapsible) {
            auto* flags = field<bool>(api.collapsed_offset,api.num_collapsible);
            for (uint32_t i = 0; i < api.num_collapsible; ++i) if (flags[i]) {
                auto [a,b] = api.collapsible[i];
                auto p = root(a), q = root(b);
                if (p == q) continue;
                if (std::max(p,q) <= api.num_terminals)
                    fail("OSDI shorted distinct external terminals");
                parent[std::max(p,q)] = std::min(p,q);
            }
        }
        map = field<uint32_t>(api.node_mapping_offset,api.num_nodes);
        unsigned size = api.num_terminals + 1;
        for (uint32_t j = 0; j < api.num_terminals; ++j) map[j] = j+1;
        for (bool flow : {false,true}) {
            for (uint32_t j = api.num_terminals; j < api.num_nodes; ++j) {
                if (root(j) != j+1 || api.nodes[j].is_flow != flow) continue;
                (flow ? flows : potentials).emplace_back(api.nodes[j].name);
                map[j] = size++;
            }
        }
        for (uint32_t j = 0; j < api.num_nodes; ++j) {
            auto r = root(j);
            map[j] = r ? map[r-1] : 0;
        }
        bias.resize(size);
        current.resize(size);
        charge.resize(size);
        rows.resize(size,-1);
        if (api.num_states) {
            auto* ids = field<uint32_t>(api.state_idx_off,api.num_states);
            std::iota(ids,ids+api.num_states,0);
        }
        if (g.empty()) return;
        auto** pointers = field<double*>(api.jacobian_ptr_resist_offset,g.size());
        // Publish stable addresses. Multiple entries may now project
        // to the same global row and column after collapse or pin ties.
        for (unsigned j = 0; j < g.size(); ++j) {
            const auto& entry = api.jacobian_entries[j];
            auto [a,b] = entry.nodes;
            if (a >= api.num_nodes || b >= api.num_nodes) fail("Invalid OSDI Jacobian index");
            pattern.push_back({map[a],map[b]});
            pointers[j] = &g[j];
            if (entry.react_ptr_off != UINT32_MAX)
                *field<double*>(entry.react_ptr_off) = &c[j];
        }
    }

    void evaluate(const Device& d, const Vec& x, double time, uint32_t flags) {
        size_t k = 1;
        for (int p : d.osdi_binding->pins) rows[k++] = p;
        for (int j = 0; j < d.osdi_count; ++j) rows[k++] = d.osdi_start+j;
        for (int p : d.osdi_binding->flows) rows[k++] = p;
        for (size_t j = 1; j < rows.size(); ++j) bias[j] = checked(d,get(x,rows[j]));
        // OpenVAF uses the state slots for voltage limiting. With ENABLE_LIM
        // clear the actual iterate must be evaluated, even after a rejected
        // step. Physical storage enters the integrator via Q and dQ/dx.
        OsdiSimInfo info{parameters(),time,bias.data(),prev_state.data(),next_state.data(),flags};
        Diagnostic log{d.name.c_str()};
        if (api.eval(&log,instance.get(),model.get(),&info) || log.failed)
            throw Error("E_DEVICE", d.origin + " " + d.name + " OSDI evaluation failed");
    }
};

vector<string> osdi_terminals(const Device& d) {
    const auto& api = *resolve(d.model).desc;
    vector<string> names;
    for (uint32_t j = 0; j < api.num_terminals; ++j) names.emplace_back(api.nodes[j].name);
    return names;
}

vector<int> osdi_thermal_rows(const Device& d) {
    vector<int> rows;
    const auto& m = *d.osdi_binding->instance;
    for (unsigned j=0; j<m.api.num_nodes; ++j) {
        const auto& n = m.api.nodes[j];
        auto r = m.map[j];
        if (!n.units || std::strcmp(n.units,"K") || !r) continue;
        if (r <= m.api.num_terminals) {
            if (int k = d.osdi_binding->pins[r-1]; k >= 0) rows.push_back(k);
        } else if (r <= m.api.num_terminals + m.potentials.size())
            rows.push_back(d.osdi_start + int(r-m.api.num_terminals-1));
    }
    return rows;
}

bool osdi_real_parameter(const Device& d, const string& name) {
    const auto& module = resolve(d.model);
    return (module.desc->param_opvar[module.ids.at(name)].flags & PARA_TY_MASK) == PARA_TY_REAL;
}

void stamp_descriptor(const Device& d, const Vec& x, DeviceOutput& s, Vec* currents,
                      double time, Analysis analysis) {
    if (!d.osdi_binding || !d.osdi_binding->instance) fail(d.name + " missing OSDI setup");
    auto& m = *d.osdi_binding->instance;
    auto& api = m.api;
    uint32_t flags = analysis == Analysis::AC ? ANALYSIS_AC :
                     analysis == Analysis::Op || analysis == Analysis::DC || analysis == Analysis::TF ? ANALYSIS_DC | ANALYSIS_STATIC : ANALYSIS_TRAN;
    m.evaluate(d,x,time,flags | CALC_RESIST_RESIDUAL | CALC_REACT_RESIDUAL |
                        CALC_RESIST_JACOBIAN | CALC_REACT_JACOBIAN);
    for (auto* v : {&m.current,&m.charge,&m.g,&m.c}) std::fill(v->begin(),v->end(),0.);
    api.load_residual_react(m.instance.get(),m.model.get(),m.charge.data());
    api.load_jacobian_react(m.instance.get(),m.model.get(),1.);
    // OpenVAF selects the static initial condition of idt() only
    // when no reactive work is requested. Keep the charge readout
    // above, then obtain F and G for the actual DC equations.
    if (flags & ANALYSIS_STATIC)
        m.evaluate(d,x,0,flags | CALC_RESIST_RESIDUAL | CALC_RESIST_JACOBIAN);
    api.load_residual_resist(m.instance.get(),m.model.get(),m.current.data());
    api.load_jacobian_resist(m.instance.get(),m.model.get());
    for (size_t j = 1; j < m.rows.size(); ++j) {
        int row = m.rows[j];
        auto f = checked(d,m.current[j]), q = checked(d,m.charge[j]);
        if (row < 0) continue;
        s.f[row] += f;
        s.q[row] += q;
        if (currents && j <= api.num_terminals + m.potentials.size()) (*currents)[row] += std::abs(f);
    }
    for (size_t j = 0; j < m.pattern.size(); ++j) {
        auto [i,k] = m.pattern[j];
        int row = m.rows[i], col = m.rows[k];
        if (row < 0 || col < 0) continue;
        s.df.push_back({row,col,checked(d,m.g[j])});
        s.dq.push_back({row,col,checked(d,m.c[j])});
    }
}

static void prepare_descriptor(Circuit& c, Device& d, vector<string>& internal) {
    auto m = std::make_shared<OsdiInstance>(d,c.opt.temp_c);
    auto& binding = d.osdi_binding;
    binding = std::make_shared<OsdiBinding>(*binding);
    if (binding->instance) {
        if (binding->instance->potentials != m->potentials || binding->instance->flows != m->flows)
            fail("OSDI internal topology changed. Rebind the deck.");
    } else {
        d.osdi_count = int(m->potentials.size());
        d.osdi_start = c.nodes + int(internal.size());
        for (auto& name : m->potentials) internal.push_back("@" + d.name + "[" + name + "]");
        for (auto& name : m->flows) {
            binding->flows.push_back(c.size());
            c.names.push_back("@" + d.name + "[" + name + "]");
        }
    }
    binding->instance = std::move(m);
}

static vector<CurrentNoise> descriptor_noise(const Device& d, const Vec& bias) {
    auto m = std::make_shared<OsdiInstance>(d,d.osdi_binding->instance->temperature);
    const auto& api = m->api;
    if (!api.num_noise_src || !api.noise_sources || !api.load_noise)
        throw Error("E_NOISE_MODEL", d.name + " missing OSDI noise sources");
    m->evaluate(d,bias,0,CALC_NOISE | ANALYSIS_NOISE | ANALYSIS_AC);
    vector<CurrentNoise> out;
    auto densities = std::make_shared<Vec>(api.num_noise_src);
    auto last = std::make_shared<double>(0.);
    for (unsigned j = 0; j < api.num_noise_src; ++j) {
        const auto& source = api.noise_sources[j];
        auto [a,b] = source.nodes;
        if (a >= api.num_nodes || (b != UINT32_MAX && b >= api.num_nodes) || !source.name)
            throw Error("E_NOISE_MODEL", d.name + " invalid OSDI noise source descriptor");
        int p = m->rows[m->map[a]], n = b == UINT32_MAX ? -1 : m->rows[m->map[b]];
        if (p == n) continue;
        out.push_back({d.name+"."+source.name+"["+std::to_string(j)+"]",{{p,n}},
            [m,densities,last,j](double hz) {
                if (*last != hz) {
                    std::fill(densities->begin(),densities->end(),NAN);
                    m->api.load_noise(m->instance.get(),m->model.get(),hz,densities->data());
                    *last = hz;
                }
                return (*densities)[j];
            }});
    }
    return out;
}
