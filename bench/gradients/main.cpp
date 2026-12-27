#include "gradient_cli.hpp"
#include "centered.hpp"
#include <charconv>
#include <iomanip>
#include <iostream>

int main(int argc, char** argv) {
    using namespace mirch;
    if (argc == 2 && string(argv[1]) == "--help") {
        std::cout << "usage: sensitivity [--feed] [--widths] DECK [NAME=VALUE ...]\n"
                     "       sensitivity --centered WORKERS DECK [NAME=VALUE ...]\n"
                     "See bench/gradients/README.md for supported objectives and SI derivatives.\n";
        return 0;
    }
    bool solving = false;
    try {
        int first = 1, jobs = 0;
        bool directed = false, widths = false;
        while (first<argc) {
            string flag = argv[first];
            if (flag == "--feed") directed = true;
            else if (flag == "--widths") widths = true;
            else if (flag == "--centered" && first+1 < argc) {
                string count = argv[++first];
                auto res = std::from_chars(count.data(),count.data()+count.size(),jobs);
                if (res.ec != std::errc{} || res.ptr != count.data()+count.size() || jobs<1 || jobs>256)
                    throw Error("E_ARGUMENT","Expected 1..256 centered-difference workers.");
            } else break;
            ++first;
        }
        if (jobs && directed)
            throw Error("E_ARGUMENT", "Choose either --centered or --feed.");
        if (argc <= first) throw Error("E_ARGUMENT", "Expected a deck followed by name=value overrides.");
        Overrides set;
        for (int k=first+1;k<argc;++k) {
            string arg = argv[k];
            auto eq = arg.find('=');
            if (eq == string::npos) throw Error("E_ARGUMENT","Expected name=value.");
            set.emplace_back(arg.substr(0,eq),arg.substr(eq+1));
        }
        auto circuit = parse(argv[first],set);
        if (!circuit.cascades.empty())
            throw Error("E_SENSITIVITY","Use explicit components instead of compact cascades.");
        if (widths && std::none_of(circuit.devices.begin(),circuit.devices.end(),[](const Device& d){
                return d.kind == Kind::NMOS || d.kind == Kind::PMOS;
            })) throw Error("E_ARGUMENT","No transistor widths in this deck.");
        solving = true;
        auto gradients = jobs ? benchmark::centered(circuit,jobs,.0002) : sensitivity(circuit,directed);
        return report_gradients(circuit,gradients,"default",false,widths) && std::cout.flush() ? 0 : 1;
    } catch (const Error& e) {
        std::cout << "{\"case\":\"default\",\"solve\":" << std::quoted(solving ? "failed" : "not_run")
                  << ",\"status\":" << std::quoted(solving ? "failed" : "invalid")
                  << ",\"error\":{\"code\":" << std::quoted(e.code) << "}}\n";
        std::cerr << e.code << ' ' << e.what() << '\n';
        return 1;
    } catch (const std::exception& e) {
        std::cerr << "E_INTERNAL " << e.what() << '\n';
        return 1;
    }
}
