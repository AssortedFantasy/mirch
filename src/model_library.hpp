#pragma once
#include "input_files.hpp"

#include "device.hpp"

namespace mirch {

// A resolved, immutable native model card. The path and line identify the
// definition (including a selected bin), distinct from an instance's source.
// The model owns its data even after its originating library is released.
struct ModelCard {
    Kind kind;
    Model model;
    string path;
    int line;
    string origin; // definition location and include chain
};

// Read only native .param, .model, .bins, .include and .lib declarations. The model
// namespace and parameter environment belong to this snapshot. No circuit,
// analysis, or implicit lookup in other files is introduced by an import.
class ModelLibrary {
    struct Data;
    std::unique_ptr<const Data> data;
public:
    explicit ModelLibrary(const string& path, const string& section = {});
    // Select within a captured tree, without consulting live files.
    ModelLibrary(const ModelLibrary& snapshot, const string& section);
    ~ModelLibrary();
    void visit_sources(const InputVisitor&) const;
    bool unchanged() const; // byte check of every file, including nested includes
    int level(const string& name) const;
    ModelCard resolve(const string& name, double w = 0, double l = 0) const;
};

} // namespace mirch
