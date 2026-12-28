#pragma once

#include "deck_source.hpp"

namespace mirch::input {

// Only recognize the keyword in the control position. A node or voltage
// source named POLY is still legal.
inline bool affine_source(Cursor in) {
    if (in.empty() || View("eEfFgGhH").find(in.text.front()) == View::npos ||
        in.text.find('(') == View::npos) return false;
    for (int i = 0; i < 3; ++i) in.word();
    return !in.empty() && lower(in.word()) == "poly" && in.eat('(');
}

// Express c0 + sum(ci * xi) exactly in the ordinary source basis. Returning
// ordinary elements keeps DC, transient, small signal and branch currents on
// the same equations. Internal names occupy the original non-X device's
// subpath, which cannot be created by an instance or an unqualified node.
template<class Node, class Value, class Emit>
void lower_affine(Cursor in, View scope, Node node, Value value, Emit emit, bool syntax_only = false) {
    string name(in.name());
    char tag = lower(name)[0];
    bool voltage = tag == 'e' || tag == 'g';
    string p = node(in), n = node(in);
    in.word();
    in.require('(');
    View dimension = in.word();
    unsigned count = 0;
    auto [end, ec] = std::from_chars(dimension.data(), dimension.data()+dimension.size(), count);
    if (ec != std::errc{} || end != dimension.data()+dimension.size() || !count || count > 1024)
        fail("POLY needs 1 to 1024 controls", "E_RANGE");
    in.require(')');
    vector<string> inputs;
    for (unsigned i = 0; i < count; ++i) {
        bool pair = in.eat('(');
        string control = voltage ? node(in) : string(in.name());
        if (voltage) {
            in.eat(',');
            control += " " + node(in);
        }
        if (pair) in.require(')');
        inputs.push_back(std::move(control));
    }
    auto coefficient = [&] {
        if (in.empty()) fail("affine POLY requires a constant and one gain per control", "E_POLY");
        return value(in.argument());
    };
    string offset = coefficient();
    vector<string> gains;
    for (unsigned i = 0; i < count; ++i) gains.push_back(coefficient());
    if (!in.empty()) fail("higher-order POLY terms are unsupported", "E_POLY");
    if (syntax_only) return;

    string stem = name + ".";
    string internal = string(scope) + stem;
    string sum = internal + "sum";
    if (!voltage) {
        // Sum the branch currents at an isolated 0 V node. Retain the
        // original output pins so i(F), i(H) and terminal bias include
        // every term. H converts the sum at one ohm.
        emit(name + " " + p + " " + n + " V" + stem + "sense 1");
        emit("V" + stem + "sense " + sum + " 0 0");
        emit("I" + stem + "offset 0 " + sum + " " + offset);
        for (unsigned i = 0; i < count; ++i)
            emit("F" + stem + std::to_string(i) + " 0 " + sum + " " + inputs[i] + " " + gains[i]);
        return;
    }
    // Likewise E and G read the series sum with unit gain.
    emit(name + " " + p + " " + n + " " + sum + " 0 1");
    p = sum;
    for (unsigned i = 0; i < count; ++i) {
        string index = std::to_string(i);
        string next = internal + index;
        emit("E" + stem + index + " " + p + " " + next + " " + inputs[i] + " " + gains[i]);
        p = next;
    }
    emit("V" + stem + "offset " + p + " 0 " + offset);
}

} // namespace mirch::input
