#include "error.hpp"
#include "linear.hpp"
#include "wide_float.hpp"
#include <algorithm>

#include <cmath>
#include <iostream>
#include <numeric>
#include <random>

using namespace mirch;

namespace {
void check(bool ok, const string& message) {
    if (!ok) throw std::runtime_error(message);
}

void compare(const Vec& got, const Vec& expected) {
    for (size_t i = 0; i < expected.size(); ++i) {
        double eps = 2e-11 * std::max(1e-12, std::abs(expected[i]));
        if (!(std::abs(got[i] - expected[i]) <= eps))
            throw std::runtime_error("unknown " + std::to_string(i) + " expected "
                                     + std::to_string(expected[i]) + ", got " + std::to_string(got[i]));
    }
}

void solve(Linear& solver, Stats& stats, const Entries& a, Vec b, Vec want) {
    // Pad manufactured examples to force the sparse path without changing
    // the equations in the active block.
    want.resize(b.size());
    solver.solve(a, b, stats);
    compare(b, want);
    check(stats.worst_backward_error <= 1e-10, "accepted excessive backward error");
}

void fail(Linear& solver, Stats& stats, const Entries& a, Vec b, const string& code) {
    Vec saved = b;
    try {
        solver.solve(a, b, stats);
    } catch (const Error& e) {
        check(e.code == code, string(e.what()) + ", expected " + code);
        check(b == saved, "failed solve leaked state into RHS");
        return;
    }
    throw std::runtime_error("expected " + code);
}

void pad(Entries& a, int from, int n) {
    for (int k = from; k < n; ++k) a.push_back({k,k,1});
}

void prescribed_tail(int n) {
    // Two fixed inputs, a saturated output slope, and an active load.
    // Reusing the pattern must respect a changed pivot and a cancellation.
    Entries a{{0,0,1},{1,1,1},{2,0,1e-22},{2,1,-2e-22},{2,2,1},{3,2,1e22},{3,3,1}};
    pad(a,4,n);
    Linear solver;
    Stats stats;
    Vec b(n);
    b[0] = b[1] = 1;
    solve(solver,stats,a,b,{1,1,1e-22,-1});
    a[4].value = -2;
    solve(solver,stats,a,b,{1,1,-5e-23,.5});
    a[4].value = 1;
    a[2].value = 2e-22;
    solve(solver,stats,a,b,{1,1,0,0});
}

void pivots(int n) {
    Entries a{{0,0,2},{1,0,1},{0,1,1},{1,1,1}};
    pad(a, 2, n);
    Linear solver;
    Stats stats;
    Vec b(n);
    b[0] = 1;
    solve(solver, stats, a, b, {1,-1});
    auto before = stats.factors;
    b[0] = 2;
    solve(solver, stats, a, b, {2,-2});
    check(stats.factors == before, "unchanged matrix refactored");
    a[0].value = 0; // old pivot disappears, storage stays unchanged
    solve(solver, stats, a, b, {-2,2});
    a[0].value = 1;
    fail(solver, stats, a, b, "E_SINGULAR");
    a[0].value = 2;
    solve(solver, stats, a, b, {2,-2});
    a[0].value = infinity;
    fail(solver, stats, a, b, "E_NONFINITE");
    a[0].value = 2;
    a[0].row = -1;
    fail(solver, stats, a, b, "E_INDEX");
    a[0].row = 0;
    solve(solver, stats, a, b, {2,-2});

    // Warm an unchanged pivot pattern. In the final update the pivot
    // survives a check against its original diagonal alone. Its full
    // cancellation history must still force a fresh factor and failure.
    // The spare dense block steers the sparse case through cached offsets.
    if (n == 80)
        for (int i = 2; i < 22; ++i)
            for (int j = 2; j < 22; ++j)
                if (i != j) a.push_back({i,j,0});
    a[0].value = 1;
    a[3].value = 2;
    solve(solver, stats, a, b, {4,-2});
    a[3].value = 3;
    solve(solver, stats, a, b, {3,-1});
    a[3].value = 1 + 6*std::numeric_limits<double>::epsilon();
    fail(solver, stats, a, b, "E_SINGULAR");
}

void scaled_pivots(int n) {
    // Raw partial pivoting subtracts S/2 from both remaining rows,
    // erasing the sign change that determines x2.
    constexpr double u = 0x1p-52;
    double scale = 1e16;
    Entries a{{0,0,2},{0,1,scale},{0,2,scale},{1,0,1},{1,1,1},{1,2,-1},
              {2,0,1},{2,1,1},{2,2,1}};
    pad(a,3,n);
    Linear solver;
    Stats stats;
    auto run = [&](bool repeat) {
        Vec b(n);
        b[0] = 4;
        b[1] = 1;
        b[2] = 1 + u;
        if (repeat) solver.resolve(b,stats);
        else solver.solve(a,b,stats);
        // Subtract rows 1 and 2 to get 2*x2. Subtract twice row 2
        // from row 0 to get (S-2)*(x1+x2). Check both small terms.
        double sum = (2 - 2*u)/(scale-2);
        check(std::abs(b[0]-1) < 1e-14 && std::abs(b[1]/(sum-u/2)-1) < 1e-14 &&
              std::abs(b[2]/(u/2)-1) < 1e-14 && stats.worst_backward_error < 1e-14,
              "lost the small difference between two rows");
    };
    run(false);
    auto before = stats.factors;
    run(true);
    check(stats.factors == before, "rebuilt scaled pivots for an unchanged matrix");
    a[1].value = a[2].value = scale = 1e18;
    run(false);
    a[5].value = 1;
    fail(solver,stats,a,Vec(n),"E_SINGULAR");
    a[5].value = -1;
    run(false);
}

void tied_contacts() {
    // A common bus and 16 pairs of coupled loads. Each branch current
    // stamps +1000 at the bus first, then -1000 at its private contact.
    // Eliminating the bus row first links every other branch to this one.
    constexpr int branches = 32, n = 2*branches+1;
    Entries a{{0,0,1}};
    for (int k = 0; k < branches; ++k) {
        int i = 1+k, u = 1+branches+k;
        a.insert(a.end(), {{0,i,1000},{u,i,-1000},{i,i,1},{i,0,-1},{i,u,1},
                           {u,u,2},{u,1+branches+(k^1),-1}});
    }
    Linear solver;
    Stats stats;
    Vec want(n);
    std::iota(want.begin(),want.end(),1.);
    for (double r : {1.,2.,1.}) {
        a[3].value = r;
        Vec b(n);
        for (auto e : a) b[e.row] += e.value*want[e.col];
        auto before = stats.factor_columns;
        solve(solver,stats,a,b,want);
        if (before) check(stats.factor_columns <= before+4,
                          "contact edit touched " + std::to_string(stats.factor_columns-before) +
                          " factor columns, expected at most four");
    }

    // In column 1 the shorter row reaches 1 by subtracting 2^51 from
    // 2^51+1. It would fail the pivot guard. Row 1 starts at 1 exactly.
    // Stored zeros put column 2 last and make row 1 longer than row 2.
    Entries tied{{0,0,2},{1,1,1},{0,1,0x1p52},{1,2,1},{1,3,0},
                 {2,0,1},{2,1,0x1p51+1}};
    pad(tied,3,17);
    for (int i = 3; i <= 6; ++i) tied.push_back({i,2,0});
    Vec b(17);
    b[0] = 2;
    b[2] = 1;
    solve(solver,stats,tied,b,{1});
    std::swap(tied[1],tied[2]);
    solve(solver,stats,tied,b,{1});

    // Column 0 ties at 1. The shorter row leaves a peak of 2 for
    // column 1, just inside the cancellation guard. The first row
    // leaves 2.5. Retry with that order, then challenge both orders.
    constexpr double q = 0x1p51;
    Entries later{{0,0,1},{0,1,q},{0,2,0},{0,3,0},
                  {1,0,1},{1,1,q+1},{1,2,1},
                  {2,0,.5},{2,1,.5*q+2.5},{2,2,0}};
    pad(later,3,17);
    for (int i = 3; i <= 5; ++i) later.insert(later.end(),{{i,1,0},{i,2,0}});
    b[0] = b[1] = 1;
    b[2] = .5;
    auto before = stats.factors;
    solve(solver,stats,later,b,{1});
    check(stats.factors == before+2, "missed tie retry in a later column");
    later[8].value = .5*q;
    fail(solver,stats,later,b,"E_SINGULAR");
}

void shunts(int n) {
    Entries a{{0,0,2},{1,0,-1},{0,1,-1},{1,1,2},{1,1,1},{2,1,-1},{1,2,-1},{2,2,2}};
    pad(a, 3, n);
    Linear solver;
    Stats stats;
    Vec b(n);
    b[1] = 1;
    for (double d : {1.,2.,-1.+0x1p-30,-1.,1.}) {
        a[4].value = d;
        if (d == -1.) fail(solver, stats, a, b, "E_SINGULAR");
        else {
            double v = 1 / (1+d);
            auto before = stats.factor_columns;
            solve(solver, stats, a, b, {0.5*v, v, 0.5*v});
            if (n == 80 && d == 2)
                check(stats.factor_columns == before + 1, "central shunt must touch one pivot");
        }
    }
    auto before = stats.factor_columns;
    a[0].value = 3;
    solve(solver, stats, a, b, {2./13,6./13,3./13});
    if (n == 80) check(stats.factor_columns == before + 2, "end shunt must touch two pivots");
    a[7].value = 3;
    a[4].value = 2;
    solve(solver, stats, a, b, {.1,.3,.1});
    a[0].value = a[7].value = 2;
    a[4].value = 1;
    std::reverse(a.begin(), a.end());
    solve(solver, stats, a, b, {.25,.5,.25});
}

void sources(int n) {
    Linear solver;
    Stats stats;
    // An ideal source pins x[0] to zero. Without preserving this exact
    // constraint, roundoff survives even three refinement iterations.
    Entries pinned{{0,0,2},{0,1,-2},{1,0,-2},{1,1,15},{0,2,1},{2,0,1}};
    pad(pinned, 3, n);
    Vec drive(n);
    drive[1] = 0.3;
    solve(solver, stats, pinned, drive, {0,0.02,0.04});
    // A second branch behind the same source must remain exactly quiet.
    // One nonzero update leaked here leaves relative backward error 1.
    Entries quiet{{0,0,5},{0,1,-2},{1,0,-2},{1,1,4},{0,2,-3},
                  {2,0,-3},{2,2,4},{0,3,1},{3,0,1}};
    pad(quiet, 4, n);
    solve(solver, stats, quiet, drive, {0,0.075,0,0.15});
    if (n == 80) {
        // Stored zeros change the sparse ordering without adding coupling.
        quiet[0].value = 21;
        quiet[1].value = quiet[2].value = -18;
        quiet[3].value = 76;
        for (int j = 1; j < 4; ++j)
            for (int i = 4; i < 12; ++i) quiet.push_back({i,j,0});
        solve(solver, stats, quiet, drive, {0,0.3/76,0,5.4/76});
    }
    for (double g : {0x1p-40, 0x1p30}) {
        Entries a{{0,0,g},{0,1,-g},{1,0,-g},{1,1,g},{0,2,1},{1,3,1},{2,0,1},{3,1,1}};
        pad(a, 4, n);
        for (double d : {0.,0x1p-40,0.}) {
            Vec b(n);
            b[2] = 1;
            b[3] = 1+d;
            solve(solver, stats, a, b, {1,1+d,g*d,-g*d});
        }
    }
    Entries a{{0,0,1},{1,1,0x1p-100},{2,2,0x1p100}};
    pad(a, 3, n);
    solve(solver, stats, a, Vec(n), {});
    a[1].value = 0;
    fail(solver, stats, a, Vec(n), "E_SINGULAR");
}

void quiet_block() {
    // x[0] is grounded by a voltage source. The two-node resistor
    // ladder x[2:4] sees that same source but no drive from x[1].
    // Stored zeros make the sparse ordering expose its roundoff.
    Entries a{{0,0,67},{0,1,-18},{1,0,-18},{1,1,34},{0,2,-49},{2,0,-49},
              {2,2,69},{2,3,-20},{3,2,-20},{3,3,68},{0,4,1},{4,0,1}};
    pad(a,5,80);
    for (int i=5; i<12; ++i)
        for (int j=1; j<5; ++j) a.push_back({i,j,0});
    Linear solver;
    Stats stats;
    for (double drive : {0., 1e-16, 0.}) {
        Vec b(80);
        b[1] = .3;
        b[3] = drive;
        double x1 = .3/34, x2 = 20*drive/4292, x3 = 69*drive/4292;
        solve(solver, stats, a, b, {0,x1,x2,x3,18*x1+49*x2});
    }
}

void remote_scale(int n) {
    // Replace the ideal clamp in quiet_block with a finite resistance.
    // The entire remote ladder now moves. No absolute tolerance can
    // distinguish a wrong zero from the correct 1e-151 V response.
    constexpr double r = 1e-150;
    Entries a{{0,0,67},{0,1,-18},{1,0,-18},{1,1,34},{0,2,-49},{2,0,-49},
              {2,2,69},{2,3,-20},{3,2,-20},{3,3,68},{0,4,1},{4,0,1},{4,4,-r}};
    pad(a,5,n);
    // A connected structural pattern exercises partitioning without
    // injecting any current into the manufactured five-row circuit.
    if (n == 17) {
        // No partition to undo. Degree order now loses the remote
        // correction and recovery needs componentwise pivot weights.
        for (int i=5; i<9; ++i) a.insert(a.end(),{{i,3,0},{i,4,0}});
    } else {
        for (int i=5; i<n; ++i)
            for (int j=1; j<=3; ++j) a.push_back({i,(i+j)%n,0});
    }
    Linear solver;
    Stats stats;
    Vec b(n);
    b[1] = .3;
    solver.solve(a,b,stats);
    auto verify = [&](double drive) {
        // At most 67*r relative error from neglecting the return
        // conductance in the current through the near-ideal clamp.
        double current = 18*drive/34;
        double rail = r*current;
        check(std::abs(b[4]/current-1) < 1e-12 && std::abs(b[0]/rail-1) < 1e-12 &&
              std::abs(b[2]/rail-49.*68/4292) < 1e-12 &&
              std::abs(b[3]/rail-49.*20/4292) < 1e-12 &&
              stats.worst_backward_error <= 1e-10,
              "lost a weak remote voltage during elimination");
    };
    verify(.3);
    auto before = stats.factors;
    b.assign(n,0);
    b[1] = -.15;
    solver.resolve(b,stats);
    verify(-.15);
    check(stats.factors == before,"did not reuse recovered factors");
}

void contact_current() {
    // One kOhm and one Tohm connected by two 1 mOhm contacts. The
    // strong side can lose the entire tiny current in subtraction.
    // Structural zeros mimic disabled devices and exercise partitioning.
    constexpr int n = 128;
    Entries a{{1,1,1e-3},{1,3,-1000},{2,2,1e-12},{2,4,-1000},
              {3,1,1},{3,0,-1},{3,3,1},{4,2,1},{4,0,-1},{4,4,1},
              {0,3,1000},{0,4,1000}};
    for (int i=5; i<12; ++i) a.push_back({0,i,0});
    for (int i=5; i<n; ++i)
        for (int j=0; j<4; ++j)
            a.push_back({i,5+(i-5+j)%(n-5),j == 0 ? 1. : 0.});
    Linear solver;
    Stats stats;
    for (double bias : {.7,.2,-.7}) {
        Vec b(n);
        b[1] = bias*1e-3;
        auto before = stats.solves;
        solver.solve(a,b,stats);
        double drop = bias/(1e3+1e12+.002)/1000;
        check(std::abs(b[3]/drop+1) < 1e-13 && std::abs(b[4]/drop-1) < 1e-13 &&
              stats.worst_backward_error < 1e-13, "lost a small contact drop");
        check(stats.solves == before+1, "local contact error triggered a full solve");
    }
}

void scaled_gate() {
    // R = |(1+t) - 1| / (|1+t| + 1) is independent of the common
    // scale. Both raw products can round to zero or both can overflow.
    for (double unit : {0x1p-600,1.,0x1p600}) {
        for (double t : {1.9999e-10,2.0001e-10}) {
            auto row = detail::scaled_row(0,0,[&](auto add) {
                add(-unit,unit);
                add(unit,unit);
                add(t*unit,unit);
            });
            double eta = std::abs(row.residual)/row.denominator;
            check(std::abs(eta - t/(2+t)) < 1e-25, "scaled row lost a product");
            check((eta <= 1e-10) == (t < 2e-10), "scale changed the acceptance decision");
        }
    }
}

void voltage_tails() {
    // Exercise the portable DC accumulator even on binary128 hosts.
    using Wide = detail::DoubleDouble;
    Wide node = 48;
    node += 1e-24;
    check(double(node - 48) == 1e-24, "lost a voltage correction at high common mode");
    check(double((1+0x1p-30)*Wide(1-0x1p-30) - 1) == -0x1p-60, "lost a product correction");
    check(std::abs(double(Wide(1)/3*3 - 1)) < 1e-30, "lost a division correction");
}

void prescribed_products(int n) {
    // (1+e)(1-e) = 1-e², even though multiplying in 80 bits gives 1.
    // This tiny remainder drives an otherwise isolated unit shunt.
    constexpr double e = 0x1p-52;
    for (double sign : {1.,-1.}) {
        detail::ProductSum dot{sign};
        dot.product(-(1+e),sign*(1-e));
        check(dot.value() == sign*e*e, "lost the product tail");
        Linear solver;
        Stats stats;
        Entries a{{0,0,1},{1,1,1},{2,0,1+e},{2,1,-1},{2,2,1}};
        pad(a,3,n);
        Vec b(n);
        b[0] = sign*(1-e);
        b[1] = sign;
        solver.solve(a,b,stats);
        check(b[2] == sign*e*e, "prescribed products cancelled to a false zero");
        b.assign(n,0);
        b[0] = -sign*(1-e);
        b[1] = -sign;
        solver.resolve(b,stats);
        check(b[2] == -sign*e*e, "lost a differential on reuse");
    }

    // A two-word accumulator alone loses this third term between
    // opposite products when their low words already occupy 2^-104.
    for (int tiny : {0,1,2}) {
        Linear solver;
        Stats stats;
        Entries a{{0,0,1},{1,1,1},{2,2,1},{3,3,1}};
        Vec b(n);
        int sign = 1;
        for (int j=0; j<3; ++j) {
            a.push_back({3,j,j == tiny ? 1. : 1+e});
            b[j] = j == tiny ? 0x1p-500 : sign*(1-e);
            if (j != tiny) sign = -sign;
        }
        pad(a,4,n);
        solver.solve(a,b,stats);
        check(b[3] == -0x1p-500, "lost a weak drive between opposite products");
    }
}

void isolated_scales(int n) {
    // An ideal source clamps node 0. Two capacitive branches have
    // different currents at the end of a very short time step. Leakage
    // of correction roundoff from row 1 used to swamp the row 2 signal.
    const double g = 1e11;
    Entries a{{0,0,11*g},{0,1,-7*g},{1,0,-7*g},{1,1,8*g},
              {0,2,-4*g},{2,0,-4*g},{2,2,5*g},{0,3,1},{3,0,1}};
    pad(a,4,n);
    // Stored zeros exercise the same ordering in the sparse case.
    if (n >= 12) for (int i=4; i<12; ++i)
        for (int j=1; j<=3; ++j) a.push_back({i,j,0});
    Linear solver;
    Stats stats;
    for (double drive : {1e-28, -1e-28, 0.}) {
        Vec b(n);
        b[1] = .3;
        b[2] = drive;
        solver.solve(a,b,stats);
        check(b[0] == 0 && std::abs(b[1]*8*g-.3) < 1e-10 &&
              std::abs(b[2]*5*g-drive) <= 2e-10*std::abs(drive) &&
              std::abs(b[3]-.3*7/8) < 1e-10 && stats.worst_backward_error <= 1e-10,
              "lost a small contact current behind a clamp");
    }
}

void subnormal(int n) {
    const double quantum = std::numeric_limits<double>::denorm_min();
    Linear solver;
    Stats stats;
    Entries a{{0,0,3}};
    pad(a, 1, n);
    Vec b(n);
    b[0] = 4*quantum;
    b[1] = 1;
    solver.solve(a, b, stats);
    check(b[0] == quantum && b[1] == 1 && stats.underflow_rows == 1,
          "missed rounding of the smallest nonzero solution");
    check(std::abs(stats.worst_backward_error - 1./7) < 1e-15,
          "underflow allowance hid a nonzero backward error");
    // A quarter-quantum residual rounds to zero in binary64. The
    // correction, two quanta, is representable and must be recovered.
    Entries scaled{{0,0,1},{1,0,quantum},{1,1,.125}};
    pad(scaled, 2, n);
    b.assign(n,0);
    b[0] = .25;
    solver.solve(scaled, b, stats);
    check(b[1] == -2 * quantum && stats.underflow_rows == 1,
          "lost a representable subnormal correction");
    // The true current is now u². The closest solution is zero,
    // but the pre-allowance relative error is still one.
    scaled[2].value = 1;
    b.assign(n,0);
    b[0] = quantum;
    solver.solve(scaled,b,stats);
    check(b[1] == 0 && stats.underflow_rows == 2 && stats.worst_backward_error == 1,
          "rounded an entire row to zero before checking its relative error");
    b.assign(n,0);
    b[0] = -1;
    solver.resolve(b,stats);
    check(b[1] == quantum && stats.underflow_rows == 2,
          "reused a scaled residual from a previous right side");
    // This row is exactly satisfied. Its backward-error denominator
    // is twice the largest finite binary64 number.
    b.assign(n,0);
    b[0] = a[0].value = std::numeric_limits<double>::max();
    solver.solve(a,b,stats);
    check(b[0] == 1, "rejected a finite solution on overflow of the row norm");
    // A large coefficient can turn even a subnormal voltage into a
    // significant current. Its unresolved row must never get this waiver.
    a[0].value = 1e300;
    b[0] = 1e-100;
    fail(solver, stats, a, b, "E_BACKWARD");
    check(stats.underflow_rows == 2, "waived a non-negligible KCL residual");
}

void cancellation(int n) {
    // Two opposed transconductances at a node with a tiny shunt. The
    // summed diagonal is exactly 1 in all six input orders.
    Vec b(n);
    b[0] = 1;
    Linear solver;
    Stats stats;
    Vec stamps{-0x1p90, 1, 0x1p90};
    do {
        Entries a;
        for (double value : stamps) a.push_back({0,0,value});
        pad(a, 1, n);
        solve(solver, stats, a, b, {1});
    } while (std::next_permutation(stamps.begin(), stamps.end()));
    check(stats.factors == 1, "equivalent coefficient order changed the matrix");

    // The two intermediate 1 S terms cancel inside the first error
    // word. Losing the 2^-90 shunt leaves 2^-91 S, a nonsingular
    // system giving exactly 3 V with zero reported backward error.
    stamps = {-0x1p90,-1,0x1p-91,0x1p-90,1,0x1p90};
    b[0] = 3*0x1p-91;
    auto before = stats.factors;
    do {
        Entries a;
        for (double value : stamps) a.push_back({0,0,value});
        pad(a,1,n);
        solve(solver,stats,a,b,{1});
    } while (std::next_permutation(stamps.begin(),stamps.end()));
    check(stats.factors == before+1, "nested cancellation depended on stamp order");
}

void manufactured(int n) {
    // Independent exact products with small integer coefficients. Permute
    // rows so pivots visit arbitrary locations, including structural zeros.
    std::mt19937 gen(1234+n);
    vector<int> rows(n);
    std::iota(rows.begin(), rows.end(), 0);
    std::shuffle(rows.begin(), rows.end(), gen);
    Vec want(n);
    Entries a;
    for (int i = 0; i < n; ++i) {
        want[i] = 1 + (i%13);
        a.push_back({rows[i],i,32});
        for (int j = 0; j < 5; ++j)
            a.push_back({rows[i],int(gen()%n),double(int(gen()%5)-2)});
    }
    Linear solver;
    Stats stats;
    for (int repeat = 0; repeat < 100; ++repeat) {
        a[6*(gen()%n)+1+gen()%5].value = double(int(gen()%5)-2);
        Vec b(n);
        for (auto [i,j,v] : a) b[i] += v*want[j];
        solve(solver, stats, a, b, want);
    }
}

void broad_factors() {
    // Keep the structural pattern full, including zeros. In turn, each
    // of four early columns is solely responsible for a cancellation at
    // the final pivot. The zero RHS would pass the residual guard even
    // if we accidentally accepted that unresolved pivot.
    constexpr int n = 48;
    Linear solver;
    Stats stats;
    Entries a;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) a.push_back({i,j,double(i == j)});
    Vec zero(n);
    for (int j = 0; j < 4; ++j) {
        auto& lower = a[(n-1)*n+j].value;
        auto& upper = a[j*n+n-1].value;
        lower = .5;
        upper = 2;
        for (double d : {2.,3.}) {
            a.back().value = d;
            solve(solver,stats,a,zero,zero);
        }
        a.back().value = 1+6*std::numeric_limits<double>::epsilon();
        fail(solver,stats,a,zero,"E_SINGULAR");
        lower = upper = 0;
    }

    // Scramble the row pivots and change the numerical support while
    // reusing the same symbolic columns. Every RHS is an exact product
    // of small integers. A second RHS exercises the same saved factors.
    std::mt19937 gen(243);
    std::shuffle(a.begin(),a.end(),gen);
    for (auto& e : a) {
        e.value = e.row == e.col ? 160 : int(gen()%5)-2;
        e.row = (e.row+7)%n;
    }
    for (int pass = 0; pass < 2; ++pass) {
        if (pass) std::erase_if(a,[](Entry e) { return e.col == 2 && e.row > 24; });
        for (int rep = 0; rep < 12; ++rep) {
            for (int k = 0; k < 12; ++k) {
                auto& e = a[gen()%a.size()];
                if (std::abs(e.value) <= 2) e.value = int(gen()%5)-2;
            }
            for (bool repeat : {false,true}) {
                Vec x(n), b(n);
                for (double& v : x) v = (1+gen()%13)*(gen()%2 ? 1. : -1.);
                for (auto e : a) b[e.row] += e.value*x[e.col];
                if (repeat) solver.resolve(b,stats);
                else solver.solve(a,b,stats);
                compare(b,x);
            }
        }
    }
}

void paired_stamps(int n, bool many = false) {
    // Alternate between separately allocated stage states sharing one
    // coordinate layout. Never cache a pointer to the last state's values.
    System states[2];
    System& first = states[0];
    auto shape = std::make_shared<JacobianLayout>();
    first.layout = shape;
    Vec want(n);
    for (int i = 0; i < n; ++i) {
        want[i] = 1 + i%9;
        first.df.push_back({i,i,16});
        first.dq.push_back({i,i,2});
        first.df.push_back({i,(i+1)%n,-1});
    }
    // The extra case mixes a single conductance with three paired
    // slots in each column. Both stage states share the same plan.
    if (many) for (int i = 0; i < n; ++i) {
        for (int j : {(i+2)%n,(i+3)%n}) {
            first.df.push_back({i,j,-1});
            first.dq.push_back({i,j,.125});
        }
    }
    shape->fixed_df.assign(first.df.size(),0);
    shape->fixed_dq.assign(first.dq.size(),0);
    for (int i = 0; i < n; ++i) {
        shape->fixed_df[2*i] = (i%3 == 0);
        shape->fixed_dq[i] = (i%3 == 1);
    }
    states[1] = first;
    Linear solver;
    Stats stats;
    std::mt19937 rng(n+123);
    for (int run = 0; run < 100; ++run) {
        System& s = states[run%2];
        int i = rng()%n;
        if (!shape->fixed_df[2*i]) s.df[2*i].value = 12+rng()%8;
        if (!shape->fixed_dq[i]) s.dq[i].value = rng()%4;
        s.df[2*i+1].value = double(rng()%5)-2;
        double alpha = (run/6)%4;
        Vec b(n);
        for (auto e : s.df) b[e.row] += e.value*want[e.col];
        for (auto e : s.dq) b[e.row] += alpha*e.value*want[e.col];
        solver.solve(s,alpha,b,stats);
        compare(b,want);
    }
    check(stats.worst_backward_error <= 1e-10, "paired stamp residual failed");
    if (!many) return;
    // Fail after changing an earlier column. The first valid solve must
    // rebuild, then an identical matrix must reuse all its factors.
    Vec b(n,1);
    first.dq[0].value += 1;
    first.df.back().value = infinity;
    try {
        solver.solve(first,2,b,stats);
        check(false, "accepted a nonfinite paired stamp");
    } catch (const Error& e) { check(e.code == "E_NONFINITE", e.what()); }
    first.df.back().value = -1;
    solver.solve(first,2,b,stats);
    auto before = stats.factors;
    Vec repeat(n,1);
    solver.solve(first,2,repeat,stats);
    check(b == repeat && before == stats.factors, "stale flags after failed pair assembly");
}

void compiled_pivots(int n) {
    // A nontrivial row permutation and a scalar update at the very end.
    System sys;
    sys.df = {{0,0,2},{0,1,1},{1,0,1},{1,1,1}};
    for (int i = 2; i < n; ++i)
        sys.df.push_back({i+1 == n ? 2 : i+1,i,2});
    sys.layout = std::make_shared<JacobianLayout>();
    Linear solver;
    Stats stats;
    Vec result(n);
    auto run = [&] {
        result.assign(n,2);
        result[1] = 0;
        solver.solve(sys,1,result,stats);
    };
    run();
    auto before = stats.factor_columns;
    sys.df.back().value = 4;
    run();
    check(result.back() == .5, "late-column update ignored the saved row order");
    if (n <= 16) check(stats.factor_columns == before+1, "lost an unchanged dense prefix");
    sys.df[0].value = 0;
    run();
    check(result[0] == -2 && result[1] == 2, "weak saved pivot survived");
    sys.df[0].value = 1;
    try {
        run();
        check(false, "compiled pivot accepted a singular system");
    } catch (const Error& e) { check(e.code == "E_SINGULAR", e.what()); }
    sys.df[0].value = 2;
    run();
    check(result[0] == 2 && result[1] == -2, "failed compiled pivot poisoned retry");
}

void derivative_plan(int n) {
    Linear solver, reference;
    Stats stats, baseline;
    System s;
    auto bind = [&] {
        auto plan = std::make_shared<JacobianLayout>();
        plan->fixed_df.assign(s.df.size(),1);
        plan->fixed_dq.assign(s.dq.size(),1);
        plan->fixed_df.back() = 0;
        plan->fixed_dq.back() = 0;
        s.layout = plan;
    };
    auto attempt = [&](double alpha) {
        Entries joined = s.df;
        for (auto e : s.dq) joined.push_back({e.row,e.col,alpha*e.value});
        Vec b(n);
        for (int i = 0; i < n; ++i) b[i] = i+1;
        Vec x = b;
        reference.solve(joined,b,baseline);
        solver.solve(s,alpha,x,stats);
        check(x == b, "compiled Jacobian changed the solution");
        auto count = stats.factors;
        for (int i = 0; i < n; ++i) b[i] = n-i;
        x = b;
        reference.solve(joined,b,baseline);
        solver.resolve(x,stats);
        check(x == b && stats.factors == count, "repeated RHS changed matrix");
    };
    // Duplicate, tied and opposed stamps. A variable contribution on
    // the same destination as a fixed one must still be accumulated.
    s.df = {{0,0,0x1p90},{0,0,3},{0,0,-0x1p90}};
    for (int i = 1; i < n; ++i) {
        s.df.push_back({i,i,3});
        s.df.push_back({i,i-1,-1});
        s.df.push_back({i-1,i,-1});
        s.dq.push_back({i,i,.125});
    }
    s.df.push_back({n-1,n-1,0});
    s.dq.push_back({0,0,.25});
    bind();
    for (double alpha : {4.,4.,8.,.25,4.,0.,4.}) {
        attempt(alpha);
        auto count = stats.factors;
        attempt(alpha);
        check(stats.factors == count, "unchanged derivatives refactored");
        s.df.back().value += .125;
        attempt(alpha);
        s.dq.back().value += .25;
        attempt(alpha);
    }
    // A parameter edit can change a fixed coefficient without changing
    // any coordinates. A second edit moves a single stored entry.
    s.df[1].value = 8;
    bind();
    attempt(4);
    s.df.back().row = 0;
    bind();
    attempt(4);
    s.layout.reset();
    attempt(4);
    s.df.back().col = 1;
    attempt(4);
    bind();
    attempt(4);
    Vec b(n,1);
    s.df.back().value = infinity;
    try {
        solver.solve(s,4,b,stats);
        check(false, "accepted nonfinite dynamic contribution");
    } catch (const Error& e) { check(e.code == "E_NONFINITE", e.what()); }
    try {
        solver.resolve(b,stats);
        check(false, "reused a failed assembly");
    } catch (const Error& e) { check(e.code == "E_LINEAR", e.what()); }
    check(b == Vec(n,1), "failed assembly altered RHS");
    s.df.back().value = .125;
    attempt(4);
    s.layout = std::make_shared<JacobianLayout>();
    attempt(4);
    Vec x = b;
    solver.solve(s.df,s.dq,4,x,stats);
    solver.solve(s,4,b,stats);
    check(x == b, "derivative overloads differ");
    auto invalid = std::make_shared<JacobianLayout>();
    invalid->fixed_df.assign(1,1);
    s.layout = invalid;
    try {
        solver.solve(s,4,b,stats);
        check(false, "accepted invalid Jacobian mask");
    } catch (const Error& e) { check(e.code == "E_INDEX", e.what()); }
    bind();
    attempt(4);
}

void islands() {
    // Two RC grids attached only at the forced terminal of an ideal
    // source. The one-way controlled stamps defeat directed dissection.
    constexpr int w = 16, n = 2+2*w*w;
    Entries a{{0,1,1},{1,0,1},{2,0,-2},{2+w*w,0,-1}};
    for (int pass = 0; pass < 2; ++pass) {
        for (int p = 0; p < w*w; ++p) {
            int i = p + 2 + pass*w*w;
            a.push_back({i,i,6});
            if (p%w) a.push_back({i,i-1,-1});
            if (p%w != w-1) a.push_back({i,i+1,-1});
            if (p >= w) a.push_back({i,i-w,-1});
            if (p < w*(w-1)) a.push_back({i,i+w,-1});
        }
    }
    Linear solver;
    Stats stats;
    Vec want(n,1);
    for (double g : {6.,7.,5.}) {
        a[4].value = g;
        Vec b(n);
        for (auto e : a) b[e.row] += e.value;
        auto before = stats.factor_columns;
        solve(solver, stats, a, b, want);
        if (before) check(stats.factor_columns <= before+4,
                          "a port change refactored the passive interior");
    }
    // Move the variable shunt deep inside an island. The compiled plan
    // knows this column even though no explicit source touches the node.
    System sys;
    sys.df = a;
    auto layout = std::make_shared<JacobianLayout>();
    layout->fixed_df.assign(a.size(),1);
    int sensor = 2+w*7+6;
    for (size_t t = 0; t < a.size(); ++t)
        if (a[t].row == sensor && a[t].col == sensor) layout->fixed_df[t] = 0;
    sys.layout = layout;
    for (double g : {8.,10.,7.}) {
        Vec b(n);
        for (auto& e : sys.df) {
            if (e.row == sensor && e.col == sensor) e.value = g;
            b[e.row] += e.value;
        }
        auto before = stats.factor_columns;
        solver.solve(sys,1,b,stats);
        compare(b,want);
        if (g != 8) check(stats.factor_columns == before+1,
                          "an internal shunt refactored the surrounding mesh");
    }
}

// Manufacture all rows of a contacted system, including nonzero drop
// equations. Check every recovered internal unknown, even after changing
// the RHS alone, a contact sign, a private pivot or the layout.
void contact_blocks() {
    constexpr int ports = 32, n = ports*5;
    Linear solver;
    Stats stats;
    System sys;
    sys.layout = std::make_shared<JacobianLayout>();
    for (int k=0; k<ports; ++k) sys.df.push_back({k,k,100});
    for (int k=0; k<ports; ++k) {
        int i = ports+4*k;
        for (int j=0; j<2; ++j) {
            int u = i+j, v = u+2;
            int pin = k == 0 && j == 0 ? -1 : (k+j)%(ports-1);
            int gate = (k+4)%(ports-1);
            sys.df.insert(sys.df.end(),{{u,u,2}, {u,i+1-j,-.25}, {u,v,-256},
                                       {v,u,1}, {v,v,1}, {u,gate,.5}, {gate,u,.25}});
            if (pin >= 0) sys.df.insert(sys.df.end(),{{v,pin,-1}, {pin,v,256}});
            sys.dq.push_back({u,u,.25});
        }
    }
    auto trial = [&](double alpha) {
        auto before = stats.factor_columns;
        for (int again : {0,1}) {
            Vec b(n), want(n);
            for (int i=0; i<n; ++i) want[i] = 1+(i+again)%5;
            for (auto e : sys.df) b[e.row] += e.value*want[e.col];
            for (auto e : sys.dq) b[e.row] += alpha*e.value*want[e.col];
            if (again) solver.resolve(b,stats);
            else solver.solve(sys,alpha,b,stats);
            compare(b,want);
            check(stats.worst_backward_error <= 1e-10, "contact residual");
        }
        return stats.factor_columns-before;
    };
    trial(1);
    check(trial(2) == 3*ports, "contact block was not reduced");
    check(trial(2) == 0, "unchanged contact block refactored");
    sys.df[ports+3].value = -1;
    check(trial(2) >= n, "stale contact incidence");
    trial(3); // persistent mismatch can update full factors
    sys.df[ports+3].value = 1;
    trial(4);
    sys.df[ports].value = -192; // D00 < .5 but the full matrix is invertible
    check(trial(4) >= n, "unsafe private pivot");
    sys.df[ports].value = 2;
    trial(5);
    sys.df[ports-1].value = 0; // isolated final node, even with zero RHS
    Vec b(n);
    try {
        solver.solve(sys,6,b,stats);
        throw std::runtime_error("singular external row accepted");
    } catch (const Error& e) {
        check(e.code == "E_SINGULAR" && b == Vec(n), "failed contact solve leaked state");
    }
    sys.df[ports-1].value = 100;
    trial(6);
    trial(7);
    sys.df.push_back({ports,ports+4,.125}); // two private blocks now coupled
    sys.layout = std::make_shared<JacobianLayout>();
    trial(8);
    trial(9);
}

// A 1 A current enters each pin and leaves through another contact.
// The net external drive is many decades smaller. A lost shunt or drive
// can double the voltage or erase it with a tiny original row residual.
void opposing_contacts(bool tied) {
    constexpr int ports = 32, n = ports*5;
    Linear solver;
    Stats stats;
    System sys;
    sys.layout = std::make_shared<JacobianLayout>();
    for (double h : {1., 1e-16, 1e-20}) {
        sys.df.clear();
        Vec b(n), want(n,1);
        for (int k=0; k<ports; ++k) {
            int i = ports+4*k;
            for (int j=0; j<2; ++j) {
                int u = i+j, v = u+2;
                int pin = tied ? k : (k+j)%ports;
                double g = tied ? 1 : 0;
                sys.df.insert(sys.df.end(),{{u,u,g}, {u,i+1-j,-g}, {u,v,-1024},
                                           {v,u,1}, {v,v,1}, {v,pin,-1}, {pin,v,1024}});
                b[u] = j ? 1 : -1;
                want[v] = b[v] = -b[u]/1024;
            }
            sys.df.push_back({k,k,h});
            if (tied) sys.df.push_back({k,i,h});
            b[k] = tied ? 2*h : h;
        }
        solver.solve(sys,1,b,stats);
        compare(b,want);
    }
}

void boundaries() {
    // Two 64-node chains share a dense bank of external pins. Separating
    // the bank leaves two leaves, each touching exactly 64 or 65 pins.
    for (int pins : {64,65}) {
        int n = 128+pins;
        Entries a;
        Vec want(n);
        for (int i=0; i<n; ++i) {
            a.push_back({i,i,128});
            want[i] = 1+i%5;
        }
        auto link = [&](int i, int j) {
            a.push_back({i,j,-1});
            a.push_back({j,i,-1});
        };
        for (int i=128; i<n; ++i)
            for (int j=128; j<i; ++j) link(i,j);
        for (int i=0; i<128; ++i) {
            if (i%64) link(i,i-1);
            link(i,128+i%64);
            if (pins>64 && i%64 == 0) link(i,n-1);
        }
        Linear solver;
        Stats stats;
        for (double g : {128.,129.}) {
            a[0].value = g;
            Vec b(n);
            for (auto e : a) b[e.row] += e.value*want[e.col];
            solve(solver,stats,a,b,want);
        }
    }
}

void rail(int n) {
    // One shared supply rail, a ladder of shunted nodes, and one ideal
    // voltage source. Bad ordering turns the rail into a dense clique.
    Entries a;
    a.reserve(6*n);
    int v = n+1;
    a.push_back({0,v,1});
    a.push_back({v,0,1});
    Vec b(n+2), want(n+2, 1);
    want[0] = 2;
    want[v] = -n;
    b[v] = 2;
    for (int i = 1; i <= n; ++i) {
        a.push_back({0,0,1});
        a.push_back({0,i,-1});
        a.push_back({i,0,-1});
        a.push_back({i,i,double(2+(i>1)+(i<n))});
        if (i > 1) a.push_back({i,i-1,-1});
        if (i < n) a.push_back({i,i+1,-1});
    }
    Linear solver;
    Stats stats;
    solve(solver, stats, a, b, want);
    a[0].value = 2;
    want[v] *= 0.5;
    solve(solver, stats, a, b, want);
}
} // namespace

int main() try {
    voltage_tails();
    for (int n : {4, 80}) {
        pivots(n);
        scaled_pivots(n);
        shunts(n);
        sources(n);
        cancellation(n);
        subnormal(n);
        isolated_scales(n);
        prescribed_products(n);
        prescribed_tail(n);
    }
    for (int n : {3, 16, 17, 50, 135}) manufactured(n);
    for (int n : {4, 10, 16, 17, 80}) {
        compiled_pivots(n);
        paired_stamps(n);
    }
    for (int n : {4, 80, 300}) derivative_plan(n);
    paired_stamps(80,true);
    scaled_gate();
    tied_contacts();
    broad_factors();
    quiet_block();
    remote_scale(5);
    remote_scale(128);
    remote_scale(17);
    contact_current();
    islands();
    boundaries();
    contact_blocks();
    opposing_contacts(false);
    opposing_contacts(true);
    rail(50000);
} catch (const std::exception& e) {
    std::cerr << "linear: " << e.what() << '\n';
    return 1;
}
