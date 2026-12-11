// tests/test_solver.cpp — focused unit tests for the C++ solver API.
// The broader acceptance suite lives in bench/bench.cpp; this file is the
// `make unit` target and uses a tiny assert-style harness (no framework).
#include "pulse_solver.h"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using namespace pulse;

static int failures = 0;
static void expect(bool cond, const std::string& name) {
    std::printf("%s  %s\n", cond ? "PASS" : "FAIL", name.c_str());
    if (!cond) ++failures;
}

int main() {
    // Periodic steady-state sanity: N=4, tau=1 -> round-trip shift s=2 pairs
    // beats (0,2); a single 1000 mV pulse at beat 0 settles to the balanced
    // T-junction steady waveform [500,0,500,0].
    {
        std::vector<int> d = {1000, 0, 0, 0};
        auto y = simulateLoad(1, d);
        expect(y.size() == 4, "simulateLoad returns one period");
        bool ok = std::fabs(y[0] - 500.0) < 1e-9 && std::fabs(y[2] - 500.0) < 1e-9 &&
                  std::fabs(y[1]) < 1e-9 && std::fabs(y[3]) < 1e-9;
        expect(ok, "periodic T-junction response is [500,0,500,0]");
    }

    // The documented tau=1 anchor target has D1 as its exact min-peak drive.
    {
        CompileRequest r;
        r.delay = 1; r.period = 8;
        r.target = {700, 0, 1100, 0, 300, 0, -100, 0};
        r.range_mv = 1000;
        CompileResult c = solve(r);
        expect(c.status == Status::Ok, "anchor target compiles ok");
        expect(c.peak_mv == 1000, "anchor peak 1000");
        expect(c.table == std::vector<int>{1000, 0, 1000, 0, 0, 0, 0, 0},
               "anchor table D1");
        expect(c.max_load_error_mv <= 0.01, "anchor error within tolerance");
    }

    // Structural unreachability of the single-first-beat target at tau=1.
    {
        CompileRequest r;
        r.delay = 1; r.period = 8;
        r.target = {1000, 0, 0, 0, 0, 0, 0, 0};
        r.range_mv = 1'000'000'000;
        expect(solve(r).status == Status::Unreachable,
               "single first beat target unreachable at tau=1,N=8");
    }

    // Range gate without state mutation.
    {
        TableService svc;
        std::vector<int> D1 = {1000, 0, 1000, 0, 0, 0, 0, 0};
        std::vector<int> TA = {700, 0, 1100, 0, 300, 0, -100, 0};
        expect(svc.installActive(1, D1, TA), "install active");
        CompileRequest r;
        r.delay = 1; r.period = 8; r.target = TA; r.range_mv = 100;
        CompileResult c = svc.compile(r);
        expect(c.status == Status::OverRange && c.required_peak_mv == 1000,
               "over-range reports required peak");
        expect(svc.activeTable() == D1, "active table retained");
    }

    // Boundary delays and periods are accepted by validation.
    {
        CompileRequest r;
        r.delay = 32; r.period = 2; r.target = {0, 0}; r.range_mv = 1000;
        expect(solve(r).status != Status::Invalid, "tau=32,N=2 accepted");
        r.delay = 1; r.period = 256; r.target.assign(256, 0);
        expect(solve(r).status == Status::Ok && solve(r).peak_mv == 0,
               "tau=1,N=256 zero target -> zero table");
        r.delay = 0;
        expect(solve(r).status == Status::Invalid, "tau=0 invalid");
        r.delay = 33;
        expect(solve(r).status == Status::Invalid, "tau=33 invalid");
    }

    // Query profile for the documented delay change.
    {
        TableService svc;
        std::vector<int> D1 = {1000, 0, 1000, 0, 0, 0, 0, 0};
        std::vector<int> TA = {700, 0, 1100, 0, 300, 0, -100, 0};
        svc.installActive(1, D1, TA);
        QueryResult q = svc.query(2);
        expect(q.mismatched, "tau=2 query flagged mismatched");
        expect(std::fabs(q.load_mv[0] - 250) < 0.01 &&
               std::fabs(q.load_mv[2] - 750) < 0.01 &&
               std::fabs(q.load_mv[4] - 250) < 0.01 &&
               std::fabs(q.load_mv[6] - 750) < 0.01,
               "tau=2 even load [250,750,250,750]");
    }

    // Live meter-swap transient: lossless limit must be exact wave routing
    // (no artificial attenuation), and the lossy anchors must match.
    {
        std::vector<int> d = {150, 0};
        // sigma = 0 cold start reaches the lossless steady state [150,0].
        double peak = 0.0;
        auto means = simulateSwapTransient(1, 0.0, 16, 60, d,
                                           SwapMode::ColdStart,
                                           nullptr, nullptr, &peak);
        expect(std::fabs(means[means.size() - 2] - 150.0) < 1e-9 &&
                   std::fabs(means.back()) < 1e-9,
               "lossless swap transient settles to [150,0]");
    }
    {
        TableService svc;
        std::vector<int> old_table = {150, 0};
        std::vector<int> cand = {100, 0};
        std::vector<int> target = {100, 0};
        svc.installActive(1, old_table, old_table);

        // Cold start 40 cycles is accepted with the published anchor numbers.
        SwapRequest r;
        r.delay = 1; r.leakage = 0.25; r.cells_per_beat = 16;
        r.mode = SwapMode::ColdStart; r.cycles = 40;
        r.table = cand; r.target = target;
        r.peak_limit_mv = 100.0; r.error_limit_mv = 9.0;
        SwapResult ok = svc.swapTable(r);
        expect(ok.status == Status::Ok && ok.applied, "cold swap applies");
        expect(std::fabs(ok.final_load_mv[0] - 91.515744) <= 0.08,
               "cold swap M=16 first beat anchor");
        expect(std::fabs(ok.beat_peak_mv - 98.604) <= 0.1,
               "cold swap beat peak 98.604 +/- 0.1");

        // Reinstall the old table for the rejection checks.
        svc.installActive(1, old_table, old_table);
        r.mode = SwapMode::ColdStart; r.cycles = 1;
        SwapResult short_run = svc.swapTable(r);
        expect(short_run.status == Status::OutOfTolerance &&
                   !short_run.applied,
               "1-cycle cold swap out of tolerance, retained");
        expect(svc.activeTable() == old_table, "rejected swap keeps old table");

        svc.installActive(1, old_table, old_table);
        r.mode = SwapMode::DirectCut; r.cycles = 40;
        SwapResult hot = svc.swapTable(r);
        expect(hot.status == Status::OverVoltage && !hot.applied,
               "direct-cut swap over voltage, retained");
        expect(svc.activeTable() == old_table,
               "over-voltage swap keeps old table");
    }

    std::printf("\nunit failures=%d\n", failures);
    return failures ? 1 : 0;
}
