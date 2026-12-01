#include "xd/experiments.hpp"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <iostream>

using namespace xd;

namespace {

template <class F>
void rejects(F f) {
    bool threw = false;
    try {
        f();
    } catch (const std::exception &) {
        threw = true;
    }
    require(threw, "expected rollout rejection");
}

void selective_replacement_and_sharing() {
    // The first two rows can share (x0 ^ x1) ^ x2. The eight-input row already
    // uses its entire depth-3 Kraft budget and must keep x2 separate.
    const BitRows targets{BitMask(7), BitMask(15), BitMask(503)};
    RolloutOptions opt;
    opt.max_depth = 3;
    opt.beam_width = 4;
    opt.branch_width = 4;
    opt.max_rollouts = 8;
    opt.timeout_seconds = 0.0;
    auto res = synthesize_rollout(targets, 9, opt);
    require(res.status == "verified", "selective rollout did not verify");
    const auto &c = res.circuit;
    auto values = c.verify(targets);
    require(depth_profile(c).depth <= 3, "rollout violated hard depth bound");
    const int shared = c.outputs[0];
    require(values.at(shared) == BitMask(7), "unexpected shared form");
    require(std::any_of(c.ops.begin(), c.ops.end(), [&](auto op) {
        return op[0] == c.outputs[1] && (op[1] == shared || op[2] == shared);
    }), "two feasible rows did not share their sum");
}

void aliases_and_wide_forms() {
    auto high = BitMask::unit(135);
    auto sum = high ^ BitMask::unit(1);
    BitRows targets{sum, BitMask(), high, sum, BitMask(2)};
    RolloutOptions opt;
    opt.max_depth = 1;
    opt.beam_width = 4;
    opt.branch_width = 4;
    opt.max_rollouts = 4;
    opt.timeout_seconds = 0.0;
    auto res = synthesize_rollout(targets, 136, opt);
    require(res.status == "verified", "wide rollout failed");
    const auto &c = res.circuit;
    c.verify(targets);
    require(c.cost() == 1 && c.outputs[0] == c.outputs[3],
            "duplicate wide output needs one live gate");
    require(c.outputs[1] == c.zero_node && c.outputs[2] == 135 && c.outputs[4] == 1,
            "zero and input aliases must use wires");

    RolloutOptions empty_opt;
    empty_opt.max_depth = 0;
    empty_opt.max_rollouts = 2;
    empty_opt.timeout_seconds = 0.0;
    auto empty_res = synthesize_rollout({}, 1, empty_opt);
    require(empty_res.status == "verified" && empty_res.circuit.cost() == 0 &&
                empty_res.circuit.outputs.empty() &&
                depth_profile(empty_res.circuit).depth == 0,
            "empty target rollout failed");
}

void infeasible_and_wide_depth_bounds() {
    RolloutOptions infeasible;
    infeasible.max_depth = 1;
    infeasible.max_rollouts = 4;
    auto inf = synthesize_rollout({BitMask(15)}, 4, infeasible);
    require(inf.status == "infeasible_by_lower_bound" && inf.depth_lower_bound == 2,
            "expected infeasible_by_lower_bound");

    for (int d : {40, 60}) {
        RolloutOptions wide;
        wide.max_depth = d;
        wide.beam_width = 2;
        wide.branch_width = 2;
        wide.max_rollouts = 4;
        wide.timeout_seconds = 0.0;
        auto res = synthesize_rollout({BitMask(15), BitMask(7)}, 4, wide);
        require(res.status == "verified", "rollout failed at wide depth");
        res.circuit.verify({BitMask(15), BitMask(7)});
        require(depth_profile(res.circuit).depth <= d, "wide depth rollout exceeded bound");
    }

    rejects([&] {
        RolloutOptions bad;
        bad.max_depth = 61;
        bad.max_rollouts = 1;
        synthesize_rollout({BitMask(1)}, 1, bad);
    });
    rejects([&] {
        RolloutOptions bad;
        bad.max_depth = -1;
        bad.max_rollouts = 1;
        synthesize_rollout({BitMask(1)}, 1, bad);
    });
}

void rewrite_and_determinism() {
    const auto matrix = std::filesystem::path(__FILE__).parent_path().parent_path() /
                        "data/matrices/gf8_10x10_expanded.txt";
    int inputs = 0;
    auto targets = read_matrix(matrix.string(), inputs);
    RolloutOptions plain;
    plain.max_depth = 6;
    plain.beam_width = 4;
    plain.branch_width = 4;
    plain.max_rollouts = 8;
    plain.seed = 7;
    plain.timeout_seconds = 0.0;
    auto r1 = synthesize_rollout(targets, inputs, plain);
    auto r2 = synthesize_rollout(targets, inputs, plain);
    require(r1.status == "verified" && r2.status == "verified",
            "seeded rollout did not verify: " + r1.status + " / " + r2.status);
    require(r1.circuit.json().dump(-1) == r2.circuit.json().dump(-1),
            "seeded rollout must be deterministic");

    auto with_rw = plain;
    with_rw.rewrite_trials = 200;
    auto r3 = synthesize_rollout(targets, inputs, with_rw);
    require(r3.status == "verified" && r3.circuit.cost() <= r1.circuit.cost() &&
                depth_profile(r3.circuit).depth <= 6,
            "rollout post-rewrite regressed cost or depth");
    r3.circuit.verify(targets);
}

void kp4_root_regression() {
    const auto matrix = std::filesystem::path(__FILE__).parent_path().parent_path() /
                        "data/matrices/generated/kp4_300x200.txt";
    int inputs = 0;
    auto targets = read_matrix(matrix.string(), inputs);
    RolloutOptions opt;
    opt.max_depth = 8;
    opt.beam_width = 1;
    opt.branch_width = 1;
    opt.max_rollouts = 1;
    opt.timeout_seconds = 0.0;
    const auto start = std::chrono::steady_clock::now();
    auto res = synthesize_rollout(targets, inputs, opt);
    const auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start);
    std::cout << "KP4 C0 root: " << res.circuit.cost() << " gates, "
              << elapsed.count() << " s\n";
    require(res.status == "verified" && res.rollout_stop == "budget" &&
                res.rollout_attempts == 1 && res.circuit.cost() == 8452 &&
                depth_profile(res.circuit).depth == 8,
            "KP4 root C0 regression");
    res.circuit.verify(targets);
}

} // namespace

int main() {
    selective_replacement_and_sharing();
    aliases_and_wide_forms();
    infeasible_and_wide_depth_bounds();
    rewrite_and_determinism();
    kp4_root_regression();
    std::cout << "rollout_test passed\n";
}
