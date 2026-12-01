#include "xd/experiments.hpp"

#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

using namespace xd;

namespace {

BitMask mask_of(std::initializer_list<int> bits) {
    BitMask m;
    for (int b : bits) m.toggle(static_cast<std::size_t>(b));
    return m;
}

void test_gf2_cancellation() {
    // base = x0^...^x5 (built at depth 3 in 5 gates, reinforced by 3 suffix rows).
    // Each of the 6 single-drop rows omits a distinct bit of base and adds a fresh bit:
    // monotone sharing (nstart=0) cannot reuse base across all 6 drop rows (22 gates),
    // while GF(2) residual cancellation (nstart=1) reuses base via x_drop cancellation in 20 gates.
    const BitRows targets{
        mask_of({0, 1, 2, 3, 4, 5}),
        mask_of({0, 1, 2, 3, 4, 5, 12}),
        mask_of({0, 1, 2, 3, 4, 5, 13}),
        mask_of({0, 1, 2, 3, 4, 5, 14}),
        mask_of({0, 1, 2, 3, 4, 6}),
        mask_of({0, 1, 2, 3, 5, 7}),
        mask_of({0, 1, 2, 4, 5, 8}),
        mask_of({0, 1, 3, 4, 5, 9}),
        mask_of({0, 2, 3, 4, 5, 10}),
        mask_of({1, 2, 3, 4, 5, 11}),
    };
    DxsetsOptions base_opts;
    base_opts.max_depth = 4;
    base_opts.thresh = 0;
    base_opts.nstart = 0;
    base_opts.policy = "uber";
    base_opts.restarts = 1;
    auto r0 = synthesize_dxsets(targets, 15, base_opts);
    require(r0.status == "verified", "nstart=0 cancellation baseline did not verify");

    DxsetsOptions res_opts = base_opts;
    res_opts.nstart = 1;
    auto r1 = synthesize_dxsets(targets, 15, res_opts);
    require(r1.status == "verified", "cancellation test did not verify");
    r1.best.verify(targets);
    require(depth_profile(r1.best).depth <= 4, "cancellation test exceeded depth 4");
    require(r1.best.cost() <= 20 && r1.best.cost() < r0.best.cost(),
            "cancellation test failed to beat monotone sharing via GF(2) residual");
}

void test_trivial_and_wide_masks() {
    const BitMask high = BitMask::unit(139);
    const BitMask wide_sum = high ^ BitMask::unit(2) ^ BitMask::unit(70);
    const BitRows targets{
        BitMask(),
        BitMask::unit(0),
        high,
        wide_sum,
        wide_sum,
        mask_of({2, 70}),
    };
    DxsetsOptions opts;
    opts.max_depth = 2;
    opts.thresh = 0;
    opts.nstart = 2;
    opts.policy = "uber_shallow";
    opts.restarts = 2;
    auto res = synthesize_dxsets(targets, 140, opts);
    require(res.status == "verified", "wide mask test failed");
    res.best.verify(targets);
    require(depth_profile(res.best).depth <= 2, "wide mask depth exceeded");
    require(res.best.outputs[0] == res.best.zero_node, "zero row must alias zero_node");
    require(res.best.outputs[1] == 0 && res.best.outputs[2] == 139,
            "unit rows must wire directly to inputs");
    require(res.best.outputs[3] == res.best.outputs[4],
            "duplicate wide rows must share the exact same output node");
    require(res.best.cost() == 2, "expected exactly 2 gates for wide_sum and sub-pair");

    // Empty / all-zero / unit-only targets at depth 0.
    const BitRows trivial{BitMask(), BitMask::unit(3)};
    DxsetsOptions d0;
    d0.max_depth = 0;
    auto triv = synthesize_dxsets(trivial, 4, d0);
    require(triv.status == "verified" && triv.best.cost() == 0,
            "depth-0 trivial transform must cost 0 gates");
}

void test_infeasible_depth() {
    const BitRows targets{mask_of({0, 1, 2, 3, 4})}; // weight 5 -> depth lb = 3
    DxsetsOptions opts;
    opts.max_depth = 2;
    auto res = synthesize_dxsets(targets, 5, opts);
    require(res.status == "infeasible_by_lower_bound",
            "expected infeasible_by_lower_bound for depth < ceil(log2 w)");
    require(res.depth_lower_bound == 3, "unexpected depth_lower_bound");
}

void test_policies_and_nstart_on_vandermonde() {
    const auto matrix = std::filesystem::path(__FILE__).parent_path().parent_path() /
                        "data/matrices/vandermonde_8to17_direct.txt";
    int inputs = 0;
    const BitRows targets = read_matrix(matrix.string(), inputs);
    const int depth_limit = std::max(5, depth_lower_bound(targets) + 2);

    for (const std::string &policy : {"uber", "uber_shallow", "bp", "mw_sq"}) {
        for (int nstart : {0, 1, 2, 3}) {
            DxsetsOptions opts;
            opts.max_depth = depth_limit;
            opts.thresh = 0;
            opts.nstart = nstart;
            opts.max_reps = 16;
            opts.policy = policy;
            opts.restarts = 1;
            auto res = synthesize_dxsets(targets, inputs, opts);
            require(res.status == "verified",
                    "vandermonde failed for policy=" + policy + " nstart=" + std::to_string(nstart));
            res.best.verify(targets);
            require(depth_profile(res.best).depth <= depth_limit,
                    "vandermonde exceeded depth limit");
        }
    }
}

void test_deterministic_threads() {
    const auto matrix = std::filesystem::path(__FILE__).parent_path().parent_path() /
                        "data/matrices/vandermonde_8to17_direct.txt";
    int inputs = 0;
    const BitRows targets = read_matrix(matrix.string(), inputs);
    const int depth_limit = std::max(5, depth_lower_bound(targets) + 2);

    DxsetsOptions seq;
    seq.max_depth = depth_limit;
    seq.thresh = 1;
    seq.nstart = 2;
    seq.max_reps = 16;
    seq.policy = "bp";
    seq.restarts = 6;
    seq.top_k = 4;
    seq.rewrite_trials = 40;
    seq.threads = 1;
    seq.seed = 42;

    DxsetsOptions par = seq;
    par.threads = 4;

    auto r_seq = synthesize_dxsets(targets, inputs, seq);
    auto r_par = synthesize_dxsets(targets, inputs, par);
    require(r_seq.status == "verified" && r_par.status == "verified",
            "deterministic thread test did not verify");
    require(r_seq.best.ops == r_par.best.ops && r_seq.best.outputs == r_par.best.outputs,
            "dxsets multithreaded output differs from sequential");
}

void test_mwsq_and_bp_differential_paths() {
    // 1. Multi-rep (thresh=1, nstart=2) with both mw_sq and bp on dense_24x40_seed123.
    const auto root = std::filesystem::path(__FILE__).parent_path().parent_path();
    {
        int inputs = 0;
        const BitRows targets =
            read_matrix((root / "data/matrices/generated/dense_24x40_seed123.txt").string(), inputs);
        const int depth_limit = std::max(5, depth_lower_bound(targets) + 1);
        for (const std::string &policy : {"mw_sq", "bp"}) {
            DxsetsOptions opts;
            opts.max_depth = depth_limit;
            opts.thresh = 1;
            opts.nstart = 2;
            opts.max_reps = 16;
            opts.policy = policy;
            opts.restarts = 1;
            opts.timeout_seconds = 15.0;
            auto res = synthesize_dxsets(targets, inputs, opts);
            require(res.status == "verified",
                    "multi-rep differential test failed for policy=" + policy);
            res.best.verify(targets);
            require(depth_profile(res.best).depth <= depth_limit,
                    "multi-rep differential test exceeded depth limit");
        }
    }

    // 2. Large dense_100x100_seed123 (D=6) under mw_sq and bp within a tight budget.
    {
        int inputs = 0;
        const BitRows targets =
            read_matrix((root / "data/matrices/generated/dense_100x100_seed123.txt").string(),
                        inputs);
        for (const std::string &policy : {"mw_sq", "bp"}) {
            DxsetsOptions opts;
            opts.max_depth = 6;
            opts.thresh = 0;
            opts.nstart = 0;
            opts.greedy_residual = false;
            opts.policy = policy;
            opts.restarts = 1;
            opts.timeout_seconds = 10.0;
            auto res = synthesize_dxsets(targets, inputs, opts);
            require(res.status == "verified",
                    "dense_100x100 differential test failed for policy=" + policy);
            res.best.verify(targets);
            require(depth_profile(res.best).depth <= 6,
                    "dense_100x100 differential test exceeded depth 6");
        }
    }
}

void test_bucket_index_equivalence() {
    const auto root = std::filesystem::path(__FILE__).parent_path().parent_path();
    {
        int inputs = 0;
        const BitRows targets =
            read_matrix((root / "data/matrices/generated/dense_24x40_seed123.txt").string(), inputs);
        const int depth_limit = std::max(5, depth_lower_bound(targets) + 1);
        for (int ties : {32, 0}) {
            DxsetsOptions opts0;
            opts0.max_depth = depth_limit;
            opts0.thresh = 0;
            opts0.nstart = 0;
            opts0.greedy_residual = false;
            opts0.max_reps = 16;
            opts0.policy = "mw_sq";
            opts0.mwsq_tie_limit = ties;
            opts0.timeout_seconds = 15.0;
            verify_dxsets_bucket_index_parity(targets, inputs, opts0);

            DxsetsOptions opts1 = opts0;
            opts1.thresh = 1;
            opts1.nstart = 2;
            verify_dxsets_bucket_index_parity(targets, inputs, opts1);
        }
    }
    {
        int inputs = 0;
        const BitRows targets =
            read_matrix((root / "data/matrices/generated/dense_40x64_seed123.txt").string(), inputs);
        for (int ties : {32, 0}) {
            DxsetsOptions opts;
            opts.max_depth = 6;
            opts.thresh = 0;
            opts.nstart = 0;
            opts.greedy_residual = false;
            opts.max_reps = 16;
            opts.policy = "mw_sq";
            opts.mwsq_tie_limit = ties;
            opts.timeout_seconds = 20.0;
            verify_dxsets_bucket_index_parity(targets, inputs, opts);
        }
    }
}

void test_tie_limit_endgame_and_beam() {
    const auto root = std::filesystem::path(__FILE__).parent_path().parent_path();
    for (const std::string &rel :
         {"data/matrices/vandermonde_8to17_direct.txt",
          "data/matrices/generated/dense_24x40_seed123.txt"}) {
        int inputs = 0;
        const BitRows targets = read_matrix((root / rel).string(), inputs);
        const int depth_limit = std::max(5, depth_lower_bound(targets) + 2);

        for (int ties : {32, 0}) {
            DxsetsOptions opts;
            opts.max_depth = depth_limit;
            opts.thresh = 0;
            opts.nstart = 0;
            opts.greedy_residual = false;
            opts.policy = "mw_sq";
            opts.mwsq_tie_limit = ties;
            opts.timeout_seconds = 15.0;
            auto res = synthesize_dxsets(targets, inputs, opts);
            require(res.status == "verified", "mwsq_tie_limit test failed on " + rel);
            res.best.verify(targets);
            require(depth_profile(res.best).depth <= depth_limit,
                    "mwsq_tie_limit test exceeded depth limit on " + rel);
        }

        // Endgame adaptive thresh=1 / nstart=2
        {
            DxsetsOptions opts;
            opts.max_depth = depth_limit;
            opts.thresh = 0;
            opts.nstart = 0;
            opts.greedy_residual = false;
            opts.max_reps = 16;
            opts.policy = "mw_sq";
            opts.mwsq_tie_limit = 0;
            opts.endgame_work = 4096;
            opts.endgame_thresh = 1;
            opts.endgame_nstart = 2;
            opts.timeout_seconds = 15.0;
            auto res = synthesize_dxsets(targets, inputs, opts);
            require(res.status == "verified", "endgame adaptive test failed on " + rel);
            res.best.verify(targets);
            require(depth_profile(res.best).depth <= depth_limit,
                    "endgame adaptive test exceeded depth limit on " + rel);
        }

        // Strided beam determinism across single and multi-threaded modes (inner & outer).
        for (const std::string &policy : {"mw_sq", "uber"}) {
            DxsetsOptions seq;
            seq.max_depth = depth_limit;
            seq.thresh = 0;
            seq.nstart = 0;
            seq.greedy_residual = false;
            seq.max_reps = 16;
            seq.policy = policy;
            seq.mwsq_tie_limit = 0;
            seq.endgame_work = 2048;
            seq.endgame_thresh = 1;
            seq.endgame_nstart = 2;
            seq.beam_width = 4;
            seq.branch_width = 2;
            seq.beam_stride = 4;
            seq.restarts = 1;
            seq.threads = 1;
            seq.timeout_seconds = 20.0;

            DxsetsOptions par = seq;
            par.threads = 4;

            auto r_seq = synthesize_dxsets(targets, inputs, seq);
            auto r_par = synthesize_dxsets(targets, inputs, par);
            require(r_seq.status == "verified" && r_par.status == "verified",
                    "beam inner-thread test failed on " + rel);
            r_seq.best.verify(targets);
            require(depth_profile(r_seq.best).depth <= depth_limit,
                    "beam exceeded depth limit on " + rel);
            require(r_seq.best.ops == r_par.best.ops && r_seq.best.outputs == r_par.best.outputs,
                    "beam inner-thread determinism mismatch on " + rel);
        }

        // Outer-parallel randomized beam restarts determinism.
        {
            DxsetsOptions seq;
            seq.max_depth = depth_limit;
            seq.thresh = 0;
            seq.nstart = 0;
            seq.greedy_residual = false;
            seq.policy = "mw_sq";
            seq.mwsq_tie_limit = 0;
            seq.beam_width = 4;
            seq.branch_width = 2;
            seq.beam_stride = 4;
            seq.restarts = 4;
            seq.top_k = 4;
            seq.seed = 42;
            seq.threads = 1;
            seq.timeout_seconds = 20.0;

            DxsetsOptions par = seq;
            par.threads = 4;

            auto r_seq = synthesize_dxsets(targets, inputs, seq);
            auto r_par = synthesize_dxsets(targets, inputs, par);
            require(r_seq.status == "verified" && r_par.status == "verified",
                    "beam outer-thread test failed on " + rel);
            require(r_seq.best.ops == r_par.best.ops && r_seq.best.outputs == r_par.best.outputs,
                    "beam outer-thread determinism mismatch on " + rel);
        }
    }
}

} // namespace

int main() {
    test_gf2_cancellation();
    test_trivial_and_wide_masks();
    test_infeasible_depth();
    test_policies_and_nstart_on_vandermonde();
    test_deterministic_threads();
    test_mwsq_and_bp_differential_paths();
    test_bucket_index_equivalence();
    test_tie_limit_endgame_and_beam();
    std::cout << "dxsets tests passed\n";
}
