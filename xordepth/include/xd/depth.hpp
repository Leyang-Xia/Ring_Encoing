#pragma once
#include "xd/core.hpp"
#include <chrono>
#include <cstdint>
#include <exception>
#include <functional>
#include <map>
#include <unordered_map>
#include <utility>
#include <vector>
#include <string>

namespace xd {

// Critical path of a XOR network, counted in two-input XOR gates from a primary
// input (or the constant zero) to an output. Wiring and aliases cost no gate.
struct DepthProfile {
    int gates = 0;
    int depth = 0;
    int max_fanout = 0;
    std::unordered_map<int, int> node_depth;
    std::vector<int> output_depth;
};
DepthProfile depth_profile(const Circuit &circuit);

// One gate can at most double the number of distinct inputs it covers, so an
// output of weight w needs at least ceil(log2 w) levels. This bound ignores
// sharing and fanout, so it is weak: it is a floor, not a target.
int depth_lower_bound(const BitRows &targets);

struct ScheduleOptions {
    // A pair of signals must appear in at least this many output rows before it
    // is materialized as a shared node. 0 or 1 disables sharing entirely.
    int share_threshold = 2;
    // Break equal-frequency ties towards the earliest-arriving pair.
    bool depth_aware = false;
};

struct RolloutOptions {
    int max_depth = 0;
    int beam_width = 64;
    int branch_width = 16;
    int max_rollouts = 64;
    int rewrite_trials = 0;
    std::uint64_t seed = 0;
    double timeout_seconds = 180.0;
    // Internal monotonic deadline used during search; not serialized as a
    // result parameter. The public default leaves primitive tests unbounded.
    std::chrono::steady_clock::time_point deadline =
        std::chrono::steady_clock::time_point::max();
};

struct RolloutResult {
    int rollout_attempts = 0;
    std::string rollout_stop;
    std::map<int, int> verified_by_depth;
    std::map<int, Circuit> best_by_depth;
    std::string status;
    Circuit circuit;
    int depth_lower_bound = 0;
    int requested_depth = 0;
    std::size_t explored_states = 0;
    std::size_t max_rounds = 0;
    std::size_t published_candidates = 0;
    std::size_t rewrite_trials_used = 0;
    std::string best_source;
};

// Internal control flow for bounded search budgets. Public callers normally
// use the default, unbounded helpers and never observe this type.
struct SearchDeadlineExceeded final : std::exception {
    const char *what() const noexcept override { return "xordepth search deadline exceeded"; }
};

// Strictly term-reducing CSE beam over Kraft-bounded rows with bitset-column
// pair scanning, Elite(16) Gumbel sampling, and deterministic CSE completion.
RolloutResult synthesize_rollout(const BitRows &targets, int inputs,
                                 const RolloutOptions &options);

// Plank-style common-subexpression scheduling with a depth-aware selection pass
// and a balanced (Huffman by arrival time) final accumulation. Every output,
// dependency and live gate is re-verified before returning.
Circuit synthesize_schedule(const BitRows &targets, int inputs, const ScheduleOptions &options,
                            std::uint64_t seed = 0,
                            std::chrono::steady_clock::time_point deadline =
                                std::chrono::steady_clock::time_point::max());

// Re-associate the accumulation trees of a pruned circuit. Only gates with a
// single consumer that are not outputs are folded away, so each affected cone
// has |frontier| - 1 gates before and after: the gate count never grows.
// Every output mask is compared against the original before returning.
Circuit rebalanced(
    const Circuit &circuit,
    std::chrono::steady_clock::time_point deadline =
        std::chrono::steady_clock::time_point::max());

// Try to remove non-output shared gates by rewriting all consumers in one
// transaction. The returned circuit preserves the target masks and hard depth
// limit, and is accepted only when its live XOR count is strictly smaller.
// used_trials reports the exact number of trials consumed so callers can share
// one total rewrite budget across several invocations.
Circuit rewrite_depth_gates(const Circuit &circuit, const BitRows &targets, int max_depth,
                            int max_trials = 400,
                            std::chrono::steady_clock::time_point deadline =
                                std::chrono::steady_clock::time_point::max(),
                            int *used_trials = nullptr);

// Options for depth-bounded GF(2) residual-basis X-Sets synthesis (`dxsets`).
struct DxsetsOptions {
    int max_depth = 0;
    int thresh = 0;
    int nstart = 2;
    int max_reps = 32;
    std::string policy = "uber"; // "uber", "uber_shallow", "bp", "mw_sq"
    bool greedy_residual = true;
    int restarts = 1;
    int top_k = 4;
    int rewrite_trials = 0;
    int threads = 1;
    int mwsq_tie_limit = 32; // 0 = probe all max_ew ties
    int endgame_work = 0;    // 0 = disabled; latch endgame once total_pair_work <= endgame_work
    int endgame_thresh = -1; // -1 = disabled; in endgame, thresh = max(thresh, endgame_thresh)
    int endgame_nstart = -1; // -1 = disabled; in endgame, nstart = max(nstart, endgame_nstart)
    int beam_width = 1;      // 1 = standard restart mode; > 1 = strided beam search
    int branch_width = 2;    // branches expanded per beam state at each checkpoint
    int beam_stride = 32;    // decision steps per beam checkpoint round
    std::uint64_t seed = 0;
    double timeout_seconds = 0.0;
    std::chrono::steady_clock::time_point deadline =
        std::chrono::steady_clock::time_point::max();
};

// Result of depth-bounded GF(2) residual-basis X-Sets synthesis.
struct DxsetsResult {
    std::string status; // "verified", "infeasible_by_lower_bound", "timeout"
    int depth_lower_bound = 0;
    int requested_depth = 0;
    int restarts_completed = 0;
    std::map<int, Circuit> best_by_depth;
    Circuit best;
};

// Synthesize a depth-bounded XOR circuit using X-Sets-style Find_Two and
// multi-node GF(2) residual decomposition under a hard Kraft depth budget.
DxsetsResult synthesize_dxsets(const BitRows &targets, int inputs,
                               const DxsetsOptions &options);

// Verify bit-for-bit parity between the BucketIndex fast path, unindexed
// differential Phase 2, and full state simulation across PQ mw_sq steps.
void verify_dxsets_bucket_index_parity(const BitRows &targets, int inputs,
                                       const DxsetsOptions &options);
} // namespace xd
