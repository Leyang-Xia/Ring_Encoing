#pragma once
#include "xd/depth.hpp"
#include <string>
#include <vector>

namespace xd {

struct Options {
    // Share thresholds to sweep; 0 or 1 means "no sharing at all".
    std::vector<int> shares{2, 3, 4, 0};
    bool depth_aware = false;
    // Stored result or certificate files whose circuits are offered as extra
    // candidates when they compute the same transform as the matrix.
    std::vector<std::string> also;
    std::string output;
};

// Count/depth Pareto set for one fixed matrix. BitRows are the fixed-input targets.
Json frontier(const BitRows &rows, int inputs, const Json &source, const Options &options);

// Run depth-bounded CSE rollout beam search and serialize one complete result record.
Json rollout_result(const BitRows &rows, int inputs, const Json &source,
                    const RolloutOptions &options);

// Run depth-bounded GF(2) residual-basis X-Sets synthesis and serialize results.
Json dxsets_result(const BitRows &rows, int inputs, const Json &source,
                   const DxsetsOptions &options);

// Depth audit of every circuit stored in the given files. Metrics only: the
// files themselves are never rewritten.
Json audit(const std::vector<std::string> &files);

// Re-check a saved result: symbolic execution of every candidate against its
// stored target masks, plus a check of the declared cost and depth.
Json verify_result(const std::string &path);

// Re-check one saved DEPTH_BOUNDED_ROLLOUT result record.
Json verify_rollout_result(const std::string &path);

// Re-check one historical DEPTH_BOUNDED_XSET_BEAM result record.
Json verify_bounded_result(const std::string &path);

// Recursively collect every circuit object (has ops/outputs/cost) nested in a
// JSON value. Malformed circuit objects surface as exceptions.
std::vector<Circuit> collect_circuits(const Json &value);

// Zero-search-time merge of a base bounded result and one or more candidate
// result files: verify every nested circuit against the base target masks,
// enforce the base depth limit, choose the best by (cost, depth), and write a
// complete bounded result in the base shape. Input files are never rewritten.
Json merge_results(const std::vector<std::string> &paths);
Json post_rewrite(const std::string &path, int trials, int selected_depth);

// Parse a 01 matrix: one output per line, one input per column.
BitRows read_matrix(const std::string &path, int &inputs);
} // namespace xd
