#include "xd/experiments.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>

namespace xd {
namespace {

struct Found {
    std::string path;
    Circuit circuit;
    bool same(const Found &other) const {
        return circuit.inputs == other.circuit.inputs && circuit.ops == other.circuit.ops &&
               circuit.outputs == other.circuit.outputs;
    }
};

void collect(const Json &value, const std::string &path, std::vector<Found> &out) {
    if (value.type == Json::Type::Object) {
        if (value.has("ops") && value.has("outputs") && value.has("cost")) {
            out.push_back({path, Circuit::from_json(value)});
            return;
        }
        for (const auto &[key, child] : value.obj)
            collect(child, path + "/" + key, out);
    } else if (value.type == Json::Type::Array) {
        for (std::size_t i = 0; i < value.arr.size(); ++i)
            collect(value.arr[i], path + "/" + std::to_string(i), out);
    }
}

// Masks are stored as exact decimal strings: a binary linear form can exceed
// any fixed-width integer, so the JSON never carries them as numbers.
Json masks_to_json(const BitRows &rows) {
    auto out = Json::array();
    for (const auto &row : rows)
        out.arr.emplace_back(row.decimal());
    return out;
}

BitRows json_to_masks(const Json &value) {
    require(value.type == Json::Type::Array, "mask list must be an array");
    BitRows rows;
    for (const auto &item : value.arr) {
        if (item.type == Json::Type::String) {
            rows.push_back(BitMask::decimal(item.string()));
        } else if (item.type == Json::Type::Number) {
            // Numeric masks are exact uint64 values. Validate with uint64() and
            // use its exact decimal spelling; never route a mask through a float.
            rows.push_back(BitMask::decimal(std::to_string(item.uint64())));
        } else {
            require(false, "mask must be a decimal string or an unsigned integer");
        }
    }
    return rows;
}

int heaviest_row(const BitRows &rows) {
    int weight = 0;
    for (const auto &row : rows)
        weight = std::max(weight, row.count());
    return weight;
}

Json candidate(const std::string &label, const Circuit &c, const std::string &method, int share,
               bool depth_aware) {
    auto profile = depth_profile(c);
    auto depths = Json::array();
    for (auto depth : profile.output_depth)
        depths.arr.emplace_back(depth);
    return Json::object({{"label", label},
                         {"method", method},
                         {"share_threshold", share < 0 ? Json() : Json(share)},
                         {"depth_aware", depth_aware},
                         {"status", "verified"},
                         {"cost", c.cost()},
                         {"depth", profile.depth},
                         {"max_fanout", profile.max_fanout},
                         {"output_depth", depths},
                         {"circuit", c.json()}});
}

void mark_frontier(Json &result) {
    auto &items = result["candidates"].arr;
    auto front = Json::array();
    for (std::size_t i = 0; i < items.size(); ++i) {
        bool verified = items[i]["status"].string() == "verified";
        bool dominated = false;
        for (std::size_t j = 0; verified && j < items.size(); ++j) {
            if (i == j || items[j]["status"].string() != "verified")
                continue;
            int ci = items[i]["cost"].int32(), di = items[i]["depth"].int32();
            int cj = items[j]["cost"].int32(), dj = items[j]["depth"].int32();
            dominated = dominated || (cj <= ci && dj <= di && (cj < ci || dj < di));
        }
        items[i]["pareto"] = verified && !dominated;
        if (verified && !dominated)
            front.arr.push_back(items[i]["label"]);
    }
    result["pareto_front"] = front;
}

std::string share_label(int share, bool depth_aware) {
    std::string label = share > 1 ? "CSE-share" + std::to_string(share) : "CSE-noshare";
    if (depth_aware)
        label += "-depth";
    return label;
}

std::size_t completion_round_limit(std::size_t outputs, int max_depth) {
    require(max_depth >= 0, "negative completion depth");
    if (outputs == 0) return 0;
    const auto maximum = std::numeric_limits<std::size_t>::max();
    const std::size_t tree_nodes =
        max_depth >= std::numeric_limits<std::size_t>::digits - 1
            ? maximum
            : (std::size_t{1} << (max_depth + 1)) - 1;
    if (tree_nodes > maximum / outputs) return maximum;
    return outputs * tree_nodes;
}
} // namespace

std::vector<Circuit> collect_circuits(const Json &value) {
    std::vector<Found> found;
    collect(value, "", found);
    std::vector<Circuit> result;
    result.reserve(found.size());
    for (auto &entry : found) result.push_back(std::move(entry.circuit));
    return result;
}

Json merge_results(const std::vector<std::string> &paths) {
    require(!paths.empty(), "merge requires a base result");
    const auto base = Json::read(paths[0]);
    require(base.has("target_masks") && base.has("depth_limit"),
            "merge base must have target_masks and depth_limit");
    const auto rows = json_to_masks(base["target_masks"]);
    const int depth_limit = base["depth_limit"].int32();
    require(depth_limit >= 0, "merge base depth limit must be nonnegative");
    const int base_inputs = base.has("inputs") ? base["inputs"].int32() : 0;
    if (base.has("inputs"))
        require(base_inputs > 0, "merge base inputs must be positive");

    Circuit best;
    bool found = false;
    std::pair<int, int> metric{0, 0};
    std::string best_source;
    std::set<std::string> seen;
    std::size_t published = 0, used = 0, skipped = 0;
    for (std::size_t i = 0; i < paths.size(); ++i) {
        const auto data = i == 0 ? base : Json::read(paths[i]);
        for (const auto &circuit : collect_circuits(data)) {
            if (!seen.insert(circuit.json().dump(-1)).second) {
                ++skipped;  // duplicate circuit
                continue;
            }
            if (base_inputs > 0 && circuit.inputs != base_inputs) {
                ++skipped;  // wrong input width
                continue;
            }
            try {
                circuit.verify(rows);
            } catch (const std::exception &) {
                ++skipped;  // wrong transform
                continue;
            }
            const auto profile = depth_profile(circuit);
            if (profile.depth > depth_limit) {
                ++skipped;  // over depth
                continue;
            }
            ++used;
            ++published;
            const std::pair<int, int> m{circuit.cost(), profile.depth};
            if (!found || m < metric) {
                best = circuit;
                metric = m;
                best_source = paths[i];
                found = true;
            }
        }
    }
    require(found, "merge found no verified circuit within the depth limit");

    const int inputs = base_inputs > 0 ? base_inputs : best.inputs;
    require(inputs > 0, "merged input count must be positive");
    auto incumbent_files = Json::array();
    for (const auto &path : paths) incumbent_files.arr.emplace_back(path);
    const auto profile = depth_profile(best);
    auto depths = Json::array();
    for (auto value : profile.output_depth) depths.arr.emplace_back(value);
    auto entry = candidate("merged", best, "MERGED_RESULT", -1, false);
    return Json::object({{"status", "verified"},
                         {"method", "MERGED_RESULT"},
                         {"scope", "fixed-input-to-fixed-output XOR network"},
                         {"source", base.has("source") ? base["source"] : Json(paths[0])},
                         {"inputs", inputs},
                         {"outputs", int(rows.size())},
                         {"depth_limit", depth_limit},
                         {"depth_lower_bound", depth_lower_bound(rows)},
                         {"target_masks", masks_to_json(rows)},
                         {"cost", best.cost()},
                         {"depth", profile.depth},
                         {"max_fanout", profile.max_fanout},
                         {"output_depth", depths},
                         {"circuit", best.json()},
                         {"best_source", best_source},
                         {"incumbent_files", incumbent_files},
                         {"published_candidates", std::uint64_t(published)},
                         {"incumbents_used", std::uint64_t(used)},
                         {"incumbents_skipped", std::uint64_t(skipped)},
                         {"candidates", Json::array({entry})},
                         {"note", "Depth is a hard output constraint; verified results are "
                                  "heuristic upper bounds."}});
}

BitRows read_matrix(const std::string &path, int &inputs) {
    std::ifstream file(path);
    require(bool(file), "cannot read matrix: " + path);
    std::string line;
    BitRows rows;
    inputs = 0;
    while (std::getline(file, line)) {
        BitMask row;
        int bit = 0;
        for (char c : line) {
            if (c == ' ' || c == '\t' || c == '\r')
                continue;
            require(c == '0' || c == '1', "matrix must contain only 0/1 and whitespace");
            if (c == '1')
                row.toggle(bit);
            ++bit;
        }
        if (!bit)
            continue;
        if (!inputs)
            inputs = bit;
        require(bit == inputs, "ragged binary matrix");
        rows.push_back(row);
    }
    require(!rows.empty(), "empty binary matrix");
    return rows;
}

Json frontier(const BitRows &rows, int inputs, const Json &source, const Options &o) {
    require(inputs > 0, "matrix needs at least one input column");
    auto result = Json::object({{"status", "verified"},
                                {"scope", "fixed-input-to-fixed-output XOR network"},
                                {"source", source},
                                {"inputs", inputs},
                                {"outputs", int(rows.size())},
                                {"max_row_weight", heaviest_row(rows)},
                                {"depth_lower_bound", depth_lower_bound(rows)},
                                {"target_masks", masks_to_json(rows)},
                                {"candidates", Json::array()},
                                {"note", "Costs count live XOR gates. depth counts two-input XOR "
                                         "gates from a primary input to an output. Every entry is "
                                         "a heuristic upper bound; the frontier is not an "
                                         "optimality claim."}});
    auto chained = synthesize(rows, inputs);
    result["candidates"].arr.push_back(candidate("CSE-chained", chained, "CSE_CHAINED", 2, false));
    result["candidates"].arr.push_back(
        candidate("CSE-chained-rebalanced", rebalanced(chained), "REBALANCED", 2, false));
    for (int share : o.shares) {
        ScheduleOptions options;
        options.share_threshold = share;
        options.depth_aware = o.depth_aware;
        auto c = synthesize_schedule(rows, inputs, options);
        result["candidates"].arr.push_back(
            candidate(share_label(share, o.depth_aware), c, "CSE", share, o.depth_aware));
    }
    Json also = Json::array();
    for (const auto &path : o.also) {
        auto value = Json::read(path);
        std::vector<Found> found;
        collect(value, "", found);
        int used = 0, skipped = 0;
        std::vector<bool> drop(found.size(), false);
        for (std::size_t i = 0; i < found.size(); ++i)
            for (std::size_t j = 0; j < i; ++j)
                if (found[i].same(found[j]))
                    drop[i] = true;
        for (std::size_t i = 0; i < found.size(); ++i) {
            const auto &entry = found[i];
            if (drop[i]) {
                ++skipped;
                continue;
            }
            try {
                entry.circuit.verify(rows);
            } catch (const std::exception &) {
                ++skipped;
                continue;
            }
            ++used;
            auto label = std::filesystem::path(path).filename().string() + ":" + entry.path;
            result["candidates"].arr.push_back(
                candidate(label, entry.circuit, "STORED", -1, false));
            result["candidates"].arr.push_back(
                candidate(label + "-rebalanced", rebalanced(entry.circuit), "REBALANCED", -1,
                          false));
        }
        also.arr.push_back(Json::object({{"file", path}, {"used", used}, {"skipped", skipped}}));
    }
    if (!o.also.empty())
        result["stored_candidates"] = also;
    mark_frontier(result);
    return result;
}

Json rollout_result(const BitRows &rows, int inputs, const Json &source,
                    const RolloutOptions &options) {
    auto search = synthesize_rollout(rows, inputs, options);
    auto result = Json::object({{"status", search.status},
                                {"method", "DEPTH_BOUNDED_ROLLOUT"},
                                {"scope", "fixed-input-to-fixed-output XOR network"},
                                {"source", source},
                                {"inputs", inputs},
                                {"outputs", int(rows.size())},
                                {"target_masks", masks_to_json(rows)},
                                {"depth_limit", options.max_depth},
                                {"depth_lower_bound", search.depth_lower_bound},
                                {"beam_width", options.beam_width},
                                {"branch_width", options.branch_width},
                                {"max_rollouts", options.max_rollouts},
                                {"rewrite_trials", options.rewrite_trials},
                                {"seed", std::uint64_t(options.seed)},
                                {"timeout_seconds", options.timeout_seconds},
                                {"explored_states", std::uint64_t(search.explored_states)},
                                {"max_rounds", std::uint64_t(search.max_rounds)},
                                {"published_candidates", std::uint64_t(search.published_candidates)},
                                {"rewrite_trials_used", std::uint64_t(search.rewrite_trials_used)},
                                {"best_source", search.best_source},
                                {"rollouts_attempted", search.rollout_attempts},
                                {"rollout_stop", search.rollout_stop},
                                {"verified_count_by_depth", Json::array()},
                                {"min_cost_by_depth", Json::array()},
                                {"depth_witnesses", Json::object()},
                                {"cost", Json()},
                                {"note", "Depth is a hard output constraint; verified results are "
                                         "heuristic upper bounds."}});
    for (int depth = 0; depth <= options.max_depth; ++depth) {
        result["verified_count_by_depth"].arr.emplace_back(search.verified_by_depth[depth]);
        auto found = search.best_by_depth.find(depth);
        result["min_cost_by_depth"].arr.emplace_back(found == search.best_by_depth.end()
                                                      ? Json() : Json(found->second.cost()));
        if (found != search.best_by_depth.end())
            result["depth_witnesses"][std::to_string(depth)] = found->second.json();
    }
    if (search.status == "verified") {
        auto profile = depth_profile(search.circuit);
        require(profile.depth <= options.max_depth, "rollout result exceeds depth limit");
        search.circuit.verify(rows);
        result["cost"] = search.circuit.cost();
        result["depth"] = profile.depth;
        result["max_fanout"] = profile.max_fanout;
        result["output_depth"] = Json::array();
        for (auto value : profile.output_depth) result["output_depth"].arr.emplace_back(value);
        result["circuit"] = search.circuit.json();
    }
    return result;
}

Json audit(const std::vector<std::string> &files) {
    require(!files.empty(), "audit requires at least one file");
    auto reports = Json::array();
    int total = 0, improved = 0, removed = 0;
    for (const auto &path : files) {
        std::vector<Found> found;
        collect(Json::read(path), "", found);
        auto entries = Json::array();
        for (const auto &entry : found) {
            auto before = depth_profile(entry.circuit);
            auto fixed = rebalanced(entry.circuit);
            auto after = depth_profile(fixed);
            require(fixed.cost() <= entry.circuit.cost(), "audit cost regression");
            require(after.depth <= before.depth, "audit depth regression");
            ++total;
            if (after.depth < before.depth)
                ++improved;
            removed += before.gates - after.gates;
            entries.arr.push_back(Json::object({{"path", entry.path},
                                                {"cost", before.gates},
                                                {"depth", before.depth},
                                                {"max_fanout", before.max_fanout},
                                                {"rebalanced_cost", after.gates},
                                                {"rebalanced_depth", after.depth}}));
        }
        reports.arr.push_back(Json::object(
            {{"file", path}, {"circuits", int(found.size())}, {"entries", entries}}));
    }
    return Json::object({{"status", "verified"},
                         {"scope", "depth audit of stored circuits; no file is rewritten"},
                         {"files", reports},
                         {"circuits", total},
                         {"depth_improved", improved},
                         {"gates_removed", removed},
                         {"note", "rebalanced_depth is the exact result of rebalanced(): every "
                                  "output mask is compared and the gate count never increases."}});
}

Json verify_result(const std::string &path) {
    auto data = Json::read(path);
    require(data.has("candidates") && data.has("target_masks"),
            "not a frontier result: need candidates and target_masks");
    auto rows = json_to_masks(data["target_masks"]);
    auto reports = Json::array();
    int checked = 0;
    for (const auto &entry : data["candidates"].arr) {
        const std::string label = entry["label"].string();
        const std::string status = entry["status"].string();
        if (status != "verified") {
            require(status == "timeout" || status == "cancelled",
                    "result contains an execution error");
            reports.arr.push_back(Json::object({{"label", label}, {"status", status}}));
            continue;
        }
        auto circuit = Circuit::from_json(entry["circuit"]);
        circuit.verify(rows);
        require(circuit.cost() == entry["cost"].integer(), "declared cost mismatch");
        auto profile = depth_profile(circuit);
        require(profile.depth == entry["depth"].integer(), "declared depth mismatch");
        if (data.has("method") && data["method"].string() == "POST_REWRITE")
            require(circuit.inputs == data["inputs"].int32() && circuit.pruned().cost() == circuit.cost() &&
                        circuit.cost() == data["cost"].int32() && profile.depth == data["depth"].int32() &&
                        profile.depth <= data["depth_limit"].int32() &&
                        circuit.cost() <= data["input_cost"].int32() &&
                        data["rewrite_trials_used"].uint64() <= data["rewrite_trials"].uint64(),
                    "invalid post-rewrite result");
        if (data.has("method") && data["method"].string() == "DEPTH_BOUNDED_DXSETS") {
            require(circuit.inputs == data["inputs"].int32() &&
                        profile.depth <= data["depth_limit"].int32() &&
                        entry["max_fanout"].integer() == profile.max_fanout &&
                        entry.has("output_depth") &&
                        entry["output_depth"].arr.size() == profile.output_depth.size(),
                    "invalid dxsets candidate metadata");
            for (std::size_t i = 0; i < profile.output_depth.size(); ++i)
                require(entry["output_depth"][i].integer() == profile.output_depth[i],
                        "invalid dxsets candidate output depth");
        }
        ++checked;
        reports.arr.push_back(Json::object({{"label", label},
                                            {"status", "verified"},
                                            {"cost", circuit.cost()},
                                            {"depth", profile.depth}}));
    }
    if (data.has("method") && data["method"].string() == "DEPTH_BOUNDED_DXSETS") {
        const int inputs = data["inputs"].int32();
        require(inputs > 0 && data["outputs"].integer() == static_cast<std::int64_t>(rows.size()),
                "dxsets dimensions mismatch");
        for (const auto &row : rows)
            require(row.bits() <= static_cast<std::size_t>(inputs),
                    "dxsets target exceeds input width");
        const int depth_limit = data["depth_limit"].int32();
        const int lb = depth_lower_bound(rows);
        require(depth_limit >= 0 && data["depth_lower_bound"].integer() == lb,
                "dxsets depth bound mismatch");
        const std::string overall = data["status"].string();
        require(overall == "verified" || overall == "infeasible_by_lower_bound" ||
                    overall == "timeout",
                "invalid dxsets overall status");
        if (overall == "verified") {
            require(checked > 0 && !data["cost"].null() && !data["depth"].null(),
                    "verified dxsets result missing cost or depth");
            int best_cost = std::numeric_limits<int>::max();
            int best_depth = std::numeric_limits<int>::max();
            for (const auto &rep : reports.arr) {
                if (rep["status"].string() != "verified") continue;
                const int rc = rep["cost"].int32();
                const int rd = rep["depth"].int32();
                if (rc < best_cost || (rc == best_cost && rd < best_depth)) {
                    best_cost = rc;
                    best_depth = rd;
                }
            }
            require(data["cost"].int32() == best_cost && data["depth"].int32() == best_depth &&
                        best_depth <= depth_limit,
                    "dxsets summary cost/depth mismatch");
        } else {
            if (overall == "infeasible_by_lower_bound")
                require(depth_limit < lb, "dxsets infeasible status inconsistent with lower bound");
            require(checked == 0 && data["cost"].null() && data["depth"].null(),
                    "unfinished dxsets result must have null cost and no verified candidates");
        }
    }
    if (data.has("method") && data["method"].string() == "MERGED_RESULT") {
        const int inputs = data["inputs"].int32();
        require(inputs > 0 && data["outputs"].integer() == static_cast<std::int64_t>(rows.size()),
                "merged dimensions mismatch");
        for (const auto &row : rows)
            require(row.bits() <= static_cast<std::size_t>(inputs),
                    "merged target exceeds input width");
        const int depth_limit = data["depth_limit"].int32();
        require(depth_limit >= 0 && data["depth_lower_bound"].integer() == depth_lower_bound(rows),
                "merged depth bound mismatch");
        require(data["status"].string() == "verified" && checked == 1 &&
                    reports.arr.size() == 1 && data["candidates"].arr.size() == 1,
                "merged result must contain one verified candidate");
        const auto &entry = data["candidates"][0];
        auto entry_circuit = Circuit::from_json(entry["circuit"]);
        auto merged_circuit = Circuit::from_json(data["circuit"]);
        require(entry_circuit.json().dump(-1) == merged_circuit.json().dump(-1),
                "merged top-level circuit mismatch");
        auto profile = depth_profile(merged_circuit);
        require(merged_circuit.inputs == inputs &&
                    merged_circuit.outputs.size() == rows.size() &&
                    merged_circuit.cost() == data["cost"].int32() &&
                    profile.depth == data["depth"].int32() &&
                    profile.depth <= depth_limit &&
                    data["max_fanout"].integer() == profile.max_fanout &&
                    data["output_depth"].arr.size() == profile.output_depth.size() &&
                    entry["max_fanout"].integer() == profile.max_fanout &&
                    entry["output_depth"].arr.size() == profile.output_depth.size(),
                "merged metrics mismatch");
        for (std::size_t i = 0; i < profile.output_depth.size(); ++i) {
            require(data["output_depth"][i].integer() == profile.output_depth[i] &&
                        entry["output_depth"][i].integer() == profile.output_depth[i],
                    "merged output depth mismatch");
        }
    }
    return Json::object({{"status", "verified"},
                         {"file", path},
                         {"candidates_verified", checked},
                         {"candidates", reports}});
}

Json verify_bounded_result(const std::string &path) {
    auto data = Json::read(path);
    require(data.has("method") && data["method"].string() == "DEPTH_BOUNDED_XSET_BEAM",
            "not a bounded result");
    require(data.has("target_masks") && data.has("depth_limit") && data.has("inputs") &&
                data.has("outputs") && data.has("depth_lower_bound") &&
                data.has("beam_width") && data.has("branch_width") &&
                data.has("max_representations") && data.has("restarts") &&
                data.has("timeout_seconds") && data.has("explored_states") &&
                data.has("pruned_depth") && data.has("pruned_bound"),
            "bounded result is missing search metadata");
    auto rows = json_to_masks(data["target_masks"]);
    const int inputs = data["inputs"].int32();
    require(inputs > 0, "bounded input count must be positive");
    for (const auto &row : rows)
        require(row.bits() <= static_cast<std::size_t>(inputs),
                "bounded target mask exceeds input width");
    require(data["outputs"].integer() == static_cast<std::int64_t>(rows.size()),
            "bounded output count mismatch");
    const int depth_limit = data["depth_limit"].int32();
    require(depth_limit >= 0, "bounded depth limit must be nonnegative");
    require(data["depth_lower_bound"].integer() == depth_lower_bound(rows),
            "bounded depth lower bound mismatch");
    require(data["beam_width"].integer() > 0 && data["branch_width"].integer() > 0 &&
                data["max_representations"].integer() > 0 && data["restarts"].integer() > 0,
            "bounded search parameters must be positive");
    if (data.has("greedy_restarts"))
        require(data["greedy_restarts"].integer() >= 0,
                "bounded greedy restart limit must be nonnegative");
    // The MW_SQ tie-rescore flag postdates older results; when present it must
    // be an exact boolean.
    if (data.has("greedy_mwsq"))
        require(data["greedy_mwsq"].type == Json::Type::Boolean &&
                    (data["greedy_mwsq"].text == "true" || data["greedy_mwsq"].text == "false"),
                "bounded greedy_mwsq must be a boolean");
    if (data.has("lookahead_width"))
        require(data["lookahead_width"].integer() >= 0, "bounded lookahead width must be nonnegative");
    if (data.has("lookahead_depth"))
        require(data["lookahead_depth"].integer() >= 0, "bounded lookahead depth must be nonnegative");
    if (data.has("residual_pairs"))
        require(data["residual_pairs"].integer() >= 0, "bounded residual pair limit must be nonnegative");
    if (data.has("residual_targets"))
        require(data["residual_targets"].integer() >= 0, "bounded residual target limit must be nonnegative");
    std::int64_t rewrite_budget = 0;
    if (data.has("rewrite_trials")) {
        rewrite_budget = data["rewrite_trials"].integer();
        require(rewrite_budget >= 0, "bounded rewrite trial limit must be nonnegative");
    }
    const bool has_max_states = data.has("max_states");
    std::uint64_t max_states = 0;
    if (has_max_states) {
        max_states = data["max_states"].uint64();
        require(max_states > 0, "bounded state limit must be positive");
    }
    const bool has_round_limit = data.has("round_limit");
    std::uint64_t round_limit = 0;
    if (has_round_limit) {
        round_limit = data["round_limit"].uint64();
        require(round_limit == completion_round_limit(rows.size(), depth_limit),
                "bounded round limit mismatch");
    }
    const bool has_max_rounds = data.has("max_rounds");
    std::uint64_t max_rounds = 0;
    if (has_max_rounds)
        max_rounds = data["max_rounds"].uint64();
    if (!data.has("max_rollouts") && has_round_limit && has_max_rounds)
        require(max_rounds <= round_limit, "bounded maximum rounds exceed the round limit");
    require(std::isfinite(data["timeout_seconds"].number()) &&
                data["timeout_seconds"].number() >= 0,
            "bounded timeout must be finite and nonnegative");
    const auto explored_states = data["explored_states"].uint64();
    (void)data["pruned_depth"].uint64();
    (void)data["pruned_bound"].uint64();
    if (!data.has("max_rollouts") && has_max_states)
        require(explored_states <= max_states, "bounded explored states exceed the state limit");
    if (data.has("toggle_candidates"))
        (void)data["toggle_candidates"].uint64();
    if (data.has("bridge_candidates"))
        (void)data["bridge_candidates"].uint64();
    if (data.has("diversity_buckets"))
        (void)data["diversity_buckets"].uint64();
    // Candidate-pool metadata is optional: historical results predate it, but
    // when present it must be exact unsigned counts and stay within budget.
    if (data.has("published_candidates")) (void)data["published_candidates"].uint64();
    if (data.has("incumbents_used")) (void)data["incumbents_used"].uint64();
    if (data.has("incumbents_skipped")) (void)data["incumbents_skipped"].uint64();
    std::uint64_t rewrite_used = 0;
    if (data.has("rewrite_trials_used")) rewrite_used = data["rewrite_trials_used"].uint64();
    require(rewrite_used <= static_cast<std::uint64_t>(rewrite_budget),
            "bounded rewrite trials used exceed the declared budget");
    if (data.has("best_source")) (void)data["best_source"].string();
    if (data.has("incumbent_files")) {
        require(data["incumbent_files"].type == Json::Type::Array,
                "bounded incumbent_files must be an array");
        for (const auto &entry : data["incumbent_files"].arr) (void)entry.string();
    }
    const std::string status = data["status"].string();
    if (data.has("max_rollouts")) {
        require(data["max_rollouts"].int32() > 0 && data["rollout_mode"].int32() >= 0 &&
                    data["rollout_mode"].int32() <= 3, "invalid rollout settings");
        const int attempted = data["rollouts_attempted"].int32();
        require(attempted >= 0 && attempted <= data["max_rollouts"].int32() && depth_limit <= 30,
                "invalid rollout count or depth");
        const auto &counts = data["verified_count_by_depth"];
        const auto &costs = data["min_cost_by_depth"];
        require(counts.arr.size() == static_cast<std::size_t>(depth_limit + 1) &&
                    costs.arr.size() == counts.arr.size(), "invalid rollout histogram size");
        std::int64_t total = 0;
        int best = std::numeric_limits<int>::max();
        for (int depth = 0; depth <= depth_limit; ++depth) {
            const auto count = counts[depth].int32();
            require(count >= 0, "negative rollout histogram count");
            total += count;
            if (count == 0) {
                require(costs[depth].null(), "empty rollout bin has a cost");
                continue;
            }
            auto witness = Circuit::from_json(data["depth_witnesses"][std::to_string(depth)]);
            witness.verify(rows);
            require(witness.inputs == inputs && witness.cost() == costs[depth].int32() &&
                        witness.pruned().cost() == witness.cost() && depth_profile(witness).depth == depth,
                    "invalid rollout depth witness");
            best = std::min(best, witness.cost());
        }
        require(total == data["published_candidates"].integer() && total <= attempted &&
                    (data["rollout_stop"].string() != "budget" ||
                     (total == attempted && total == data["max_rollouts"].integer())),
                "rollout histogram count mismatch");
        require(total ? status == "verified" && best == data["cost"].int32() : status != "verified",
                "rollout minimum mismatch");
    }
    require(status == "verified" || status == "timeout" || status == "search_failed" ||
                status == "infeasible_by_lower_bound",
            "invalid bounded result status");
    if (status != "verified") {
        if (status == "infeasible_by_lower_bound")
            require(depth_limit < depth_lower_bound(rows),
                    "lower-bound infeasibility status is inconsistent");
        require(data.has("cost") && data["cost"].null(),
                "unfinished bounded result must have null cost");
        require(!data.has("circuit"), "unfinished bounded result cannot contain a circuit");
        return Json::object({{"status", "verified"},
                             {"file", path},
                             {"result_status", status},
                             {"candidates_verified", 0}});
    }
    require(data.has("circuit") && data.has("cost") && data.has("depth"),
            "verified bounded result is missing circuit metrics");
    auto circuit = Circuit::from_json(data["circuit"]);
    require(circuit.inputs == inputs && circuit.outputs.size() == rows.size(),
            "bounded circuit dimensions mismatch");
    circuit.verify(rows);
    require(circuit.cost() == data["cost"].integer(), "bounded cost mismatch");
    auto profile = depth_profile(circuit);
    require(profile.depth == data["depth"].integer(), "bounded depth mismatch");
    require(profile.depth <= depth_limit, "bounded depth limit exceeded");
    require(data.has("max_fanout") && data["max_fanout"].integer() == profile.max_fanout,
            "bounded fanout mismatch");
    require(data.has("output_depth") && data["output_depth"].type == Json::Type::Array &&
                data["output_depth"].arr.size() == profile.output_depth.size(),
            "bounded output depth metadata mismatch");
    for (std::size_t i = 0; i < profile.output_depth.size(); ++i)
        require(data["output_depth"][i].integer() == profile.output_depth[i],
                "bounded output depth mismatch");
    return Json::object({{"status", "verified"},
                         {"file", path},
                         {"result_status", "verified"},
                         {"cost", circuit.cost()},
                         {"depth", profile.depth},
                         {"candidates_verified", 1}});
}

Json verify_rollout_result(const std::string &path) {
    auto data = Json::read(path);
    require(data.has("method") && data["method"].string() == "DEPTH_BOUNDED_ROLLOUT",
            "not a rollout result");
    require(data.has("target_masks") && data.has("depth_limit") && data.has("inputs") &&
                data.has("outputs") && data.has("depth_lower_bound") &&
                data.has("beam_width") && data.has("branch_width") &&
                data.has("max_rollouts") && data.has("timeout_seconds") &&
                data.has("explored_states") && data.has("rollouts_attempted") &&
                data.has("rollout_stop") && data.has("verified_count_by_depth") &&
                data.has("min_cost_by_depth") && data.has("depth_witnesses"),
            "rollout result is missing search metadata");
    auto rows = json_to_masks(data["target_masks"]);
    const int inputs = data["inputs"].int32();
    require(inputs > 0, "rollout input count must be positive");
    for (const auto &row : rows)
        require(row.bits() <= static_cast<std::size_t>(inputs),
                "rollout target mask exceeds input width");
    require(data["outputs"].integer() == static_cast<std::int64_t>(rows.size()),
            "rollout output count mismatch");
    const int depth_limit = data["depth_limit"].int32();
    require(depth_limit >= 0 && depth_limit <= 60, "rollout depth limit outside [0,60]");
    require(data["depth_lower_bound"].integer() == depth_lower_bound(rows),
            "rollout depth lower bound mismatch");
    require(data["beam_width"].integer() > 0 && data["branch_width"].integer() > 0 &&
                data["max_rollouts"].integer() > 0,
            "rollout search parameters must be positive");
    std::int64_t rewrite_budget = 0;
    if (data.has("rewrite_trials")) {
        rewrite_budget = data["rewrite_trials"].integer();
        require(rewrite_budget >= 0, "rollout rewrite trial limit must be nonnegative");
    }
    std::uint64_t rewrite_used = 0;
    if (data.has("rewrite_trials_used")) rewrite_used = data["rewrite_trials_used"].uint64();
    require(rewrite_used <= static_cast<std::uint64_t>(rewrite_budget),
            "rollout rewrite trials used exceed the declared budget");
    require(std::isfinite(data["timeout_seconds"].number()) &&
                data["timeout_seconds"].number() >= 0,
            "rollout timeout must be finite and nonnegative");
    (void)data["explored_states"].uint64();
    if (data.has("max_rounds")) (void)data["max_rounds"].uint64();
    if (data.has("published_candidates")) (void)data["published_candidates"].uint64();
    const bool rewritten = data.has("best_source") &&
                           data["best_source"].string() == "beam_cse_rollout_rewritten";
    if (rewritten)
        require(rewrite_budget > 0, "rewritten rollout requires positive rewrite_trials");

    const int attempted = data["rollouts_attempted"].int32();
    require(attempted >= 0 && attempted <= data["max_rollouts"].int32(),
            "invalid rollout attempted count");
    const auto &counts = data["verified_count_by_depth"];
    const auto &costs = data["min_cost_by_depth"];
    require(counts.arr.size() == static_cast<std::size_t>(depth_limit + 1) &&
                costs.arr.size() == counts.arr.size(),
            "invalid rollout histogram size");
    std::int64_t total = 0;
    int best = std::numeric_limits<int>::max();
    for (int depth = 0; depth <= depth_limit; ++depth) {
        const auto count = counts[depth].int32();
        require(count >= 0, "negative rollout histogram count");
        total += count;
        if (count == 0) {
            require(costs[depth].null(), "empty rollout bin has a cost");
            continue;
        }
        auto witness = Circuit::from_json(data["depth_witnesses"][std::to_string(depth)]);
        witness.verify(rows);
        require(witness.inputs == inputs && witness.cost() == costs[depth].int32() &&
                    witness.pruned().cost() == witness.cost() &&
                    depth_profile(witness).depth == depth,
                "invalid rollout depth witness");
        best = std::min(best, witness.cost());
    }
    const std::string status = data["status"].string();
    const std::int64_t expected_extra = rewritten ? 1 : 0;
    require((!data.has("published_candidates") ||
             total == data["published_candidates"].integer()) &&
                total <= attempted + expected_extra &&
                (data["rollout_stop"].string() != "budget" ||
                 (attempted == data["max_rollouts"].integer() &&
                  total == attempted + expected_extra)),
            "rollout histogram count mismatch");
    require(total ? status == "verified" && best == data["cost"].int32() : status != "verified",
            "rollout minimum mismatch");
    require(status == "verified" || status == "timeout" || status == "search_failed" ||
                status == "infeasible_by_lower_bound",
            "invalid rollout result status");
    if (status != "verified") {
        if (status == "infeasible_by_lower_bound")
            require(depth_limit < depth_lower_bound(rows),
                    "lower-bound infeasibility status is inconsistent");
        require(data.has("cost") && data["cost"].null(),
                "unfinished rollout result must have null cost");
        require(!data.has("circuit"), "unfinished rollout result cannot contain a circuit");
        return Json::object({{"status", "verified"},
                             {"file", path},
                             {"result_status", status},
                             {"candidates_verified", 0}});
    }
    require(data.has("circuit") && data.has("cost") && data.has("depth"),
            "verified rollout result is missing circuit metrics");
    auto circuit = Circuit::from_json(data["circuit"]);
    require(circuit.inputs == inputs && circuit.outputs.size() == rows.size(),
            "rollout circuit dimensions mismatch");
    circuit.verify(rows);
    require(circuit.cost() == data["cost"].integer(), "rollout cost mismatch");
    auto profile = depth_profile(circuit);
    require(profile.depth == data["depth"].integer(), "rollout depth mismatch");
    require(profile.depth <= depth_limit, "rollout depth limit exceeded");
    require(data.has("max_fanout") && data["max_fanout"].integer() == profile.max_fanout,
            "rollout fanout mismatch");
    require(data.has("output_depth") && data["output_depth"].type == Json::Type::Array &&
                data["output_depth"].arr.size() == profile.output_depth.size(),
            "rollout output depth metadata mismatch");
    for (std::size_t i = 0; i < profile.output_depth.size(); ++i)
        require(data["output_depth"][i].integer() == profile.output_depth[i],
                "rollout output depth mismatch");
    return Json::object({{"status", "verified"},
                         {"file", path},
                         {"result_status", "verified"},
                         {"cost", circuit.cost()},
                         {"depth", profile.depth},
                         {"candidates_verified", 1}});
}

Json post_rewrite(const std::string &path, int trials, int selected_depth) {
    auto data = Json::read(path);
    const std::string method = data.has("method") ? data["method"].string() : "";
    if (method == "DEPTH_BOUNDED_XSET_BEAM")
        verify_bounded_result(path);
    else if (method == "DEPTH_BOUNDED_ROLLOUT")
        verify_rollout_result(path);
    else
        verify_result(path);

    require(data.has("target_masks") && data.has("depth_limit"),
            "post-rewrite requires target_masks and depth_limit");
    require(data.has("status") && data["status"].string() == "verified",
            "post-rewrite requires a verified input result");
    const auto rows = json_to_masks(data["target_masks"]);
    const int depth_limit = data["depth_limit"].int32();

    Circuit original;
    if (selected_depth >= 0) {
        if (data.has("depth_witnesses") &&
            data["depth_witnesses"].has(std::to_string(selected_depth))) {
            original = Circuit::from_json(
                data["depth_witnesses"][std::to_string(selected_depth)]);
        } else if (data.has("candidates")) {
            bool found = false;
            for (const auto &entry : data["candidates"].arr) {
                if (entry["status"].string() == "verified" &&
                    entry["depth"].int32() == selected_depth) {
                    auto c = Circuit::from_json(entry["circuit"]);
                    if (!found || c.cost() < original.cost()) {
                        original = std::move(c);
                        found = true;
                    }
                }
            }
            require(found, "no verified candidate at requested depth");
        } else {
            require(false, "no depth witness at requested depth");
        }
    } else if (data.has("circuit")) {
        original = Circuit::from_json(data["circuit"]);
    } else if (data.has("candidates")) {
        bool found = false;
        std::pair<int, int> best_metric{0, 0};
        for (const auto &entry : data["candidates"].arr) {
            if (entry["status"].string() != "verified") continue;
            auto c = Circuit::from_json(entry["circuit"]);
            const std::pair<int, int> metric{c.cost(), entry["depth"].int32()};
            if (!found || metric < best_metric) {
                best_metric = metric;
                original = std::move(c);
                found = true;
            }
        }
        require(found, "no verified candidate in input result");
    } else {
        require(false, "input result has no circuit");
    }

    int used = 0;
    auto circuit = rewrite_depth_gates(original, rows, depth_limit, trials,
                                       std::chrono::steady_clock::time_point::max(), &used).pruned();
    circuit.verify(rows);
    require(depth_profile(circuit).depth <= depth_limit, "post-rewrite exceeded depth limit");
    auto entry = candidate("rewritten", circuit, "POST_REWRITE", -1, false);
    return Json::object({{"method","POST_REWRITE"},{"status","verified"},{"source",path},
                         {"selected_depth",selected_depth},{"input_cost",original.cost()},
                         {"inputs",original.inputs},{"depth_limit",data["depth_limit"]},
                         {"cost",circuit.cost()},{"depth",entry["depth"]},{"rewrite_trials",trials},
                         {"rewrite_trials_used",used},{"target_masks",data["target_masks"]},
                         {"candidates",Json::array({entry})}});
}

Json dxsets_result(const BitRows &rows, int inputs, const Json &source,
                   const DxsetsOptions &options) {
    auto search = synthesize_dxsets(rows, inputs, options);
    auto result = Json::object({{"status", search.status},
                                {"method", "DEPTH_BOUNDED_DXSETS"},
                                {"scope", "fixed-input-to-fixed-output XOR network"},
                                {"source", source},
                                {"inputs", inputs},
                                {"outputs", int(rows.size())},
                                {"depth_limit", options.max_depth},
                                {"depth_lower_bound", search.depth_lower_bound},
                                {"thresh", options.thresh},
                                {"nstart", options.nstart},
                                {"max_reps", options.max_reps},
                                {"policy", options.policy},
                                {"greedy_residual", options.greedy_residual},
                                {"mwsq_tie_limit", options.mwsq_tie_limit},
                                {"endgame_work", options.endgame_work},
                                {"endgame_thresh", options.endgame_thresh},
                                {"endgame_nstart", options.endgame_nstart},
                                {"beam_width", options.beam_width},
                                {"branch_width", options.branch_width},
                                {"beam_stride", options.beam_stride},
                                {"restarts", options.restarts},
                                {"restarts_completed", search.restarts_completed},
                                {"top_k", options.top_k},
                                {"rewrite_trials", options.rewrite_trials},
                                {"threads", options.threads},
                                {"seed", std::uint64_t(options.seed)},
                                {"timeout_seconds", options.timeout_seconds},
                                {"target_masks", masks_to_json(rows)},
                                {"candidates", Json::array()},
                                {"pareto_front", Json::array()},
                                {"cost", Json()},
                                {"depth", Json()},
                                {"note", "Depth is a hard output constraint; verified results are "
                                         "heuristic upper bounds."}});
    for (const auto &[depth, circuit] : search.best_by_depth) {
        result["candidates"].arr.push_back(
            candidate("dxsets-d" + std::to_string(depth), circuit, "DEPTH_BOUNDED_DXSETS", -1,
                      true));
    }
    mark_frontier(result);
    if (search.status == "verified") {
        search.best.verify(rows);
        auto profile = depth_profile(search.best);
        require(profile.depth <= options.max_depth, "dxsets result exceeds depth limit");
        result["cost"] = search.best.cost();
        result["depth"] = profile.depth;
    }
    return result;
}
} // namespace xd
