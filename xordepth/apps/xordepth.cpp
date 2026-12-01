#include "xd/experiments.hpp"
#include "xd/xsets.hpp"
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>

using namespace xd;

namespace {
const char *help = R"(xordepth: XOR count / critical-path depth frontier (C++17)

  xordepth frontier MATRIX.txt [options] --output FILE
  xordepth rollout MATRIX.txt --depth D [options] --output FILE
  xordepth dxsets MATRIX.txt --depth D [options] --output FILE
  xordepth rebalance (XSETS_OUTPUT.txt|-) --matrix MATRIX.txt --output FILE
  xordepth merge BASE.json CANDIDATE.json... --output FILE
  xordepth post-rewrite FILE.json --rewrite-trials N --output FILE
  xordepth audit FILE.json... [--output FILE]
  xordepth verify FILE.json

Options:
  --share LIST       share thresholds to sweep, e.g. 2,3,4,0 (0 = no sharing)
  --depth-aware      break equal-frequency ties towards the earliest-ready pair
  --also FILE.json   offer stored circuits that compute the same transform
  --depth D          hard maximum output depth for bounded search (rollout/dxsets)
  --max-rollouts N   evaluate up to N rollout beam states (depth <= 60, default 64)
  --beam N           beam width (rollout default 64; dxsets default 1 = restart mode)
  --branch N         candidates expanded per state (rollout default 16; dxsets default 2)
  --beam-stride N    decision steps per dxsets beam checkpoint round (default 32)
  --restarts N       dxsets randomized restarts (default 1)
  --rewrite-trials N bounded post-search shared-gate rewrite attempts
  --thresh N         dxsets representation size slack (default 0)
  --nstart N         dxsets residual tuple order in [0,3] (default 2)
  --max-reps N       dxsets retained representations per target (default 32)
  --policy NAME      dxsets selection policy: uber|uber_shallow|bp|mw_sq
  --mwsq-ties N      dxsets mw_sq tie-probe cap (default 32; 0 = probe all ties)
  --endgame-work N   dxsets endgame work trigger (0 = disabled)
  --endgame-thresh N dxsets representation size slack once endgame latches
  --endgame-nstart N dxsets residual tuple order in [0,3] once endgame latches
  --top-k N          dxsets randomized top-k rank sampling (default 4)
  --no-greedy-residual disable dxsets greedy multi-node residual pass
  --seed N           candidate-order seed
  --threads N        worker threads for dxsets restarts (default 1)
  --timeout SEC      bounded search budget
  --no-timeout       bounded search without a wall-clock deadline
  --matrix FILE      01 matrix for 'rebalance'; the schedule is verified
                     against it before and after re-association
  --output FILE      write the complete result

MATRIX.txt holds one output per line and one input per column, 0/1 and whitespace only.
cost counts live XOR gates; depth counts two-input XOR gates on the critical path.
Frontier results keep every candidate circuit and the target masks, so 'verify'
re-checks them symbolically. Heuristic upper bounds, not optimality claims.
)";

int parse_int(const std::string &text) {
    std::size_t count = 0;
    auto n = std::stoll(text, &count);
    require(count == text.size() && n >= 0 && n <= 1000000,
            "expected integer in [0,1000000]: " + text);
    return int(n);
}

// The full result carries every circuit; stdout only shows the measurements.
Json condensed(Json result) {
    if (result.has("target_masks"))
        result.obj.erase("target_masks");
    if (result.has("circuit"))
        result.obj.erase("circuit");
    result.obj.erase("depth_witnesses");
    if (result.has("candidates"))
        for (auto &item : result["candidates"].arr) {
            if (item.has("circuit"))
                item.obj.erase("circuit");
            if (item.has("output_depth"))
                item.obj.erase("output_depth");
        }
    if (result.has("files"))
        for (auto &file : result["files"].arr) {
            if (file.has("entries"))
                file.obj.erase("entries");
        }
    return result;
}
} // namespace

int main(int argc, char **argv) {
    try {
        if (argc < 2 || std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h") {
            std::cout << help;
            return 0;
        }
        std::string command = argv[1];
        Options o;
        RolloutOptions rollout_options;
        DxsetsOptions dxsets_options;
        int selected_depth = -1;
        bool depth_set = false;
        int rewrite_trials = 0;
        bool timeout_set = false;
        bool no_timeout = false;
        double timeout_seconds = 180.0;
        std::string matrix;
        bool matrix_set = false;
        std::vector<std::string> positional;
        for (int i = 2; i < argc; ++i) {
            std::string key = argv[i];
            auto value = [&]() {
                require(i + 1 < argc, "missing value for " + key);
                return std::string(argv[++i]);
            };
            if (key == "--help") {
                std::cout << help;
                return 0;
            } else if (key == "--share") {
                std::istringstream list(value());
                std::string token;
                o.shares.clear();
                while (std::getline(list, token, ','))
                    o.shares.push_back(parse_int(token));
                require(!o.shares.empty(), "--share requires at least one threshold");
            } else if (key == "--depth-aware") {
                o.depth_aware = true;
            } else if (key == "--also") {
                o.also.push_back(value());
            } else if (key == "--depth") {
                selected_depth = parse_int(value());
                rollout_options.max_depth = selected_depth;
                dxsets_options.max_depth = selected_depth;
                depth_set = true;
            } else if (key == "--max-rollouts") {
                rollout_options.max_rollouts = parse_int(value());
                require(rollout_options.max_rollouts > 0, "--max-rollouts must be positive");
            } else if (key == "--beam") {
                const int w = parse_int(value());
                require(w > 0, "--beam must be positive");
                rollout_options.beam_width = w;
                dxsets_options.beam_width = w;
            } else if (key == "--branch") {
                const int w = parse_int(value());
                require(w > 0, "--branch must be positive");
                rollout_options.branch_width = w;
                dxsets_options.branch_width = w;
            } else if (key == "--beam-stride") {
                dxsets_options.beam_stride = parse_int(value());
                require(dxsets_options.beam_stride > 0, "--beam-stride must be positive");
            } else if (key == "--restarts") {
                dxsets_options.restarts = parse_int(value());
            } else if (key == "--rewrite-trials") {
                rewrite_trials = parse_int(value());
                rollout_options.rewrite_trials = rewrite_trials;
                dxsets_options.rewrite_trials = rewrite_trials;
            } else if (key == "--thresh") {
                dxsets_options.thresh = parse_int(value());
            } else if (key == "--nstart") {
                dxsets_options.nstart = parse_int(value());
            } else if (key == "--max-reps") {
                dxsets_options.max_reps = parse_int(value());
            } else if (key == "--policy") {
                dxsets_options.policy = value();
            } else if (key == "--mwsq-ties") {
                dxsets_options.mwsq_tie_limit = parse_int(value());
            } else if (key == "--endgame-work") {
                dxsets_options.endgame_work = parse_int(value());
            } else if (key == "--endgame-thresh") {
                dxsets_options.endgame_thresh = parse_int(value());
            } else if (key == "--endgame-nstart") {
                dxsets_options.endgame_nstart = parse_int(value());
            } else if (key == "--top-k") {
                dxsets_options.top_k = parse_int(value());
            } else if (key == "--no-greedy-residual") {
                dxsets_options.greedy_residual = false;
            } else if (key == "--threads") {
                dxsets_options.threads = parse_int(value());
                require(dxsets_options.threads >= 1, "--threads requires at least 1");
            } else if (key == "--seed") {
                const auto seed = std::stoull(value());
                rollout_options.seed = seed;
                dxsets_options.seed = seed;
            } else if (key == "--timeout") {
                auto text = value();
                std::size_t count = 0;
                timeout_seconds = std::stod(text, &count);
                require(count == text.size() && std::isfinite(timeout_seconds) &&
                            timeout_seconds >= 0,
                        "invalid timeout");
                timeout_set = true;
            } else if (key == "--no-timeout") {
                no_timeout = true;
            } else if (key == "--matrix") {
                matrix = value();
                matrix_set = true;
            } else if (key == "--output") {
                o.output = value();
            } else if (key.rfind("--", 0) == 0) {
                require(false, "unknown option: " + key);
            } else {
                positional.push_back(key);
            }
        }
        Json result;
        if (command == "frontier") {
            require(positional.size() == 1, "frontier takes exactly one matrix");
            require(!o.output.empty(), "frontier requires --output");
            int inputs = 0;
            auto rows = read_matrix(positional[0], inputs);
            result = frontier(rows, inputs,
                              Json::object({{"matrix", positional[0]}}), o);
        } else if (command == "rollout") {
            require(positional.size() == 1, "rollout takes exactly one matrix");
            require(depth_set, "rollout requires --depth");
            require(!o.output.empty(), "rollout requires --output");
            if (no_timeout)
                rollout_options.timeout_seconds = 0.0;
            else if (timeout_set)
                rollout_options.timeout_seconds = timeout_seconds;
            int inputs = 0;
            auto rows = read_matrix(positional[0], inputs);
            result = rollout_result(rows, inputs,
                                    Json::object({{"matrix", positional[0]}}), rollout_options);
        } else if (command == "dxsets") {
            require(positional.size() == 1, "dxsets takes exactly one matrix");
            require(depth_set, "dxsets requires --depth");
            require(!o.output.empty(), "dxsets requires --output");
            if (no_timeout)
                dxsets_options.timeout_seconds = 0.0;
            else if (timeout_set)
                dxsets_options.timeout_seconds = timeout_seconds;
            int inputs = 0;
            auto rows = read_matrix(positional[0], inputs);
            result = dxsets_result(rows, inputs,
                                   Json::object({{"matrix", positional[0]}}), dxsets_options);
        } else if (command == "rebalance") {
            require(positional.size() == 1, "rebalance takes exactly one xsets schedule");
            require(matrix_set, "rebalance requires --matrix");
            require(!o.output.empty(), "rebalance requires --output");
            if (positional[0] == "-") {
                std::string piped_text(std::istreambuf_iterator<char>(std::cin),
                                       std::istreambuf_iterator<char>{});
                std::istringstream piped(piped_text);
                result = rebalance_xsets(piped, "<stdin>", matrix);
            } else {
                result = rebalance_xsets(positional[0], matrix);
            }
        } else if (command == "post-rewrite") {
            require(positional.size() == 1 && !o.output.empty() && rewrite_trials > 0,
                    "post-rewrite needs a result, positive --rewrite-trials and --output");
            result = post_rewrite(positional[0], rewrite_trials,
                                  depth_set ? selected_depth : -1);
        } else if (command == "merge") {
            require(!positional.empty(), "merge needs a base result");
            require(!o.output.empty(), "merge requires --output");
            result = merge_results(positional);
        } else if (command == "audit") {
            require(!positional.empty(), "audit needs at least one JSON file");
            result = audit(positional);
        } else if (command == "verify") {
            require(positional.size() == 1, "verify takes exactly one result file");
            auto input = Json::read(positional[0]);
            if (input.has("method") && input["method"].string() == "DEPTH_BOUNDED_XSET_BEAM")
                result = verify_bounded_result(positional[0]);
            else if (input.has("method") && input["method"].string() == "DEPTH_BOUNDED_ROLLOUT")
                result = verify_rollout_result(positional[0]);
            else
                result = verify_result(positional[0]);
        } else {
            throw std::runtime_error("unknown command: " + command);
        }
        if (!o.output.empty())
            result.write(o.output);
        std::cout << condensed(result).dump() << '\n';
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "xordepth: " << e.what() << '\n';
        return 1;
    }
}
