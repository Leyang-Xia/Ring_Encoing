#include "xd/depth.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <limits>
#include <mutex>
#include <optional>
#include <queue>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace xd {
namespace {

using Deadline = std::chrono::steady_clock::time_point;

struct NodeRecord {
    BitMask mask;
    int depth = 0;
    int left = -1;
    int right = -1;
};

int lookup_node(const std::unordered_map<BitMask, int, BitMaskHash> &nodes,
                const BitMask &mask) {
    auto it = nodes.find(mask);
    return it == nodes.end() ? -1 : it->second;
}

void check_time(Deadline deadline) {
    if (deadline != Deadline::max() && std::chrono::steady_clock::now() >= deadline)
        throw SearchDeadlineExceeded();
}

std::uint64_t kraft_weight(int depth, int max_depth) {
    require(depth >= 0 && depth <= max_depth, "dxsets depth exceeds budget");
    return std::uint64_t{1} << depth;
}

bool try_add_weight(std::uint64_t &acc, std::uint64_t add, std::uint64_t budget) {
    if (add > budget - acc) return false;
    acc += add;
    return true;
}

int xor_popcount(const BitMask &a, const BitMask &b) {
    const std::uint32_t na = a.word_size();
    const std::uint32_t nb = b.word_size();
    const std::uint64_t *wa = a.word_data();
    const std::uint64_t *wb = b.word_data();
    const std::uint32_t common = std::min(na, nb);
    int total = 0;
    for (std::uint32_t i = 0; i < common; ++i)
        total += __builtin_popcountll(wa[i] ^ wb[i]);
    for (std::uint32_t i = common; i < na; ++i)
        total += __builtin_popcountll(wa[i]);
    for (std::uint32_t i = common; i < nb; ++i)
        total += __builtin_popcountll(wb[i]);
    return total;
}

std::vector<int> mask_bits(const BitMask &mask) {
    std::vector<int> bits;
    const std::uint32_t words = mask.word_size();
    const std::uint64_t *data = mask.word_data();
    for (std::uint32_t w = 0; w < words; ++w) {
        std::uint64_t word = data[w];
        while (word) {
            const int bit = static_cast<int>(w * 64 + __builtin_ctzll(word));
            bits.push_back(bit);
            word &= word - 1;
        }
    }
    return bits;
}

struct Rep {
    std::vector<int> terms;
    std::uint64_t load = 0;
};

struct PqPair {
    int support = 0;
    int depth = 0;
    int left = 0;
    int right = 0;
    unsigned gen_a = 0;
    unsigned gen_b = 0;

    bool operator<(const PqPair &other) const {
        return std::make_tuple(support, -depth, -left, -right) <
               std::make_tuple(other.support, -other.depth, -other.left, -other.right);
    }
};

struct RankedCandidate {
    int left = -1;
    int right = -1;
    int depth = 0;
    int ew = 0;
    int min_sz_hits = 0;
    int reusable_ew = 0;
    int reusable_min_hits = 0;
    double kraft_tax = 0.0;
    std::vector<std::uint64_t> feas_mask;

    // Lookahead metrics for bp / mw_sq
    bool solved_all = false;
    int solved_count = 0;
    int total_dist_drop = 0;
    std::int64_t neg_sum_sq = 0;
    int next_max_ew = 0;
    int next_max_ew_count = 0;
};

struct CachedPair {
    int left = -1;
    int right = -1;
    int depth = 0;
    int ew = 0;
    std::uint64_t inc = 0;
    std::vector<std::uint64_t> feas_mask;
    std::vector<int> multi_rep_targets;
};

bool better_uber(const RankedCandidate &x, const RankedCandidate &y) {
    const bool xmin = x.min_sz_hits > 0;
    const bool ymin = y.min_sz_hits > 0;
    if (xmin != ymin) return xmin > ymin;
    if (x.ew != y.ew) return x.ew > y.ew;
    if (x.min_sz_hits != y.min_sz_hits) return x.min_sz_hits > y.min_sz_hits;
    if (x.depth != y.depth) return x.depth < y.depth;
    if (x.kraft_tax != y.kraft_tax) return x.kraft_tax < y.kraft_tax;
    return std::tie(x.left, x.right) < std::tie(y.left, y.right);
}

bool better_uber_shallow(const RankedCandidate &x, const RankedCandidate &y) {
    const bool xr = x.reusable_min_hits > 0;
    const bool yr = y.reusable_min_hits > 0;
    if (xr != yr) return xr > yr;
    const bool xmin = x.min_sz_hits > 0;
    const bool ymin = y.min_sz_hits > 0;
    if (xmin != ymin) return xmin > ymin;
    if (x.ew != y.ew) return x.ew > y.ew;
    if (x.reusable_ew != y.reusable_ew) return x.reusable_ew > y.reusable_ew;
    if (x.depth != y.depth) return x.depth < y.depth;
    if (x.kraft_tax != y.kraft_tax) return x.kraft_tax < y.kraft_tax;
    return std::tie(x.left, x.right) < std::tie(y.left, y.right);
}

bool better_by_ew(const RankedCandidate &x, const RankedCandidate &y) {
    if (x.ew != y.ew) return x.ew > y.ew;
    if (x.depth != y.depth) return x.depth < y.depth;
    if (x.kraft_tax != y.kraft_tax) return x.kraft_tax < y.kraft_tax;
    return std::tie(x.left, x.right) < std::tie(y.left, y.right);
}

bool better_mwsq_tie(const RankedCandidate &x, const RankedCandidate &y) {
    const bool xmin = x.min_sz_hits > 0;
    const bool ymin = y.min_sz_hits > 0;
    if (xmin != ymin) return xmin > ymin;
    if (x.depth != y.depth) return x.depth < y.depth;
    if (x.min_sz_hits != y.min_sz_hits) return x.min_sz_hits > y.min_sz_hits;
    if (x.kraft_tax != y.kraft_tax) return x.kraft_tax < y.kraft_tax;
    return std::tie(x.left, x.right) < std::tie(y.left, y.right);
}

class DxsetsState {
  public:
    DxsetsState(const BitRows &targets, int inputs, const DxsetsOptions &options,
                Deadline deadline)
        : inputs_(inputs),
          zero_node_(inputs),
          options_(options),
          budget_(std::uint64_t{1} << options.max_depth),
          half_budget_(budget_ >> 1),
          deadline_(deadline),
          use_index_(true) {
        std::unordered_map<BitMask, int, BitMaskHash> seen_target;
        for (const auto &row : targets) {
            if (row.count() < 2) continue;
            if (seen_target.count(row)) continue;
            const int tid = static_cast<int>(unique_targets_.size());
            seen_target.emplace(row, tid);
            unique_targets_.push_back(row);
            target_weight_.push_back(row.count());
            target_by_mask_.emplace(row, tid);
        }

        const int T = static_cast<int>(unique_targets_.size());
        words_ = (T + 63) / 64;

        nodes_.reserve(static_cast<std::size_t>(inputs) + 128);
        canonical_.reserve(static_cast<std::size_t>(inputs) + 128);
        node_weight_.reserve(static_cast<std::size_t>(inputs) + 128);

        for (int i = 0; i < inputs_; ++i) {
            BitMask m = BitMask::unit(i);
            by_mask_.emplace(m, i);
            push_node_record(std::move(m), 0, -1, -1);
        }
        by_mask_.emplace(BitMask(), zero_node_);
        push_node_record(BitMask(), 0, -1, -1);

        reps_.resize(T);
        min_sz_.assign(T, 0);
        solved_.assign(T, 0);
        active_pos_.assign(T, -1);
        target_indexed_terms_.resize(T);
        target_min_rep_count_.assign(T, 0);
        target_only_min_idx_.assign(T, -1);
        zero_dirty_terms_.resize(T);
        zero_dirty_full_.assign(T, 0);
        zero_in_dirty_list_.assign(T, 0);

        for (int t = 0; t < T; ++t) {
            std::vector<int> base = mask_bits(unique_targets_[t]);
            const std::uint64_t load = static_cast<std::uint64_t>(base.size());
            require(load <= budget_, "target exceeds Kraft depth budget");
            min_sz_[t] = static_cast<int>(base.size());
            reps_[t].push_back({std::move(base), load});
            active_pos_[t] = static_cast<int>(active_.size());
            active_.push_back(t);
            sync_target(t);
        }
    }

    bool done() const { return active_.empty(); }

    void solve(std::uint64_t seed) {
        SeedRandom rng(seed ? seed : 1);
        while (!active_.empty()) {
            check_time(deadline_);

            // Step A: Find_Two — complete any distance-2 target immediately,
            // preferring the shallowest resulting gate depth.
            if (run_find_two(true, seed != 0, rng)) continue;

            // Step B: 0-XOR free reductions on targets touched since the last step.
            if (run_zero_xor_reductions()) continue;

            // Step C & D: Lazy bitset-column candidate selection + policy evaluation.
            RankedCandidate chosen = select_next_candidate(seed != 0, rng);
            add_node(chosen.left, chosen.right, true);
        }
    }

    Circuit export_circuit_for(const BitRows &targets) const {
        Circuit circuit;
        circuit.inputs = inputs_;
        circuit.has_zero = true;
        circuit.zero_node = zero_node_;
        for (int i = inputs_ + 1; i < static_cast<int>(nodes_.size()); ++i) {
            const auto &n = nodes_[i];
            circuit.ops.push_back({i, n.left, n.right});
        }
        circuit.outputs.reserve(targets.size());
        for (const auto &row : targets) {
            const int id = lookup_node(by_mask_, row);
            require(id >= 0, "dxsets target missing from node store");
            circuit.outputs.push_back(id);
        }
        return circuit.pruned();
    }

  private:
    struct LightweightTag {};

    DxsetsState(const DxsetsState &src, LightweightTag)
        : inputs_(src.inputs_),
          zero_node_(src.zero_node_),
          options_(src.options_),
          budget_(src.budget_),
          half_budget_(src.half_budget_),
          deadline_(src.deadline_),
          use_index_(false),
          words_(src.words_),
          nodes_(src.nodes_),
          canonical_(src.canonical_),
          node_weight_(src.node_weight_),
          max_node_weight_(src.max_node_weight_),
          max_weight_at_or_below_(src.max_weight_at_or_below_),
          by_mask_(src.by_mask_),
          unique_targets_(src.unique_targets_),
          target_weight_(src.target_weight_),
          target_by_mask_(src.target_by_mask_),
          reps_(src.reps_),
          min_sz_(src.min_sz_),
          solved_(src.solved_),
          active_(src.active_),
          active_pos_(src.active_pos_) {}

    DxsetsState clone_lightweight() const { return DxsetsState(*this, LightweightTag{}); }

    int inputs_ = 0;
    int zero_node_ = 0;
    DxsetsOptions options_;
    std::uint64_t budget_ = 0;
    std::uint64_t half_budget_ = 0;
    Deadline deadline_;
    bool use_index_ = true;
    int words_ = 0;

    std::vector<NodeRecord> nodes_;
    std::vector<char> canonical_;
    std::vector<int> node_weight_;
    int max_node_weight_ = 0;
    std::array<int, 61> max_weight_at_or_below_{};
    std::vector<int> usable_nodes_;
    std::unordered_map<BitMask, int, BitMaskHash> by_mask_;

    BitRows unique_targets_;
    std::vector<int> target_weight_;
    std::unordered_map<BitMask, int, BitMaskHash> target_by_mask_;
    std::vector<std::vector<Rep>> reps_;
    std::vector<int> min_sz_;
    std::vector<char> solved_;
    std::vector<int> active_;
    std::vector<int> active_pos_;

    // Column bitsets and lazy max-heap (only maintained when use_index_ is true).
    mutable std::priority_queue<PqPair> pq_;
    std::vector<std::vector<std::uint64_t>> col_;
    std::vector<int> col_pop_;
    std::vector<unsigned> col_gen_;
    std::vector<char> col_dirty_;
    std::vector<int> dirty_cols_;
    std::vector<int> pair_count_;
    std::vector<int> pair_touched_;

    std::vector<std::vector<int>> target_indexed_terms_;
    std::vector<int> target_min_rep_count_;
    std::vector<int> target_only_min_idx_;

    std::vector<std::vector<int>> zero_dirty_terms_;
    std::vector<char> zero_dirty_full_;
    std::vector<int> zero_dirty_list_;
    std::vector<char> zero_in_dirty_list_;

    // Reusable scratch space for probing without allocations.
    mutable std::vector<int> probe_cnt_;
    mutable std::vector<int> probe_last_t_;
    mutable std::vector<int> probe_touched_;

    void push_node_record(BitMask mask, int depth, int left, int right) {
        const int w = mask.count();
        max_node_weight_ = std::max(max_node_weight_, w);
        for (int d = depth; d <= options_.max_depth; ++d) {
            auto &mw = max_weight_at_or_below_[static_cast<std::size_t>(d)];
            mw = std::max(mw, w);
        }
        nodes_.push_back({std::move(mask), depth, left, right});
        canonical_.push_back(1);
        node_weight_.push_back(w);
        if (use_index_) {
            col_.emplace_back(static_cast<std::size_t>(words_), 0);
            col_pop_.push_back(0);
            col_gen_.push_back(0);
            col_dirty_.push_back(0);
            pair_count_.push_back(0);
        }
    }

    int max_weight_for_slack(std::uint64_t slack) const {
        if (slack == 0 || options_.max_depth <= 0) return 0;
        const int log2_slack = 63 - __builtin_clzll(slack);
        const int max_u_depth = std::min(options_.max_depth - 1, log2_slack);
        return max_weight_at_or_below_[static_cast<std::size_t>(max_u_depth)];
    }

    void mark_zero_dirty_term(int t, int node) {
        if (!use_index_ || solved_[t]) return;
        zero_dirty_terms_[t].push_back(node);
        if (!zero_in_dirty_list_[t]) {
            zero_in_dirty_list_[t] = 1;
            zero_dirty_list_.push_back(t);
        }
    }

    void mark_zero_dirty_full(int t) {
        if (!use_index_ || solved_[t]) return;
        zero_dirty_full_[t] = 1;
        if (!zero_in_dirty_list_[t]) {
            zero_in_dirty_list_[t] = 1;
            zero_dirty_list_.push_back(t);
        }
    }

    void sync_target(int t) {
        if (!use_index_) return;
        std::vector<int> new_terms;
        int min_cnt = 0;
        int only_idx = -1;
        if (!solved_[t]) {
            const auto &vec = reps_[t];
            const int msz = min_sz_[t];
            for (int idx = 0; idx < static_cast<int>(vec.size()); ++idx) {
                if (static_cast<int>(vec[idx].terms.size()) == msz) {
                    ++min_cnt;
                    only_idx = (min_cnt == 1) ? idx : -1;
                    if (min_cnt == 1) {
                        new_terms = vec[idx].terms;
                    } else {
                        new_terms.insert(new_terms.end(), vec[idx].terms.begin(),
                                         vec[idx].terms.end());
                    }
                }
            }
            if (min_cnt > 1) {
                std::sort(new_terms.begin(), new_terms.end());
                new_terms.erase(std::unique(new_terms.begin(), new_terms.end()),
                                new_terms.end());
            }
        }
        target_min_rep_count_[t] = min_cnt;
        target_only_min_idx_[t] = only_idx;

        const auto &old_terms = target_indexed_terms_[t];
        std::size_t i = 0;
        std::size_t j = 0;
        const int word_idx = t >> 6;
        const std::uint64_t bit = std::uint64_t{1} << (t & 63);
        while (i < old_terms.size() || j < new_terms.size()) {
            if (j == new_terms.size() || (i < old_terms.size() && old_terms[i] < new_terms[j])) {
                const int u = old_terms[i++];
                if (col_[u][word_idx] & bit) {
                    col_[u][word_idx] &= ~bit;
                    --col_pop_[u];
                }
            } else if (i == old_terms.size() || new_terms[j] < old_terms[i]) {
                const int u = new_terms[j++];
                if (!(col_[u][word_idx] & bit)) {
                    col_[u][word_idx] |= bit;
                    ++col_pop_[u];
                    if (!col_dirty_[u]) {
                        col_dirty_[u] = 1;
                        dirty_cols_.push_back(u);
                    }
                }
            } else {
                ++i;
                ++j;
            }
        }
        target_indexed_terms_[t] = std::move(new_terms);
    }

    void flush_dirty_columns() {
        if (!use_index_ || dirty_cols_.empty()) return;
        std::vector<int> batch = std::move(dirty_cols_);
        dirty_cols_.clear();

        std::vector<char> in_batch(nodes_.size(), 0);
        for (int u : batch) {
            col_dirty_[u] = 0;
            ++col_gen_[u];
            if (col_pop_[u] >= 2 && nodes_[u].depth < options_.max_depth - 1)
                in_batch[u] = 1;
        }

        for (int u : batch) {
            if (!in_batch[u]) continue;
            check_time(deadline_);
            const int du = nodes_[u].depth;
            for (int w = 0; w < words_; ++w) {
                std::uint64_t bits = col_[u][w];
                while (bits) {
                    const int t = (w << 6) + __builtin_ctzll(bits);
                    bits &= bits - 1;
                    for (int other : target_indexed_terms_[t]) {
                        if (other == u) continue;
                        if (in_batch[other] && other < u) continue;
                        if (col_pop_[other] < 2) continue;
                        if (nodes_[other].depth >= options_.max_depth - 1) continue;
                        if (pair_count_[other]++ == 0) pair_touched_.push_back(other);
                    }
                }
            }
            for (int other : pair_touched_) {
                const int sup = pair_count_[other];
                pair_count_[other] = 0;
                if (sup >= 2) {
                    const int a = std::min(u, other);
                    const int b = std::max(u, other);
                    const int d = 1 + std::max(du, nodes_[other].depth);
                    pq_.push({sup, d, a, b, col_gen_[a], col_gen_[b]});
                }
            }
            pair_touched_.clear();
        }
    }

    int col_intersect_popcount(int a, int b) const {
        int total = 0;
        const auto &ca = col_[a];
        const auto &cb = col_[b];
        for (int w = 0; w < words_; ++w)
            total += __builtin_popcountll(ca[w] & cb[w]);
        return total;
    }

    void mark_solved(int t, int node_id) {
        if (solved_[t]) return;
        solved_[t] = 1;
        min_sz_[t] = 1;
        reps_[t].clear();
        reps_[t].push_back({{node_id}, kraft_weight(nodes_[node_id].depth, options_.max_depth)});
        const int pos = active_pos_[t];
        const int last = active_.back();
        active_[pos] = last;
        active_pos_[last] = pos;
        active_.pop_back();
        active_pos_[t] = -1;
        if (use_index_) {
            zero_dirty_terms_[t].clear();
            zero_dirty_full_[t] = 0;
            sync_target(t);
        }
    }

    bool normalize_and_insert(int t, std::vector<int> raw_terms, bool from_residual) {
        if (solved_[t]) return false;
        std::vector<int> terms;
        terms.reserve(raw_terms.size());
        for (int u : raw_terms) {
            if (u < 0 || u == zero_node_ || nodes_[u].mask.empty()) continue;
            terms.push_back(by_mask_.at(nodes_[u].mask));
        }
        std::sort(terms.begin(), terms.end());
        std::size_t write = 0;
        for (std::size_t i = 0; i < terms.size();) {
            if (i + 1 < terms.size() && terms[i] == terms[i + 1]) {
                i += 2;
            } else {
                terms[write++] = terms[i++];
            }
        }
        terms.resize(write);
        require(!terms.empty(), "nonzero target reduced to zero terms");

        std::uint64_t load = 0;
        for (int u : terms) {
            const int d = nodes_[u].depth;
            if (d > options_.max_depth) return false;
            if (!try_add_weight(load, kraft_weight(d, options_.max_depth), budget_)) return false;
        }

        if (terms.size() == 1) {
            mark_solved(t, terms.front());
            return true;
        }

        const int sz = static_cast<int>(terms.size());
        if (sz > min_sz_[t] + options_.thresh) return false;

        bool min_set_changed = false;
        if (sz < min_sz_[t]) {
            min_sz_[t] = sz;
            auto &vec = reps_[t];
            vec.erase(std::remove_if(vec.begin(), vec.end(),
                                     [&](const Rep &r) {
                                         return static_cast<int>(r.terms.size()) >
                                                min_sz_[t] + options_.thresh;
                                     }),
                      vec.end());
            min_set_changed = true;
        }

        auto &vec = reps_[t];
        for (auto &existing : vec) {
            if (existing.terms == terms) {
                if (load < existing.load) existing.load = load;
                if (min_set_changed) sync_target(t);
                return false;
            }
        }

        vec.push_back({std::move(terms), load});
        if (sz == min_sz_[t]) min_set_changed = true;
        if (static_cast<int>(vec.size()) > options_.max_reps) {
            auto min_load_it = std::min_element(vec.begin(), vec.end(),
                                                [](const Rep &x, const Rep &y) {
                                                    if (x.load != y.load) return x.load < y.load;
                                                    if (x.terms.size() != y.terms.size())
                                                        return x.terms.size() < y.terms.size();
                                                    return x.terms < y.terms;
                                                });
            std::iter_swap(vec.begin(), min_load_it);
            std::sort(vec.begin() + 1, vec.end(), [](const Rep &x, const Rep &y) {
                if (x.terms.size() != y.terms.size()) return x.terms.size() < y.terms.size();
                if (x.load != y.load) return x.load < y.load;
                return x.terms < y.terms;
            });
            vec.resize(static_cast<std::size_t>(options_.max_reps));
            min_set_changed = true;
        }
        if (min_set_changed) {
            sync_target(t);
            if (from_residual) mark_zero_dirty_full(t);
        }
        return true;
    }

    std::vector<int> targets_in_intersection(int a, int b) const {
        std::vector<int> out;
        for (int w = 0; w < words_; ++w) {
            std::uint64_t bits = col_[a][w] & col_[b][w];
            while (bits) {
                out.push_back((w << 6) + __builtin_ctzll(bits));
                bits &= bits - 1;
            }
        }
        return out;
    }

    std::vector<int> targets_in_column(int a) const {
        std::vector<int> out;
        for (int w = 0; w < words_; ++w) {
            std::uint64_t bits = col_[a][w];
            while (bits) {
                out.push_back((w << 6) + __builtin_ctzll(bits));
                bits &= bits - 1;
            }
        }
        return out;
    }

    void upgrade_superseded_in_target(int t, int superseded, int id, int d_new) {
        if (solved_[t]) return;
        const std::uint64_t delta_down =
            kraft_weight(nodes_[superseded].depth, options_.max_depth) -
            kraft_weight(d_new, options_.max_depth);
        bool touched = false;
        auto &vec = reps_[t];
        for (auto &rep : vec) {
            auto it = std::lower_bound(rep.terms.begin(), rep.terms.end(), superseded);
            if (it == rep.terms.end() || *it != superseded) continue;
            *it = id;
            std::sort(rep.terms.begin(), rep.terms.end());
            rep.load -= delta_down;
            touched = true;
        }
        if (!touched) return;
        // Deduplicate reps in case two distinct reps became identical after upgrade.
        for (std::size_t i = 0; i < vec.size(); ++i) {
            for (std::size_t j = i + 1; j < vec.size();) {
                if (vec[i].terms == vec[j].terms) {
                    vec[i].load = std::min(vec[i].load, vec[j].load);
                    vec.erase(vec.begin() + static_cast<std::ptrdiff_t>(j));
                } else {
                    ++j;
                }
            }
        }
        if (use_index_) {
            sync_target(t);
            mark_zero_dirty_term(t, id);
        }
    }

    int add_node(int a, int b, bool run_nstart_residual) {
        BitMask mask = nodes_[a].mask ^ nodes_[b].mask;
        if (mask.empty()) return -1;
        const int d_new = 1 + std::max(nodes_[a].depth, nodes_[b].depth);
        require(d_new <= options_.max_depth, "dxsets node exceeded max_depth");

        int id = lookup_node(by_mask_, mask);
        bool newly_created = false;
        int superseded = -1;
        if (id < 0 || d_new < nodes_[id].depth) {
            superseded = id;
            id = static_cast<int>(nodes_.size());
            if (superseded >= 0) canonical_[superseded] = 0;
            by_mask_[mask] = id;
            push_node_record(mask, d_new, a, b);
            newly_created = true;
        }

        // Update A: exact target completion.
        auto target_it = target_by_mask_.find(mask);
        if (target_it != target_by_mask_.end()) {
            const int t = target_it->second;
            if (!solved_[t]) mark_solved(t, id);
        }

        // Update B1: upgrade superseded references in-place.
        if (superseded >= 0) {
            const std::vector<int> sup_targets =
                (use_index_ && options_.thresh == 0) ? targets_in_column(superseded) : active_;
            for (int t : sup_targets)
                upgrade_superseded_in_target(t, superseded, id, d_new);
        }

        // Update B2: direct (a, b) -> id substitution.
        {
            const std::vector<int> direct_targets =
                (use_index_ && options_.thresh == 0) ? targets_in_intersection(a, b) : active_;
            for (int t : direct_targets) {
                if (solved_[t]) continue;
                const std::vector<Rep> rep_snap = reps_[t];
                for (const auto &rep : rep_snap) {
                    if (solved_[t]) break;
                    if (std::binary_search(rep.terms.begin(), rep.terms.end(), a) &&
                        std::binary_search(rep.terms.begin(), rep.terms.end(), b)) {
                        std::vector<int> next;
                        next.reserve(rep.terms.size() - 1);
                        for (int u : rep.terms)
                            if (u != a && u != b) next.push_back(u);
                        next.push_back(id);
                        if (normalize_and_insert(t, std::move(next), false) && !solved_[t])
                            mark_zero_dirty_term(t, id);
                    }
                }
            }
        }

        // Update B3: O(gate_count) exact alternate-pair substitution for mask.
        if (newly_created) {
            const int mask_w = node_weight_[id];
            if (mask_w == 2) {
                const auto bits = mask_bits(mask);
                if (bits.size() == 2) {
                    const int b0 = bits[0];
                    const int b1 = bits[1];
                    if (b0 < inputs_ && b1 < inputs_ &&
                        !(b0 == a && b1 == b) && !(b0 == b && b1 == a)) {
                        const std::vector<int> alt2_targets =
                            (use_index_ && options_.thresh == 0)
                                ? targets_in_intersection(b0, b1)
                                : active_;
                        for (int t : alt2_targets) {
                            if (solved_[t]) continue;
                            const std::vector<Rep> rep_snap = reps_[t];
                            for (const auto &rep : rep_snap) {
                                if (solved_[t]) break;
                                if (std::binary_search(rep.terms.begin(), rep.terms.end(), b0) &&
                                    std::binary_search(rep.terms.begin(), rep.terms.end(), b1)) {
                                    std::vector<int> next;
                                    next.reserve(rep.terms.size() - 1);
                                    for (int w : rep.terms)
                                        if (w != b0 && w != b1) next.push_back(w);
                                    next.push_back(id);
                                    if (normalize_and_insert(t, std::move(next), false) &&
                                        !solved_[t]) {
                                        mark_zero_dirty_term(t, id);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if (static_cast<int>(nodes_.size()) > inputs_ + 2 && options_.max_depth > 0) {
                const int max_rep_w =
                    max_weight_at_or_below_[static_cast<std::size_t>(options_.max_depth - 1)];
                std::vector<int> active_snap = active_;
                for (int t : active_snap) {
                    if (solved_[t]) continue;
                    const std::vector<Rep> rep_snap = reps_[t];
                    for (const auto &rep : rep_snap) {
                        if (solved_[t]) break;
                        if (rep.terms.empty() || rep.terms.back() <= inputs_) continue;
                        auto git = std::lower_bound(rep.terms.begin(), rep.terms.end(), inputs_ + 1);
                        for (; git != rep.terms.end(); ++git) {
                            const int g = *git;
                            if (std::abs(node_weight_[g] - mask_w) > max_rep_w) continue;
                            if (xor_popcount(nodes_[g].mask, mask) > max_rep_w) continue;
                            const int other = lookup_node(by_mask_, nodes_[g].mask ^ mask);
                            if (other < 0 || other == g) continue;
                            if (other > inputs_ && g > other) continue;
                            if ((g == a && other == b) || (g == b && other == a)) continue;
                            if (!std::binary_search(rep.terms.begin(), rep.terms.end(), other))
                                continue;
                            std::vector<int> next;
                            next.reserve(rep.terms.size() - 1);
                            for (int w : rep.terms)
                                if (w != g && w != other) next.push_back(w);
                            next.push_back(id);
                            if (normalize_and_insert(t, std::move(next), false) && !solved_[t])
                                mark_zero_dirty_term(t, id);
                            if (solved_[t]) break;
                        }
                    }
                }
            }
        }

        // Update C: GF(2) residual discovery (only when newly created and depth < max_depth).
        if (newly_created && nodes_[id].depth < options_.max_depth) {
            const std::uint64_t w_id = kraft_weight(nodes_[id].depth, options_.max_depth);
            const std::uint64_t slack1 = budget_ - w_id;
            const int mask_w = node_weight_[id];
            const int max_u_w = max_weight_for_slack(slack1);
            std::vector<int> active_snap = active_;

            // Exact 2-node Find_Two hash lookup (always enabled, including probes).
            for (int t : active_snap) {
                if (solved_[t]) continue;
                if (target_weight_[t] > max_u_w + mask_w) continue;
                const int pc1 = xor_popcount(unique_targets_[t], mask);
                if (pc1 > max_u_w) continue;
                const BitMask rem1 = unique_targets_[t] ^ mask;
                const int u = lookup_node(by_mask_, rem1);
                if (u >= 0 && u != id) {
                    const std::uint64_t wu = kraft_weight(nodes_[u].depth, options_.max_depth);
                    if (wu <= slack1) normalize_and_insert(t, {id, u}, true);
                }
            }

            if (run_nstart_residual && options_.nstart >= 1) {
                for (int t : active_snap) {
                    if (solved_[t]) continue;
                    const BitMask rem1 = unique_targets_[t] ^ mask;
                    const int pc1 = rem1.count();
                    if (1 + pc1 <= min_sz_[t] + options_.thresh &&
                        static_cast<std::uint64_t>(pc1) <= slack1) {
                        std::vector<int> cand = mask_bits(rem1);
                        cand.push_back(id);
                        normalize_and_insert(t, std::move(cand), true);
                    }

                    if (options_.greedy_residual && !solved_[t]) {
                        std::vector<int> chosen = {id};
                        BitMask cur_rem = rem1;
                        std::uint64_t cur_load = w_id;
                        int cur_pc = pc1;
                        for (int step = 0; step < 6 && cur_pc >= 2 && cur_load < budget_; ++step) {
                            if (cur_pc <= max_node_weight_) {
                                const int w_exact = lookup_node(by_mask_, cur_rem);
                                if (w_exact >= 0) {
                                    const std::uint64_t we =
                                        kraft_weight(nodes_[w_exact].depth, options_.max_depth);
                                    if (we <= budget_ - cur_load) {
                                        chosen.push_back(w_exact);
                                        normalize_and_insert(t, chosen, true);
                                        break;
                                    }
                                }
                            }
                            int best_v = -1;
                            int best_pc = cur_pc - 1;
                            int best_depth = std::numeric_limits<int>::max();
                            for (int v : usable_nodes_) {
                                if (!canonical_[v] || v == id) continue;
                                if (std::find(chosen.begin(), chosen.end(), v) != chosen.end())
                                    continue;
                                const int dv = nodes_[v].depth;
                                const std::uint64_t wv = kraft_weight(dv, options_.max_depth);
                                if (wv > budget_ - cur_load) continue;
                                const int new_pc = xor_popcount(cur_rem, nodes_[v].mask);
                                if (new_pc > cur_pc - 2) continue;
                                if (static_cast<std::uint64_t>(new_pc) > budget_ - cur_load - wv)
                                    continue;
                                if (new_pc < best_pc || (new_pc == best_pc && dv < best_depth)) {
                                    best_pc = new_pc;
                                    best_depth = dv;
                                    best_v = v;
                                }
                            }
                            if (best_v < 0) break;
                            chosen.push_back(best_v);
                            cur_rem ^= nodes_[best_v].mask;
                            cur_load += kraft_weight(best_depth, options_.max_depth);
                            cur_pc = best_pc;
                            if (static_cast<int>(chosen.size()) + cur_pc <=
                                min_sz_[t] + options_.thresh) {
                                std::vector<int> cand = chosen;
                                std::vector<int> tail = mask_bits(cur_rem);
                                cand.insert(cand.end(), tail.begin(), tail.end());
                                normalize_and_insert(t, std::move(cand), true);
                                if (solved_[t]) break;
                            }
                        }
                    }
                }
            }

            if (run_nstart_residual && options_.nstart >= 2) {
                for (int s1 : usable_nodes_) {
                    if (!canonical_[s1] || s1 == id) continue;
                    check_time(deadline_);
                    const std::uint64_t w1 = kraft_weight(nodes_[s1].depth, options_.max_depth);
                    if (w1 >= slack1) continue;
                    const std::uint64_t l2 = w_id + w1;
                    const std::uint64_t slack2 = budget_ - l2;
                    const BitMask m2 = mask ^ nodes_[s1].mask;
                    if (m2.empty()) continue;
                    const int m2_w = m2.count();

                    for (int t : active_snap) {
                        if (solved_[t]) continue;
                        const int diff2 = std::abs(target_weight_[t] - m2_w);
                        const bool maybe_sparse =
                            (static_cast<std::uint64_t>(diff2) <= slack2 &&
                             2 + diff2 <= min_sz_[t] + options_.thresh);
                        const bool maybe_lookup =
                            (min_sz_[t] + options_.thresh >= 3 && diff2 <= max_node_weight_);
                        if (!maybe_sparse && !maybe_lookup) continue;

                        const int pc2 = xor_popcount(unique_targets_[t], m2);
                        const bool want_sparse =
                            (static_cast<std::uint64_t>(pc2) <= slack2 &&
                             2 + pc2 <= min_sz_[t] + options_.thresh);
                        const bool want_lookup =
                            (min_sz_[t] + options_.thresh >= 3 && pc2 >= 2 &&
                             pc2 <= max_node_weight_);
                        if (!want_sparse && !want_lookup) continue;

                        const BitMask rem2 = unique_targets_[t] ^ m2;
                        if (want_sparse) {
                            std::vector<int> cand = mask_bits(rem2);
                            cand.push_back(id);
                            cand.push_back(s1);
                            normalize_and_insert(t, std::move(cand), true);
                        }
                        if (!solved_[t] && want_lookup) {
                            const int u = lookup_node(by_mask_, rem2);
                            if (u >= 0 && u != id && u != s1 &&
                                kraft_weight(nodes_[u].depth, options_.max_depth) <= slack2) {
                                normalize_and_insert(t, {id, s1, u}, true);
                            }
                        }
                    }
                }
            }

            if (run_nstart_residual && options_.nstart >= 3) {
                const std::size_t nu = usable_nodes_.size();
                for (std::size_t i1 = 0; i1 < nu; ++i1) {
                    const int s1 = usable_nodes_[i1];
                    if (!canonical_[s1] || s1 == id) continue;
                    check_time(deadline_);
                    const std::uint64_t w1 = kraft_weight(nodes_[s1].depth, options_.max_depth);
                    if (w1 >= slack1) continue;
                    const std::uint64_t l2 = w_id + w1;
                    const std::uint64_t slack2 = budget_ - l2;
                    const BitMask m2 = mask ^ nodes_[s1].mask;

                    for (std::size_t i2 = 0; i2 < i1; ++i2) {
                        const int s2 = usable_nodes_[i2];
                        if (!canonical_[s2] || s2 == id) continue;
                        const std::uint64_t w2 =
                            kraft_weight(nodes_[s2].depth, options_.max_depth);
                        if (w2 >= slack2) continue;
                        const std::uint64_t l3 = l2 + w2;
                        const std::uint64_t slack3 = budget_ - l3;
                        const BitMask m3 = m2 ^ nodes_[s2].mask;
                        if (m3.empty()) continue;
                        const int m3_w = m3.count();

                        for (int t : active_snap) {
                            if (solved_[t]) continue;
                            const int diff3 = std::abs(target_weight_[t] - m3_w);
                            const bool maybe_sparse =
                                (static_cast<std::uint64_t>(diff3) <= slack3 &&
                                 3 + diff3 <= min_sz_[t] + options_.thresh);
                            const bool maybe_lookup =
                                (min_sz_[t] + options_.thresh >= 4 && diff3 <= max_node_weight_);
                            if (!maybe_sparse && !maybe_lookup) continue;

                            const int pc3 = xor_popcount(unique_targets_[t], m3);
                            const bool want_sparse =
                                (static_cast<std::uint64_t>(pc3) <= slack3 &&
                                 3 + pc3 <= min_sz_[t] + options_.thresh);
                            const bool want_lookup =
                                (min_sz_[t] + options_.thresh >= 4 && pc3 >= 2 &&
                                 pc3 <= max_node_weight_);
                            if (!want_sparse && !want_lookup) continue;

                            const BitMask rem3 = unique_targets_[t] ^ m3;
                            if (want_sparse) {
                                std::vector<int> cand = mask_bits(rem3);
                                cand.push_back(id);
                                cand.push_back(s1);
                                cand.push_back(s2);
                                normalize_and_insert(t, std::move(cand), true);
                            }
                            if (!solved_[t] && want_lookup) {
                                const int u = lookup_node(by_mask_, rem3);
                                if (u >= 0 && u != id && u != s1 && u != s2 &&
                                    kraft_weight(nodes_[u].depth, options_.max_depth) <= slack3) {
                                    normalize_and_insert(t, {id, s1, s2, u}, true);
                                }
                            }
                        }
                    }
                }
            }

            if (id >= inputs_ + 1 && nodes_[id].depth <= options_.max_depth - 1)
                usable_nodes_.push_back(id);
        }
        return id;
    }

    bool run_find_two(bool run_nstart_residual, bool randomize_ties, SeedRandom &rng) {
        struct TwoMove {
            int target = -1;
            int a = -1;
            int b = -1;
            int depth = std::numeric_limits<int>::max();
        };
        std::vector<TwoMove> best_moves;
        int best_depth = std::numeric_limits<int>::max();
        for (int t : active_) {
            if (min_sz_[t] != 2) continue;
            for (const auto &rep : reps_[t]) {
                if (rep.terms.size() != 2) continue;
                const int a = rep.terms[0];
                const int b = rep.terms[1];
                const int d = 1 + std::max(nodes_[a].depth, nodes_[b].depth);
                if (d > options_.max_depth) continue;
                if (d < best_depth) {
                    best_depth = d;
                    best_moves.clear();
                }
                if (d == best_depth) best_moves.push_back({t, a, b, d});
            }
        }
        if (best_moves.empty()) return false;
        std::sort(best_moves.begin(), best_moves.end(), [](const TwoMove &x, const TwoMove &y) {
            return std::tie(x.target, x.a, x.b) < std::tie(y.target, y.a, y.b);
        });
        std::size_t pick = 0;
        if (randomize_ties && best_moves.size() > 1) pick = rng.below(best_moves.size());
        add_node(best_moves[pick].a, best_moves[pick].b, run_nstart_residual);
        return true;
    }

    bool run_zero_xor_reductions() {
        if (!use_index_) return false;
        bool improved = false;
        std::vector<int> list = std::move(zero_dirty_list_);
        zero_dirty_list_.clear();
        for (int t : list) zero_in_dirty_list_[t] = 0;

        for (int t : list) {
            const bool full = (zero_dirty_full_[t] != 0);
            zero_dirty_full_[t] = 0;
            std::vector<int> dirty_terms = std::move(zero_dirty_terms_[t]);
            zero_dirty_terms_[t].clear();
            if (solved_[t]) continue;

            if (!full) {
                std::sort(dirty_terms.begin(), dirty_terms.end());
                dirty_terms.erase(std::unique(dirty_terms.begin(), dirty_terms.end()),
                                  dirty_terms.end());
            }

            const std::vector<Rep> rep_snap = reps_[t];
            for (const auto &rep : rep_snap) {
                if (solved_[t]) break;
                if (static_cast<int>(rep.terms.size()) != min_sz_[t]) continue;
                if (full) {
                    for (std::size_t i = 0; i + 1 < rep.terms.size(); ++i) {
                        const int u = rep.terms[i];
                        for (std::size_t j = i + 1; j < rep.terms.size(); ++j) {
                            const int v = rep.terms[j];
                            const int d_uv = 1 + std::max(nodes_[u].depth, nodes_[v].depth);
                            const int e = lookup_node(by_mask_, nodes_[u].mask ^ nodes_[v].mask);
                            if (e < 0 || nodes_[e].depth > d_uv) continue;
                            std::vector<int> next;
                            next.reserve(rep.terms.size() - 1);
                            for (int w : rep.terms)
                                if (w != u && w != v) next.push_back(w);
                            next.push_back(e);
                            const int before_sz = min_sz_[t];
                            const bool inserted = normalize_and_insert(t, std::move(next), false);
                            if (!solved_[t]) mark_zero_dirty_term(t, e);
                            if (inserted && (solved_[t] || min_sz_[t] < before_sz))
                                improved = true;
                            if (solved_[t] || min_sz_[t] < before_sz) break;
                        }
                        if (solved_[t]) break;
                    }
                } else {
                    for (int u : dirty_terms) {
                        if (solved_[t]) break;
                        if (!std::binary_search(rep.terms.begin(), rep.terms.end(), u)) continue;
                        for (int v : rep.terms) {
                            if (v == u) continue;
                            const int d_uv = 1 + std::max(nodes_[u].depth, nodes_[v].depth);
                            const int e = lookup_node(by_mask_, nodes_[u].mask ^ nodes_[v].mask);
                            if (e < 0 || nodes_[e].depth > d_uv) continue;
                            std::vector<int> next;
                            next.reserve(rep.terms.size() - 1);
                            for (int w : rep.terms)
                                if (w != u && w != v) next.push_back(w);
                            next.push_back(e);
                            const int before_sz = min_sz_[t];
                            const bool inserted = normalize_and_insert(t, std::move(next), false);
                            if (!solved_[t]) mark_zero_dirty_term(t, e);
                            if (inserted && (solved_[t] || min_sz_[t] < before_sz))
                                improved = true;
                            if (solved_[t] || min_sz_[t] < before_sz) break;
                        }
                    }
                }
            }
        }
        return improved;
    }

    RankedCandidate eval_pair(int a, int b, int d_pair,
                              const std::vector<std::uint64_t> &min_mask) const {
        if (a > b) std::swap(a, b);
        RankedCandidate rc;
        rc.left = a;
        rc.right = b;
        rc.depth = d_pair;
        rc.feas_mask.assign(static_cast<std::size_t>(words_), 0);

        const std::uint64_t wu = kraft_weight(nodes_[a].depth, options_.max_depth);
        const std::uint64_t wv = kraft_weight(nodes_[b].depth, options_.max_depth);
        const std::uint64_t wp = kraft_weight(d_pair, options_.max_depth);
        const std::uint64_t inc = wp - wu - wv;

        for (int w = 0; w < words_; ++w) {
            std::uint64_t bits = col_[a][w] & col_[b][w];
            while (bits) {
                const int lsb = __builtin_ctzll(bits);
                bits &= bits - 1;
                const int t = (w << 6) + lsb;
                if (solved_[t]) continue;
                const bool is_min = ((min_mask[w] >> lsb) & 1) != 0;
                const int only_idx = target_only_min_idx_[t];
                if (only_idx >= 0) {
                    const std::uint64_t load = reps_[t][only_idx].load;
                    if (inc > budget_ - load) continue;
                    const std::uint64_t next_load = load + inc;
                    const double tax =
                        inc > 0 ? static_cast<double>(inc) /
                                      static_cast<double>(budget_ - load + 1)
                                : 0.0;
                    const bool reusable = (next_load <= half_budget_);
                    rc.feas_mask[w] |= (std::uint64_t{1} << lsb);
                    ++rc.ew;
                    if (is_min) ++rc.min_sz_hits;
                    rc.kraft_tax += tax;
                    if (reusable) {
                        ++rc.reusable_ew;
                        if (is_min) ++rc.reusable_min_hits;
                    }
                } else {
                    const int msz = min_sz_[t];
                    bool hit = false;
                    double best_tax = std::numeric_limits<double>::infinity();
                    bool best_reusable = false;
                    for (const auto &rep : reps_[t]) {
                        if (static_cast<int>(rep.terms.size()) != msz) continue;
                        if (inc > budget_ - rep.load) continue;
                        if (!std::binary_search(rep.terms.begin(), rep.terms.end(), a) ||
                            !std::binary_search(rep.terms.begin(), rep.terms.end(), b)) {
                            continue;
                        }
                        const std::uint64_t next_load = rep.load + inc;
                        const double tax =
                            inc > 0 ? static_cast<double>(inc) /
                                          static_cast<double>(budget_ - rep.load + 1)
                                    : 0.0;
                        const bool reusable = (next_load <= half_budget_);
                        if (!hit) {
                            hit = true;
                            best_tax = tax;
                            best_reusable = reusable;
                        } else {
                            best_tax = std::min(best_tax, tax);
                            best_reusable = best_reusable || reusable;
                        }
                    }
                    if (hit) {
                        rc.feas_mask[w] |= (std::uint64_t{1} << lsb);
                        ++rc.ew;
                        if (is_min) ++rc.min_sz_hits;
                        rc.kraft_tax += best_tax;
                        if (best_reusable) {
                            ++rc.reusable_ew;
                            if (is_min) ++rc.reusable_min_hits;
                        }
                    }
                }
            }
        }
        return rc;
    }

    struct MinSummary {
        int min_sz_global = std::numeric_limits<int>::max();
        std::vector<int> min_targets;
        std::vector<std::uint64_t> min_mask;
        std::size_t min_pair_work = 0;
        std::size_t total_pair_work = 0;
    };

    MinSummary summarize_min_targets() const {
        MinSummary s;
        s.min_mask.assign(static_cast<std::size_t>(words_), 0);
        for (int t : active_) s.min_sz_global = std::min(s.min_sz_global, min_sz_[t]);
        for (int t : active_) {
            const bool is_min = (min_sz_[t] == s.min_sz_global);
            if (is_min) {
                s.min_targets.push_back(t);
                s.min_mask[t >> 6] |= (std::uint64_t{1} << (t & 63));
            }
            for (const auto &rep : reps_[t]) {
                if (static_cast<int>(rep.terms.size()) != min_sz_[t]) continue;
                const std::size_t n = rep.terms.size();
                if (n >= 2) {
                    const std::size_t pairs = (n * (n - 1)) / 2;
                    s.total_pair_work += pairs;
                    if (is_min) s.min_pair_work += pairs;
                }
            }
        }
        return s;
    }

    template <class BetterFn>
    static void insert_top_k(std::vector<RankedCandidate> &top_k, RankedCandidate rc,
                             std::size_t k, BetterFn better) {
        if (rc.ew <= 0) return;
        if (top_k.size() == k && !better(rc, top_k.back())) return;
        top_k.push_back(std::move(rc));
        std::sort(top_k.begin(), top_k.end(), better);
        if (top_k.size() > k) top_k.resize(k);
    }

    template <class BetterFn>
    void scan_targets_top_k(const std::vector<int> &target_list, const MinSummary &ms,
                            std::size_t k, BetterFn better, bool require_reusable_tier,
                            std::unordered_set<std::uint64_t> &seen_pairs,
                            std::vector<RankedCandidate> &top_k) const {
        auto tier_filled = [&]() {
            if (top_k.size() < k) return false;
            const auto &w = top_k.back();
            return require_reusable_tier ? (w.reusable_min_hits > 0) : (w.min_sz_hits > 0);
        };
        for (int t : target_list) {
            const int msz = min_sz_[t];
            for (const auto &rep : reps_[t]) {
                if (static_cast<int>(rep.terms.size()) != msz) continue;
                const std::size_t n = rep.terms.size();
                for (std::size_t i = 0; i + 1 < n; ++i) {
                    const int u = rep.terms[i];
                    const int du = nodes_[u].depth;
                    const std::uint64_t wu = kraft_weight(du, options_.max_depth);
                    for (std::size_t j = i + 1; j < n; ++j) {
                        const int v = rep.terms[j];
                        const int dv = nodes_[v].depth;
                        const int d_pair = 1 + std::max(du, dv);
                        if (d_pair >= options_.max_depth) continue;
                        const std::uint64_t wp = kraft_weight(d_pair, options_.max_depth);
                        const std::uint64_t next_load = rep.load - wu - kraft_weight(dv, options_.max_depth) + wp;
                        if (next_load > budget_) continue;
                        const int a = std::min(u, v);
                        const int b = std::max(u, v);
                        const std::uint64_t key =
                            (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint64_t>(b);
                        if (!seen_pairs.insert(key).second) continue;
                        if (tier_filled() && col_intersect_popcount(a, b) < top_k.back().ew)
                            continue;
                        insert_top_k(top_k, eval_pair(a, b, d_pair, ms.min_mask), k, better);
                    }
                }
            }
        }
    }

    template <class BetterFn>
    std::vector<RankedCandidate> collect_top_k_uber(const MinSummary &ms, std::size_t k,
                                                    bool shallow_priority, BetterFn better) {
        std::vector<RankedCandidate> top_k;
        std::unordered_set<std::uint64_t> seen_pairs;

        auto tier_filled = [&]() {
            if (top_k.size() < k) return false;
            const auto &w = top_k.back();
            return shallow_priority ? (w.reusable_min_hits > 0) : (w.min_sz_hits > 0);
        };

        if (ms.min_pair_work <= 4096) {
            scan_targets_top_k(ms.min_targets, ms, k, better, shallow_priority, seen_pairs, top_k);
        }

        if (!tier_filled() || ms.min_pair_work > 4096) {
            flush_dirty_columns();
            std::vector<PqPair> restore;
            while (!pq_.empty()) {
                if (tier_filled() && pq_.top().support < top_k.back().ew) break;
                PqPair p = pq_.top();
                pq_.pop();
                if (col_gen_[p.left] != p.gen_a || col_gen_[p.right] != p.gen_b) continue;
                const int raw = col_intersect_popcount(p.left, p.right);
                if (raw < 2) continue;
                if (raw < p.support) {
                    p.support = raw;
                    pq_.push(p);
                    continue;
                }
                restore.push_back(p);
                const std::uint64_t key =
                    (static_cast<std::uint64_t>(p.left) << 32) |
                    static_cast<std::uint64_t>(p.right);
                if (!seen_pairs.insert(key).second) continue;
                insert_top_k(top_k, eval_pair(p.left, p.right, p.depth, ms.min_mask), k, better);
            }
            for (const auto &p : restore) pq_.push(p);

            if (!tier_filled()) {
                scan_targets_top_k(ms.min_targets, ms, k, better, shallow_priority, seen_pairs,
                                   top_k);
            }
        }

        if (top_k.empty()) {
            // Rare fallback if no min-target pair was Kraft-feasible under max_depth - 1.
            scan_targets_top_k(active_, ms, k, better, false, seen_pairs, top_k);
        }
        return top_k;
    }

    struct ExistingCache {
        const DxsetsState &state;
        const MinSummary &ms;
        std::vector<PqPair> deferred;
        std::vector<std::vector<CachedPair>> by_ew;
        int loaded_floor_ew = std::numeric_limits<int>::max();

        ExistingCache(const DxsetsState &st, const MinSummary &summary)
            : state(st), ms(summary) {}

        CachedPair make_cached(int a, int b, int depth) const {
            CachedPair cp;
            cp.left = a;
            cp.right = b;
            cp.depth = depth;
            cp.feas_mask.assign(static_cast<std::size_t>(state.words_), 0);
            const std::uint64_t wu = state.kraft_weight_of(a);
            const std::uint64_t wv = state.kraft_weight_of(b);
            const std::uint64_t wp = state.kraft_weight_of_depth(depth);
            cp.inc = wp - wu - wv;

            for (int w = 0; w < state.words_; ++w) {
                std::uint64_t bits = state.col_[a][w] & state.col_[b][w];
                while (bits) {
                    const int lsb = __builtin_ctzll(bits);
                    bits &= bits - 1;
                    const int t = (w << 6) + lsb;
                    if (state.solved_[t]) continue;
                    const int only_idx = state.target_only_min_idx_[t];
                    if (only_idx >= 0) {
                        if (cp.inc <= state.budget_ - state.reps_[t][only_idx].load) {
                            cp.feas_mask[w] |= (std::uint64_t{1} << lsb);
                            ++cp.ew;
                        }
                    } else {
                        const int msz = state.min_sz_[t];
                        for (const auto &rep : state.reps_[t]) {
                            if (static_cast<int>(rep.terms.size()) != msz) continue;
                            if (cp.inc <= state.budget_ - rep.load &&
                                std::binary_search(rep.terms.begin(), rep.terms.end(), a) &&
                                std::binary_search(rep.terms.begin(), rep.terms.end(), b)) {
                                cp.feas_mask[w] |= (std::uint64_t{1} << lsb);
                                cp.multi_rep_targets.push_back(t);
                                ++cp.ew;
                                break;
                            }
                        }
                    }
                }
            }
            return cp;
        }

        void store_cp(CachedPair cp) {
            if (cp.ew < 2) return;
            if (static_cast<std::size_t>(cp.ew) >= by_ew.size())
                by_ew.resize(static_cast<std::size_t>(cp.ew) + 1);
            by_ew[static_cast<std::size_t>(cp.ew)].push_back(std::move(cp));
        }

        int find_max_ew() {
            int best_ew = 0;
            while (!state.pq_.empty() && state.pq_.top().support >= 2 &&
                   state.pq_.top().support >= best_ew) {
                PqPair p = state.pq_.top();
                state.pq_.pop();
                if (state.col_gen_[p.left] != p.gen_a || state.col_gen_[p.right] != p.gen_b)
                    continue;
                const int raw = state.col_intersect_popcount(p.left, p.right);
                if (raw < 2) continue;
                if (raw < p.support) {
                    p.support = raw;
                    state.pq_.push(p);
                    continue;
                }
                deferred.push_back(p);
                CachedPair cp = make_cached(p.left, p.right, p.depth);
                best_ew = std::max(best_ew, cp.ew);
                store_cp(std::move(cp));
            }
            loaded_floor_ew =
                state.pq_.empty() ? 2 : std::max(2, state.pq_.top().support + 1);
            return best_ew;
        }

        void extract_down_to(int target_lvl) {
            if (loaded_floor_ew <= target_lvl) return;
            while (!state.pq_.empty() && state.pq_.top().support >= target_lvl) {
                PqPair p = state.pq_.top();
                state.pq_.pop();
                if (state.col_gen_[p.left] != p.gen_a || state.col_gen_[p.right] != p.gen_b)
                    continue;
                const int raw = state.col_intersect_popcount(p.left, p.right);
                if (raw < 2) continue;
                if (raw < p.support) {
                    p.support = raw;
                    state.pq_.push(p);
                    continue;
                }
                deferred.push_back(p);
                store_cp(make_cached(p.left, p.right, p.depth));
            }
            loaded_floor_ew = std::min(
                loaded_floor_ew,
                state.pq_.empty() ? 2 : std::max(2, state.pq_.top().support + 1));
        }

        void restore_pq() {
            for (const auto &p : deferred) state.pq_.push(p);
            deferred.clear();
        }
    };

    std::uint64_t kraft_weight_of(int node) const {
        return kraft_weight(nodes_[node].depth, options_.max_depth);
    }

    std::uint64_t kraft_weight_of_depth(int d) const {
        return kraft_weight(d, options_.max_depth);
    }

    bool probe_triggers_fallback(const RankedCandidate &rc, const BitMask &mask) const {
        const int ca = rc.left;
        const int cb = rc.right;

        // 0. Route any cross-pair mask-merged candidate directly to exact simulation.
        for (int w = 0; w < words_; ++w) {
            if ((rc.feas_mask[w] & ~(col_[ca][w] & col_[cb][w])) != 0)
                return true;
        }

        // 1. Exact target completion or shallower producer upgrade.
        if (target_by_mask_.count(mask)) return true;
        const int existing = lookup_node(by_mask_, mask);
        if (existing >= 0 && nodes_[existing].depth > rc.depth) return true;

        // 2. Active size-3 target inside S_mask triggers Find_Two cascade.
        for (int w = 0; w < words_; ++w) {
            std::uint64_t bits = rc.feas_mask[w];
            while (bits) {
                const int t = (w << 6) + __builtin_ctzll(bits);
                bits &= bits - 1;
                if (min_sz_[t] <= 3) return true;
            }
        }

        // 3. When thresh > 0, check if (ca, cb) matches any non-min rep outside S_mask.
        if (options_.thresh > 0) {
            for (int t : active_) {
                if ((rc.feas_mask[t >> 6] >> (t & 63)) & 1) continue;
                for (const auto &rep : reps_[t]) {
                    if (static_cast<int>(rep.terms.size()) == min_sz_[t]) continue;
                    if (std::binary_search(rep.terms.begin(), rep.terms.end(), ca) &&
                        std::binary_search(rep.terms.begin(), rep.terms.end(), cb)) {
                        return true;
                    }
                }
            }
        }

        // 4. Find_Two 2-node hash lookup triggered by the new mask.
        const std::uint64_t w_new = kraft_weight_of_depth(rc.depth);
        const std::uint64_t slack1 = budget_ - w_new;
        const int mask_w = mask.count();
        const int max_u_w = max_weight_for_slack(slack1);
        for (int t : active_) {
            if (target_weight_[t] > max_u_w + mask_w) continue;
            const int pc1 = xor_popcount(unique_targets_[t], mask);
            if (pc1 > max_u_w) continue;
            const BitMask rem1 = unique_targets_[t] ^ mask;
            const int u = lookup_node(by_mask_, rem1);
            if (u >= 0 && kraft_weight_of(u) <= slack1) return true;
        }

        // 5. Alternate pair substitution outside S_mask.
        if (mask_w == 2) {
            const auto bits = mask_bits(mask);
            if (bits.size() == 2 && bits[0] < inputs_ && bits[1] < inputs_) {
                for (int w = 0; w < words_; ++w) {
                    if ((col_[bits[0]][w] & col_[bits[1]][w] & ~rc.feas_mask[w]) != 0)
                        return true;
                }
            }
        }
        const int n_nodes = static_cast<int>(nodes_.size());
        if (n_nodes <= 512 && options_.max_depth > 0) {
            const int max_rep_w =
                max_weight_at_or_below_[static_cast<std::size_t>(options_.max_depth - 1)];
            for (int g = inputs_ + 1; g < n_nodes; ++g) {
                if (col_pop_[g] == 0) continue;
                if (std::abs(node_weight_[g] - mask_w) > max_rep_w) continue;
                if (xor_popcount(nodes_[g].mask, mask) > max_rep_w) continue;
                const int other = lookup_node(by_mask_, nodes_[g].mask ^ mask);
                if (other < 0 || other == g || col_pop_[other] == 0) continue;
                if ((g == ca && other == cb) || (g == cb && other == ca)) continue;
                for (int w = 0; w < words_; ++w) {
                    if ((col_[g][w] & col_[other][w] & ~rc.feas_mask[w]) != 0)
                        return true;
                }
            }
        }
        return false;
    }

    static bool post_rep_contains(const std::vector<Rep> &reps, int msz, int ca, int cb,
                                  int x, int y, std::uint64_t inc_cand,
                                  std::uint64_t inc_pair, std::uint64_t budget) {
        for (const auto &rep : reps) {
            if (static_cast<int>(rep.terms.size()) != msz) continue;
            if (rep.load + inc_cand > budget || inc_pair > budget - (rep.load + inc_cand))
                continue;
            if (std::binary_search(rep.terms.begin(), rep.terms.end(), ca) &&
                std::binary_search(rep.terms.begin(), rep.terms.end(), cb) &&
                std::binary_search(rep.terms.begin(), rep.terms.end(), x) &&
                std::binary_search(rep.terms.begin(), rep.terms.end(), y)) {
                return true;
            }
        }
        return false;
    }

    std::pair<int, int> count_singleton_post_pairs(const RankedCandidate &rc,
                                                   std::uint64_t inc_cand) const {
        const int ca = rc.left;
        const int cb = rc.right;
        const int d_new = rc.depth;
        const std::uint64_t w_new = kraft_weight_of_depth(d_new);
        std::unordered_set<std::uint64_t> pairs;
        const int new_id = static_cast<int>(nodes_.size());

        auto record_pair = [&](int p, int q) {
            if (p > q) std::swap(p, q);
            pairs.insert((static_cast<std::uint64_t>(p) << 32) | static_cast<std::uint64_t>(q));
        };

        for (int t : active_) {
            const bool in_s = ((rc.feas_mask[t >> 6] >> (t & 63)) & 1) != 0;
            const int msz = min_sz_[t];
            for (const auto &rep : reps_[t]) {
                if (static_cast<int>(rep.terms.size()) != msz) continue;
                if (in_s) {
                    if (rep.load + inc_cand > budget_ ||
                        !std::binary_search(rep.terms.begin(), rep.terms.end(), ca) ||
                        !std::binary_search(rep.terms.begin(), rep.terms.end(), cb)) {
                        continue;
                    }
                    const std::uint64_t post_load = rep.load + inc_cand;
                    std::vector<int> post_terms;
                    post_terms.reserve(rep.terms.size() - 1);
                    for (int u : rep.terms)
                        if (u != ca && u != cb) post_terms.push_back(u);
                    post_terms.push_back(new_id);
                    for (std::size_t i = 0; i + 1 < post_terms.size(); ++i) {
                        const int u = post_terms[i];
                        const int du = (u == new_id) ? d_new : nodes_[u].depth;
                        const std::uint64_t wu = (u == new_id) ? w_new : kraft_weight_of(u);
                        for (std::size_t j = i + 1; j < post_terms.size(); ++j) {
                            const int v = post_terms[j];
                            const int dv = (v == new_id) ? d_new : nodes_[v].depth;
                            const int d_uv = 1 + std::max(du, dv);
                            if (d_uv >= options_.max_depth) continue;
                            const std::uint64_t wv = (v == new_id) ? w_new : kraft_weight_of(v);
                            const std::uint64_t inc_uv = kraft_weight_of_depth(d_uv) - wu - wv;
                            if (inc_uv <= budget_ - post_load) record_pair(u, v);
                        }
                    }
                } else {
                    for (std::size_t i = 0; i + 1 < rep.terms.size(); ++i) {
                        const int u = rep.terms[i];
                        const int du = nodes_[u].depth;
                        const std::uint64_t wu = kraft_weight_of(u);
                        for (std::size_t j = i + 1; j < rep.terms.size(); ++j) {
                            const int v = rep.terms[j];
                            const int d_uv = 1 + std::max(du, nodes_[v].depth);
                            if (d_uv >= options_.max_depth) continue;
                            const std::uint64_t inc_uv =
                                kraft_weight_of_depth(d_uv) - wu - kraft_weight_of(v);
                            if (inc_uv <= budget_ - rep.load) record_pair(u, v);
                        }
                    }
                }
            }
        }
        return pairs.empty() ? std::pair<int, int>{0, 0}
                             : std::pair<int, int>{1, static_cast<int>(pairs.size())};
    }

    std::pair<int, int> count_all_post_pairs_fallback() const {
        std::unordered_map<std::uint64_t, int> last_target;
        std::unordered_map<std::uint64_t, int> counts;
        std::vector<int> sorted = active_;
        std::sort(sorted.begin(), sorted.end());
        int max_ew = 0;
        int max_cnt = 0;
        for (int t : sorted) {
            const int msz = min_sz_[t];
            for (const auto &rep : reps_[t]) {
                if (static_cast<int>(rep.terms.size()) != msz) continue;
                for (std::size_t i = 0; i + 1 < rep.terms.size(); ++i) {
                    const int u = rep.terms[i];
                    const int du = nodes_[u].depth;
                    const std::uint64_t wu = kraft_weight_of(u);
                    for (std::size_t j = i + 1; j < rep.terms.size(); ++j) {
                        const int v = rep.terms[j];
                        const int d_uv = 1 + std::max(du, nodes_[v].depth);
                        if (d_uv >= options_.max_depth) continue;
                        const std::uint64_t inc_uv =
                            kraft_weight_of_depth(d_uv) - wu - kraft_weight_of(v);
                        if (inc_uv > budget_ - rep.load) continue;
                        const std::uint64_t key =
                            (static_cast<std::uint64_t>(u) << 32) | static_cast<std::uint64_t>(v);
                        auto it = last_target.find(key);
                        if (it == last_target.end() || it->second != t) {
                            last_target[key] = t;
                            const int c = ++counts[key];
                            if (c > max_ew) {
                                max_ew = c;
                                max_cnt = 1;
                            } else if (c == max_ew) {
                                ++max_cnt;
                            }
                        }
                    }
                }
            }
        }
        return {max_ew, max_cnt};
    }

    std::size_t active_pair_work() const {
        std::size_t work = 0;
        for (int t : active_) {
            const int msz = min_sz_[t];
            for (const auto &rep : reps_[t]) {
                if (static_cast<int>(rep.terms.size()) != msz) continue;
                const std::size_t n = rep.terms.size();
                if (n >= 2) work += (n * (n - 1)) / 2;
            }
        }
        return work;
    }

    std::pair<int, int> count_all_post_pairs_mask_fallback() const {
        struct CountEntry {
            int ew = 0;
            int last_target = -1;
        };
        std::unordered_map<BitMask, CountEntry, BitMaskHash> counts;
        std::vector<int> sorted = active_;
        std::sort(sorted.begin(), sorted.end());
        int max_ew = 0;
        int max_cnt = 0;
        for (int t : sorted) {
            const int msz = min_sz_[t];
            for (const auto &rep : reps_[t]) {
                if (static_cast<int>(rep.terms.size()) != msz) continue;
                for (std::size_t i = 0; i + 1 < rep.terms.size(); ++i) {
                    const int u = rep.terms[i];
                    const int du = nodes_[u].depth;
                    const std::uint64_t wu = kraft_weight_of(u);
                    for (std::size_t j = i + 1; j < rep.terms.size(); ++j) {
                        const int v = rep.terms[j];
                        const int d_uv = 1 + std::max(du, nodes_[v].depth);
                        if (d_uv >= options_.max_depth) continue;
                        const std::uint64_t inc_uv =
                            kraft_weight_of_depth(d_uv) - wu - kraft_weight_of(v);
                        if (inc_uv > budget_ - rep.load) continue;
                        const BitMask m = nodes_[u].mask ^ nodes_[v].mask;
                        auto &entry = counts[m];
                        if (entry.last_target != t) {
                            entry.last_target = t;
                            const int c = ++entry.ew;
                            if (c > max_ew) {
                                max_ew = c;
                                max_cnt = 1;
                            } else if (c == max_ew) {
                                ++max_cnt;
                            }
                        }
                    }
                }
            }
        }
        return {max_ew, max_cnt};
    }

    void probe_fallback(RankedCandidate &rc) const {
        DxsetsState sim = clone_lightweight();
        sim.add_node(rc.left, rc.right, false);
        SeedRandom dummy(1);
        while (!sim.active_.empty() && sim.run_find_two(false, false, dummy)) {
        }

        rc.solved_all = sim.active_.empty();
        rc.solved_count = static_cast<int>(active_.size() - sim.active_.size());
        int dist_drop = 0;
        std::int64_t sum_sq = 0;
        for (int t : active_) {
            const int old_sz = min_sz_[t];
            const int new_sz = sim.solved_[t] ? 1 : sim.min_sz_[t];
            dist_drop += (old_sz - new_sz);
            if (!sim.solved_[t]) {
                const std::int64_t rem = static_cast<std::int64_t>(new_sz - 1);
                sum_sq += rem * rem;
            }
        }
        rc.total_dist_drop = dist_drop;
        rc.neg_sum_sq = -sum_sq;

        if (!sim.active_.empty() && options_.policy == "mw_sq") {
            const auto next = sim.active_pair_work() <= 8192
                                  ? sim.count_all_post_pairs_mask_fallback()
                                  : sim.count_all_post_pairs_fallback();
            rc.next_max_ew = next.first;
            rc.next_max_ew_count = next.second;
        }
    }

    void probe_mwsq_differential(RankedCandidate &rc, ExistingCache &cache, int max_ew) const {
        const BitMask mask = nodes_[rc.left].mask ^ nodes_[rc.right].mask;
        if (probe_triggers_fallback(rc, mask)) {
            probe_fallback(rc);
            return;
        }

        rc.solved_all = false;
        rc.solved_count = 0;
        const int ca = rc.left;
        const int cb = rc.right;
        const int d_new = rc.depth;
        const std::uint64_t w_new = kraft_weight_of_depth(d_new);
        const std::uint64_t inc_cand = w_new - kraft_weight_of(ca) - kraft_weight_of(cb);

        int best_ew = 0;
        int best_cnt = 0;

        // Phase 1: brand-new pairs {new_node, z} across targets t in S_mask.
        if (d_new < options_.max_depth - 1) {
            if (probe_cnt_.size() < nodes_.size()) {
                probe_cnt_.resize(nodes_.size(), 0);
                probe_last_t_.resize(nodes_.size(), -1);
            }
            for (int w = 0; w < words_; ++w) {
                std::uint64_t bits = rc.feas_mask[w];
                while (bits) {
                    const int t = (w << 6) + __builtin_ctzll(bits);
                    bits &= bits - 1;
                    const int only_idx = target_only_min_idx_[t];
                    auto scan_rep_terms = [&](const Rep &rep) {
                        const std::uint64_t post_load = rep.load + inc_cand;
                        const std::uint64_t slack = budget_ - post_load;
                        for (int z : rep.terms) {
                            if (z == ca || z == cb) continue;
                            const int d_nz = 1 + std::max(d_new, nodes_[z].depth);
                            if (d_nz >= options_.max_depth) continue;
                            const std::uint64_t inc_nz =
                                kraft_weight_of_depth(d_nz) - w_new - kraft_weight_of(z);
                            if (inc_nz > slack) continue;
                            if (probe_last_t_[z] != t) {
                                probe_last_t_[z] = t;
                                if (probe_cnt_[z]++ == 0) probe_touched_.push_back(z);
                            }
                        }
                    };
                    if (only_idx >= 0) {
                        scan_rep_terms(reps_[t][only_idx]);
                    } else {
                        const int msz = min_sz_[t];
                        for (const auto &rep : reps_[t]) {
                            if (static_cast<int>(rep.terms.size()) != msz) continue;
                            if (inc_cand > budget_ - rep.load) continue;
                            if (!std::binary_search(rep.terms.begin(), rep.terms.end(), ca) ||
                                !std::binary_search(rep.terms.begin(), rep.terms.end(), cb)) {
                                continue;
                            }
                            scan_rep_terms(rep);
                        }
                    }
                }
            }
            for (int z : probe_touched_) {
                const int c = probe_cnt_[z];
                probe_cnt_[z] = 0;
                probe_last_t_[z] = -1;
                if (c >= 2) {
                    if (c > best_ew) {
                        best_ew = c;
                        best_cnt = 1;
                    } else if (c == best_ew) {
                        ++best_cnt;
                    }
                }
            }
            probe_touched_.clear();
        }

        // Phase 2: existing pairs scanned descending by level from cache.
        for (int lvl = max_ew; lvl >= 2; --lvl) {
            if (lvl < best_ew) break;
            cache.extract_down_to(lvl);
            if (static_cast<std::size_t>(lvl) >= cache.by_ew.size()) continue;
            for (const auto &ep : cache.by_ew[static_cast<std::size_t>(lvl)]) {
                if (ep.left == ca && ep.right == cb) continue;
                const bool shares = (ep.left == ca || ep.left == cb ||
                                     ep.right == ca || ep.right == cb);
                int post_ew = 0;
                if (shares) {
                    for (int w = 0; w < words_; ++w)
                        post_ew += __builtin_popcountll(ep.feas_mask[w] & ~rc.feas_mask[w]);
                } else {
                    int kept_outside = 0;
                    int overlap_s = 0;
                    for (int w = 0; w < words_; ++w) {
                        kept_outside += __builtin_popcountll(ep.feas_mask[w] & ~rc.feas_mask[w]);
                        overlap_s += __builtin_popcountll(ep.feas_mask[w] & rc.feas_mask[w]);
                    }
                    if (overlap_s == 0) {
                        post_ew = kept_outside;
                    } else if (inc_cand == 0 && ep.multi_rep_targets.empty()) {
                        post_ew = kept_outside + overlap_s;
                    } else {
                        post_ew = kept_outside;
                        for (int w = 0; w < words_; ++w) {
                            std::uint64_t both = ep.feas_mask[w] & rc.feas_mask[w];
                            while (both) {
                                const int t = (w << 6) + __builtin_ctzll(both);
                                both &= both - 1;
                                const int only_idx = target_only_min_idx_[t];
                                if (only_idx >= 0) {
                                    const std::uint64_t post_load =
                                        reps_[t][only_idx].load + inc_cand;
                                    if (ep.inc <= budget_ - post_load) ++post_ew;
                                } else {
                                    if (post_rep_contains(reps_[t], min_sz_[t], ca, cb, ep.left,
                                                          ep.right, inc_cand, ep.inc, budget_)) {
                                        ++post_ew;
                                    }
                                }
                            }
                        }
                    }
                }
                if (post_ew >= 2) {
                    if (post_ew > best_ew) {
                        best_ew = post_ew;
                        best_cnt = 1;
                    } else if (post_ew == best_ew) {
                        ++best_cnt;
                    }
                }
            }
        }

        if (best_ew < 2) {
            const auto s_counts = count_singleton_post_pairs(rc, inc_cand);
            rc.next_max_ew = s_counts.first;
            rc.next_max_ew_count = s_counts.second;
        } else {
            rc.next_max_ew = best_ew;
            rc.next_max_ew_count = best_cnt;
        }
    }

    void probe_bp_differential(RankedCandidate &rc, std::int64_t base_sum_sq) const {
        const BitMask mask = nodes_[rc.left].mask ^ nodes_[rc.right].mask;
        if (probe_triggers_fallback(rc, mask)) {
            probe_fallback(rc);
            return;
        }
        rc.solved_all = false;
        rc.solved_count = 0;
        rc.total_dist_drop = rc.ew;
        std::int64_t drop_sq = 0;
        for (int w = 0; w < words_; ++w) {
            std::uint64_t bits = rc.feas_mask[w];
            while (bits) {
                const int t = (w << 6) + __builtin_ctzll(bits);
                bits &= bits - 1;
                drop_sq += 2 * static_cast<std::int64_t>(min_sz_[t]) - 3;
            }
        }
        rc.neg_sum_sq = -(base_sum_sq - drop_sq);
    }

    std::vector<RankedCandidate> collect_candidates_mask_grouped(const MinSummary &ms) const {
        struct CandInfo {
            int left = -1;
            int right = -1;
            int depth = std::numeric_limits<int>::max();
            int ew = 0;
            int min_sz_hits = 0;
            int reusable_ew = 0;
            int reusable_min_hits = 0;
            double kraft_tax = 0.0;
            std::vector<std::uint64_t> feas_mask;

            int last_target = -1;
            double target_tax = 0.0;
            bool target_reusable = false;
        };

        std::unordered_map<BitMask, CandInfo, BitMaskHash> cands;
        std::vector<int> sorted_active = active_;
        std::sort(sorted_active.begin(), sorted_active.end());

        for (int t : sorted_active) {
            const bool is_min_target = ((ms.min_mask[t >> 6] >> (t & 63)) & 1) != 0;
            const int msz = min_sz_[t];
            for (const auto &rep : reps_[t]) {
                if (static_cast<int>(rep.terms.size()) != msz) continue;
                const std::size_t n = rep.terms.size();
                for (std::size_t i = 0; i + 1 < n; ++i) {
                    const int u = rep.terms[i];
                    const int du = nodes_[u].depth;
                    const std::uint64_t wu = kraft_weight(du, options_.max_depth);
                    for (std::size_t j = i + 1; j < n; ++j) {
                        const int v = rep.terms[j];
                        const int dv = nodes_[v].depth;
                        const int d_pair = 1 + std::max(du, dv);
                        if (d_pair >= options_.max_depth) continue;
                        const std::uint64_t wv = kraft_weight(dv, options_.max_depth);
                        const std::uint64_t wp = kraft_weight(d_pair, options_.max_depth);
                        const std::uint64_t next_load = rep.load - wu - wv + wp;
                        if (next_load > budget_) continue;

                        const BitMask m = nodes_[u].mask ^ nodes_[v].mask;
                        const double delta_tax =
                            next_load > rep.load
                                ? static_cast<double>(next_load - rep.load) /
                                      static_cast<double>(budget_ - rep.load + 1)
                                : 0.0;
                        const bool reusable = (next_load <= half_budget_);

                        auto &info = cands[m];
                        if (info.feas_mask.empty())
                            info.feas_mask.assign(static_cast<std::size_t>(words_), 0);
                        const int a = std::min(u, v);
                        const int b = std::max(u, v);
                        if (d_pair < info.depth ||
                            (d_pair == info.depth &&
                             std::tie(a, b) < std::tie(info.left, info.right))) {
                            info.left = a;
                            info.right = b;
                            info.depth = d_pair;
                        }
                        if (info.last_target != t) {
                            info.last_target = t;
                            ++info.ew;
                            if (is_min_target) ++info.min_sz_hits;
                            info.feas_mask[t >> 6] |= (std::uint64_t{1} << (t & 63));
                            info.target_tax = delta_tax;
                            info.kraft_tax += delta_tax;
                            info.target_reusable = reusable;
                            if (reusable) {
                                ++info.reusable_ew;
                                if (is_min_target) ++info.reusable_min_hits;
                            }
                        } else {
                            if (delta_tax < info.target_tax) {
                                info.kraft_tax += (delta_tax - info.target_tax);
                                info.target_tax = delta_tax;
                            }
                            if (reusable && !info.target_reusable) {
                                info.target_reusable = true;
                                ++info.reusable_ew;
                                if (is_min_target) ++info.reusable_min_hits;
                            }
                        }
                    }
                }
            }
        }

        std::vector<RankedCandidate> out;
        out.reserve(cands.size());
        for (auto &entry : cands) {
            CandInfo &info = entry.second;
            RankedCandidate rc;
            rc.left = info.left;
            rc.right = info.right;
            rc.depth = info.depth;
            rc.ew = info.ew;
            rc.min_sz_hits = info.min_sz_hits;
            rc.reusable_ew = info.reusable_ew;
            rc.reusable_min_hits = info.reusable_min_hits;
            rc.kraft_tax = info.kraft_tax;
            rc.feas_mask = std::move(info.feas_mask);
            out.push_back(std::move(rc));
        }
        return out;
    }

    RankedCandidate select_next_candidate(bool randomize, SeedRandom &rng) {
        const std::size_t sample_k =
            randomize && options_.top_k > 1 ? static_cast<std::size_t>(options_.top_k) : 1;
        const MinSummary ms = summarize_min_targets();

        auto sort_mwsq_probed = [](std::vector<RankedCandidate> &vec) {
            std::sort(vec.begin(), vec.end(),
                      [](const RankedCandidate &x, const RankedCandidate &y) {
                          if (x.solved_all != y.solved_all) return x.solved_all > y.solved_all;
                          if (x.next_max_ew != y.next_max_ew)
                              return x.next_max_ew > y.next_max_ew;
                          if (x.next_max_ew_count != y.next_max_ew_count)
                              return x.next_max_ew_count > y.next_max_ew_count;
                          if (x.solved_count != y.solved_count)
                              return x.solved_count > y.solved_count;
                          if (x.depth != y.depth) return x.depth < y.depth;
                          if (x.kraft_tax != y.kraft_tax) return x.kraft_tax < y.kraft_tax;
                          return std::tie(x.left, x.right) < std::tie(y.left, y.right);
                      });
        };

        auto sort_bp_probed = [](std::vector<RankedCandidate> &vec) {
            std::sort(vec.begin(), vec.end(),
                      [](const RankedCandidate &x, const RankedCandidate &y) {
                          if (x.solved_all != y.solved_all) return x.solved_all > y.solved_all;
                          if (x.total_dist_drop != y.total_dist_drop)
                              return x.total_dist_drop > y.total_dist_drop;
                          if (x.neg_sum_sq != y.neg_sum_sq) return x.neg_sum_sq > y.neg_sum_sq;
                          if (x.depth != y.depth) return x.depth < y.depth;
                          if (x.kraft_tax != y.kraft_tax) return x.kraft_tax < y.kraft_tax;
                          return std::tie(x.left, x.right) < std::tie(y.left, y.right);
                      });
        };

        std::vector<RankedCandidate> ranked;
        if (ms.total_pair_work <= 8192) {
            std::vector<RankedCandidate> cands = collect_candidates_mask_grouped(ms);
            if (options_.policy == "uber") {
                std::sort(cands.begin(), cands.end(), better_uber);
                ranked = std::move(cands);
            } else if (options_.policy == "uber_shallow") {
                std::sort(cands.begin(), cands.end(), better_uber_shallow);
                ranked = std::move(cands);
            } else if (options_.policy == "mw_sq") {
                int max_ew = 0;
                for (const auto &c : cands) max_ew = std::max(max_ew, c.ew);
                std::vector<RankedCandidate> tied;
                for (auto &c : cands)
                    if (c.ew == max_ew) tied.push_back(std::move(c));
                std::sort(tied.begin(), tied.end(), better_mwsq_tie);
                if (max_ew > 1 && tied.size() > 1) {
                    if (tied.size() > 32) tied.resize(32);
                    for (auto &c : tied) {
                        check_time(deadline_);
                        probe_fallback(c);
                    }
                    sort_mwsq_probed(tied);
                }
                ranked = std::move(tied);
            } else {
                std::vector<RankedCandidate> by_ew = cands;
                std::sort(by_ew.begin(), by_ew.end(), better_by_ew);
                std::sort(cands.begin(), cands.end(), better_uber);

                std::vector<RankedCandidate> pool;
                pool.reserve(24);
                auto add_unique = [&](const RankedCandidate &c) {
                    for (const auto &p : pool)
                        if (p.left == c.left && p.right == c.right) return;
                    if (pool.size() < 24) pool.push_back(c);
                };
                for (std::size_t i = 0; i < by_ew.size() && i < 16; ++i) add_unique(by_ew[i]);
                for (std::size_t i = 0; i < cands.size() && i < 12; ++i) add_unique(cands[i]);

                std::int64_t base_sum_sq = 0;
                for (int t : active_) {
                    const std::int64_t rem = static_cast<std::int64_t>(min_sz_[t] - 1);
                    base_sum_sq += rem * rem;
                }
                for (auto &c : pool) {
                    check_time(deadline_);
                    probe_bp_differential(c, base_sum_sq);
                }
                sort_bp_probed(pool);
                ranked = std::move(pool);
            }
        } else if (options_.policy == "uber") {
            ranked = collect_top_k_uber(ms, sample_k, false, better_uber);
        } else if (options_.policy == "uber_shallow") {
            ranked = collect_top_k_uber(ms, sample_k, true, better_uber_shallow);
        } else if (options_.policy == "mw_sq") {
            flush_dirty_columns();
            ExistingCache cache(*this, ms);
            const int max_ew = cache.find_max_ew();
            if (max_ew <= 1) {
                cache.restore_pq();
                ranked = collect_top_k_uber(ms, sample_k, false, better_uber);
            } else {
                const auto &bucket = cache.by_ew[static_cast<std::size_t>(max_ew)];
                std::vector<RankedCandidate> tied;
                tied.reserve(bucket.size());
                for (const auto &cp : bucket) {
                    tied.push_back(eval_pair(cp.left, cp.right, cp.depth, ms.min_mask));
                }
                std::sort(tied.begin(), tied.end(), better_mwsq_tie);
                if (tied.size() > 1) {
                    if (tied.size() > 32) tied.resize(32);
                    for (auto &c : tied) {
                        check_time(deadline_);
                        probe_mwsq_differential(c, cache, max_ew);
                    }
                    sort_mwsq_probed(tied);
                }
                cache.restore_pq();
                ranked = std::move(tied);
            }
        } else {
            // "bp": union of top-16 by raw ew and top-12 by uber rank, up to 24 probes.
            std::vector<RankedCandidate> by_ew;
            std::unordered_set<std::uint64_t> seen_ew;
            flush_dirty_columns();
            std::vector<PqPair> restore;
            while (!pq_.empty()) {
                if (by_ew.size() == 16 && pq_.top().support < by_ew.back().ew) break;
                PqPair p = pq_.top();
                pq_.pop();
                if (col_gen_[p.left] != p.gen_a || col_gen_[p.right] != p.gen_b) continue;
                const int raw = col_intersect_popcount(p.left, p.right);
                if (raw < 2) continue;
                if (raw < p.support) {
                    p.support = raw;
                    pq_.push(p);
                    continue;
                }
                restore.push_back(p);
                const std::uint64_t key =
                    (static_cast<std::uint64_t>(p.left) << 32) |
                    static_cast<std::uint64_t>(p.right);
                if (!seen_ew.insert(key).second) continue;
                insert_top_k(by_ew, eval_pair(p.left, p.right, p.depth, ms.min_mask), 16,
                             better_by_ew);
            }
            for (const auto &p : restore) pq_.push(p);
            if (by_ew.size() < 16)
                scan_targets_top_k(active_, ms, 16, better_by_ew, false, seen_ew, by_ew);

            std::vector<RankedCandidate> by_uber =
                collect_top_k_uber(ms, 12, false, better_uber);

            std::vector<RankedCandidate> pool;
            pool.reserve(24);
            auto add_unique = [&](const RankedCandidate &c) {
                for (const auto &p : pool)
                    if (p.left == c.left && p.right == c.right) return;
                if (pool.size() < 24) pool.push_back(c);
            };
            for (const auto &c : by_ew) add_unique(c);
            for (const auto &c : by_uber) add_unique(c);

            std::int64_t base_sum_sq = 0;
            for (int t : active_) {
                const std::int64_t rem = static_cast<std::int64_t>(min_sz_[t] - 1);
                base_sum_sq += rem * rem;
            }
            for (auto &c : pool) {
                check_time(deadline_);
                probe_bp_differential(c, base_sum_sq);
            }
            sort_bp_probed(pool);
            ranked = std::move(pool);
        }

        require(!ranked.empty(), "dxsets candidate set unexpectedly empty");
        if (!randomize || options_.top_k <= 1 || ranked.size() <= 1) return ranked.front();

        const std::size_t k =
            std::min<std::size_t>(ranked.size(), static_cast<std::size_t>(options_.top_k));
        std::size_t best_idx = 0;
        double best_key = std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < k; ++i) {
            const double u = (static_cast<double>(rng.below(1048576)) + 0.5) / 1048576.0;
            const double key = std::log1p(static_cast<double>(i)) + std::log(-std::log(u));
            if (key < best_key) {
                best_key = key;
                best_idx = i;
            }
        }
        return ranked[best_idx];
    }
};

} // namespace

DxsetsResult synthesize_dxsets(const BitRows &targets, int inputs,
                               const DxsetsOptions &options) {
    require(inputs > 0 && inputs < 1000000, "dxsets invalid input count");
    require(options.max_depth >= 0 && options.max_depth <= 60, "dxsets depth outside [0,60]");
    require(options.thresh >= 0, "dxsets thresh must be nonnegative");
    require(options.nstart >= 0 && options.nstart <= 3, "dxsets nstart must be in [0,3]");
    require(options.max_reps >= 1, "dxsets max_reps must be positive");
    require(options.restarts >= 1, "dxsets restarts must be positive");
    require(options.top_k >= 1, "dxsets top_k must be positive");
    require(options.rewrite_trials >= 0, "dxsets rewrite_trials must be nonnegative");
    require(options.threads >= 1, "dxsets threads must be positive");
    require(options.policy == "uber" || options.policy == "uber_shallow" ||
                options.policy == "bp" || options.policy == "mw_sq",
            "dxsets unknown policy: " + options.policy);
    require(std::isfinite(options.timeout_seconds) && options.timeout_seconds >= 0.0,
            "dxsets invalid timeout");
    for (const auto &row : targets)
        require(row.bits() <= static_cast<std::size_t>(inputs),
                "dxsets target exceeds input width");

    Deadline deadline = options.deadline;
    if (options.timeout_seconds > 0.0) {
        const auto wall = std::chrono::steady_clock::now() +
                          std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                              std::chrono::duration<double>(options.timeout_seconds));
        if (wall < deadline) deadline = wall;
    }

    DxsetsResult result;
    result.depth_lower_bound = depth_lower_bound(targets);
    result.requested_depth = options.max_depth;
    if (options.max_depth < result.depth_lower_bound) {
        result.status = "infeasible_by_lower_bound";
        return result;
    }

    const int attempts = options.restarts;
    const int workers = std::min(options.threads, attempts);
    std::vector<std::optional<Circuit>> finished(static_cast<std::size_t>(attempts));
    std::atomic<int> next_idx{0};
    std::exception_ptr first_error;
    std::mutex error_mutex;

    auto run_one = [&](int idx) {
        check_time(deadline);
        DxsetsState state(targets, inputs, options, deadline);
        const std::uint64_t run_seed =
            idx == 0 ? 0 : (options.seed + static_cast<std::uint64_t>(idx) * 0x9e3779b97f4a7c15ULL);
        if (!state.done()) state.solve(run_seed);
        Circuit circuit = state.export_circuit_for(targets);
        circuit.verify(targets);
        require(depth_profile(circuit).depth <= options.max_depth,
                "dxsets circuit exceeded depth limit");
        circuit = rebalanced(circuit, deadline);
        if (options.rewrite_trials > 0) {
            circuit = rewrite_depth_gates(circuit, targets, options.max_depth,
                                          options.rewrite_trials, deadline);
            circuit = rebalanced(circuit, deadline);
        }
        circuit = circuit.pruned();
        circuit.verify(targets);
        require(depth_profile(circuit).depth <= options.max_depth,
                "dxsets final circuit exceeded depth limit");
        finished[static_cast<std::size_t>(idx)] = std::move(circuit);
    };

    if (workers <= 1) {
        for (int idx = 0; idx < attempts; ++idx) {
            try {
                run_one(idx);
            } catch (const SearchDeadlineExceeded &) {
                break;
            }
        }
    } else {
        std::vector<std::thread> pool;
        pool.reserve(static_cast<std::size_t>(workers));
        for (int w = 0; w < workers; ++w) {
            pool.emplace_back([&]() {
                try {
                    for (;;) {
                        const int idx = next_idx.fetch_add(1);
                        if (idx >= attempts) break;
                        run_one(idx);
                    }
                } catch (const SearchDeadlineExceeded &) {
                } catch (...) {
                    std::lock_guard<std::mutex> lock(error_mutex);
                    if (!first_error) first_error = std::current_exception();
                }
            });
        }
        for (auto &t : pool) t.join();
        if (first_error) std::rethrow_exception(first_error);
    }

    for (int idx = 0; idx < attempts; ++idx) {
        if (!finished[static_cast<std::size_t>(idx)].has_value()) continue;
        ++result.restarts_completed;
        const Circuit &c = *finished[static_cast<std::size_t>(idx)];
        const int d = depth_profile(c).depth;
        auto it = result.best_by_depth.find(d);
        if (it == result.best_by_depth.end() || c.cost() < it->second.cost())
            result.best_by_depth[d] = c;
    }

    if (result.best_by_depth.empty()) {
        result.status = "timeout";
        return result;
    }

    auto best_it = std::min_element(
        result.best_by_depth.begin(), result.best_by_depth.end(),
        [](const auto &lhs, const auto &rhs) {
            if (lhs.second.cost() != rhs.second.cost())
                return lhs.second.cost() < rhs.second.cost();
            return lhs.first < rhs.first;
        });
    result.best = best_it->second;
    result.status = "verified";
    return result;
}

} // namespace xd
