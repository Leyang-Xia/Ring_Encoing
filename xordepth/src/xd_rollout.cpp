#include "xd/depth.hpp"

#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <set>
#include <sstream>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace xd {
namespace {

using Deadline = std::chrono::steady_clock::time_point;
using Word = std::uint64_t;
using Load = std::int64_t;
using Words = std::vector<Word>;
using NodeMap = std::unordered_map<BitMask, int, BitMaskHash>;

struct NodeRecord {
    BitMask mask;
    int depth = 0;
    int left = -1;
    int right = -1;
};

void check_time(Deadline deadline) {
    if (deadline != Deadline::max() && std::chrono::steady_clock::now() >= deadline)
        throw SearchDeadlineExceeded();
}

int lookup_node(const NodeMap &nodes, const BitMask &mask) {
    auto it = nodes.find(mask);
    return it == nodes.end() ? -1 : it->second;
}

Load kraft_weight(int depth) {
    require(depth >= 0 && depth <= 60, "rollout depth outside [0,60]");
    return Load{1} << depth;
}

std::vector<int> normalize_terms(const std::vector<int> &terms) {
    std::vector<int> out = terms;
    std::sort(out.begin(), out.end());
    std::vector<int> result;
    result.reserve(out.size());
    for (int term : out) {
        require(term >= 0, "negative term");
        if (!result.empty() && result.back() == term) result.pop_back();
        else result.push_back(term);
    }
    return result;
}

int combine_depth(const std::vector<int> &depths) {
    if (depths.empty()) return 0;
    std::vector<int> work = depths;
    for (int d : work) require(d >= 0, "negative arrival depth");
    int level = 0;
    while (work.size() > 1) {
        std::sort(work.begin(), work.end());
        int ready = 1 + std::max(work[0], work[1]);
        work.erase(work.begin(), work.begin() + 2);
        work.push_back(ready);
        level = std::max(level, ready);
    }
    return level;
}

void validate_target_width(const BitRows &targets, int inputs) {
    require(inputs > 0, "invalid input count");
    for (const auto &target : targets)
        require(target.bits() <= static_cast<std::size_t>(inputs), "target mask exceeds input width");
}

struct Producers {
    std::vector<NodeRecord> nodes;
    NodeMap earliest;
    // Equal forms share a representative even when a shallower producer
    // supersedes an earlier gate while a row still holds the older producer.
    std::vector<int> representative;

    explicit Producers(const std::vector<NodeRecord> &prefix) : nodes(prefix) {
        for (int i = 0; i < int(nodes.size()); ++i) {
            earliest.emplace(nodes[i].mask, i);
            representative.push_back(i);
        }
    }

    int depth(int node) const { return nodes[node].depth; }
    Load weight(int node) const { return kraft_weight(depth(node)); }

    struct Sum {
        BitMask mask;
        int existing = -1;
        int depth = 0;
    };

    Sum inspect(int a, int b) const {
        auto mask = nodes[a].mask ^ nodes[b].mask;
        const int id = lookup_node(earliest, mask);
        int ready = 1 + std::max(depth(a), depth(b));
        if (id >= 0) ready = std::min(ready, depth(id));
        return {std::move(mask), id, ready};
    }

    int materialize(int a, int b, const Sum &sum) {
        if (sum.existing >= 0 && depth(sum.existing) == sum.depth) return sum.existing;
        int id = int(nodes.size());
        nodes.push_back({sum.mask, sum.depth, a, b});
        earliest[sum.mask] = id;
        representative.push_back(sum.existing < 0 ? id : representative[sum.existing]);
        return id;
    }

    int duplicate(const std::vector<int> &terms, int existing) const {
        if (existing < 0) return -1;
        if (representative[existing] == existing)
            return std::binary_search(terms.begin(), terms.end(), existing) ? existing : -1;
        for (int term : terms)
            if (representative[term] == representative[existing]) return term;
        return -1;
    }
};

struct CompletionRow {
    std::vector<int> terms;  // sorted, at most one producer of each exact form
    Load weight = 0;
};

struct Pair {
    int support = 0, depth = 0, left = 0, right = 0;
    unsigned left_generation = 0, right_generation = 0;

    bool operator<(const Pair &other) const {
        return std::make_tuple(support, -depth, -left, -right) <
               std::make_tuple(other.support, -other.depth, -other.left, -other.right);
    }
};

struct Use {
    int row = 0, cancel = -1;
    Load weight = 0;
};

// Bitset-column shallow CSE completion under a hard Kraft depth budget.
// Intersecting two row-occurrence columns gives exact pair support directly.
class Sharing {
    Producers &producers;
    std::vector<CompletionRow> &rows;
    const std::size_t words;
    const Load budget;
    Deadline deadline;
    std::vector<Words> columns;
    std::vector<unsigned> generation;
    std::priority_queue<Pair> queue;
    std::vector<int> count, touched;

    void set(int node, int row, bool present) {
        auto &word = columns[node][std::size_t(row) / 64];
        const auto bit = Word{1} << (row % 64);
        if (present) word |= bit;
        else word &= ~bit;
    }

    template<class Fn>
    void each_bit(Word bits, std::size_t word, Fn visit) const {
        while (bits) {
            visit(int(64 * word + __builtin_ctzll(bits)));
            bits &= bits - 1;
        }
    }

    void enqueue(int a, int b, int support) {
        if (support < 2) return;
        if (a > b) std::swap(a, b);
        int depth = 1 + std::max(producers.depth(a), producers.depth(b));
        queue.push({support, depth, a, b, generation[a], generation[b]});
    }

    // Reindex only pairs incident on a column that gained occurrences. Other
    // columns only shrink, so their queued scores remain valid upper bounds.
    void index_column(int node, bool initial) {
        ++generation[node];
        for (std::size_t w = 0; w < words; ++w) {
            each_bit(columns[node][w], w, [&](int r) {
                for (int other : rows[r].terms) {
                    if (initial && other >= node) break;
                    if (other != node && count[other]++ == 0) touched.push_back(other);
                }
            });
        }
        for (int other : touched) {
            enqueue(other, node, count[other]);
            count[other] = 0;
        }
        touched.clear();
    }

    int support(const Pair &p) const {
        int total = 0;
        for (std::size_t w = 0; w < words; ++w)
            total += __builtin_popcountll(columns[p.left][w] & columns[p.right][w]);
        return total;
    }

    void feasible_uses(const Pair &p, const Producers::Sum &sum, std::vector<Use> &uses) const {
        uses.clear();
        const Load removed = producers.weight(p.left) + producers.weight(p.right);
        for (std::size_t w = 0; w < words; ++w) {
            each_bit(columns[p.left][w] & columns[p.right][w], w, [&](int r) {
                const CompletionRow &row = rows[r];
                int cancel = producers.duplicate(row.terms, sum.existing);
                Load weight = row.weight - removed;
                if (cancel >= 0) weight -= producers.weight(cancel);
                else if (!sum.mask.empty()) weight += kraft_weight(sum.depth);
                if (weight <= budget) uses.push_back({r, cancel, weight});
            });
        }
    }

    void replace(const Pair &p, const Producers::Sum &sum, const std::vector<Use> &uses) {
        const bool insert = !sum.mask.empty() &&
            std::any_of(uses.begin(), uses.end(), [](const Use &u) { return u.cancel < 0; });
        int node = insert ? producers.materialize(p.left, p.right, sum) : -1;
        if (node == int(columns.size())) {
            columns.emplace_back(words, 0);
            generation.push_back(0);
            count.push_back(0);
        }
        if (insert && columns[node].empty()) columns[node].resize(words);
        for (const auto &use : uses) {
            CompletionRow &row = rows[use.row];
            row.weight = use.weight;
            auto remove = [&](int id) {
                row.terms.erase(std::lower_bound(row.terms.begin(), row.terms.end(), id));
                set(id, use.row, false);
            };
            remove(p.left);
            remove(p.right);
            if (use.cancel >= 0) remove(use.cancel);
            else if (node >= 0) {
                row.terms.insert(std::lower_bound(row.terms.begin(), row.terms.end(), node), node);
                set(node, use.row, true);
            }
        }
        if (insert) index_column(node, false);
    }

  public:
    Sharing(Producers &p, std::vector<CompletionRow> &r, int depth, Deadline end)
        : producers(p), rows(r), words((r.size() + 63) / 64),
          budget(kraft_weight(depth)), deadline(end),
          columns(p.nodes.size()), generation(columns.size()), count(columns.size()) {
        for (int i = 0; i < int(rows.size()); ++i) {
            for (int node : rows[i].terms) {
                if (columns[node].empty()) columns[node].resize(words);
                set(node, i, true);
            }
        }
        for (int node = 0; node < int(columns.size()); ++node) {
            check_time(deadline);
            if (!columns[node].empty()) index_column(node, true);
        }
    }

    void run() {
        std::vector<Pair> deferred;
        std::vector<Use> uses, best_uses;
        for (;;) {
            Pair best{};
            Producers::Sum best_sum{};
            deferred.clear();
            while (!queue.empty() && best < queue.top()) {
                check_time(deadline);
                Pair p = queue.top();
                queue.pop();
                if (generation[p.left] != p.left_generation ||
                    generation[p.right] != p.right_generation) continue;
                const int raw = support(p);
                if (raw < 2) continue;
                if (raw < p.support) {
                    p.support = raw;
                    queue.push(p);
                    continue;
                }
                auto sum = producers.inspect(p.left, p.right);
                feasible_uses(p, sum, uses);
                // Keep the raw upper bound for future steps. Slack or an
                // available exact producer can change even for untouched pairs.
                if (int(uses.size()) < raw) deferred.push_back(p);
                p.support = int(uses.size());
                if (p.support < 2 || !(best < p)) continue;
                best = p;
                best_sum = std::move(sum);
                best_uses.swap(uses);
            }
            if (best.support == 0) break;
            replace(best, best_sum, best_uses);
            for (const auto &p : deferred) queue.push(p);
        }
    }
};

int finish_row(Producers &producers, std::vector<int> terms, const BitMask &target,
               int max_depth) {
    int exact = lookup_node(producers.earliest, target);
    if (exact >= 0 && producers.depth(exact) <= max_depth) return exact;
    while (terms.size() > 1) {
        auto earlier = [&](int a, int b) {
            return std::tie(producers.nodes[a].depth, a) < std::tie(producers.nodes[b].depth, b);
        };
        std::partial_sort(terms.begin(), terms.begin() + 2, terms.end(), earlier);
        int a = terms[0], b = terms[1];
        terms.erase(terms.begin(), terms.begin() + 2);
        auto sum = producers.inspect(a, b);
        if (sum.mask.empty()) continue;
        auto duplicate = std::find_if(terms.begin(), terms.end(), [&](int term) {
            return sum.existing >= 0 &&
                   producers.representative[term] == producers.representative[sum.existing];
        });
        if (duplicate != terms.end()) terms.erase(duplicate);
        else terms.push_back(producers.materialize(a, b, sum));
    }
    return terms.empty() ? -1 : terms.front();
}

struct Choice {
    int a = 0, b = 0;
    double score = 0, tie = 0, progress = 0;

    bool operator<(const Choice &c) const {
        auto rank = std::tie(score, tie, progress);
        auto other = std::tie(c.score, c.tie, c.progress);
        if (rank != other) return rank > other;
        return std::tie(a, b) < std::tie(c.a, c.b);
    }
};

// Retain only the top-16 candidates; seeded Gumbel sampling operates on this band.
class Elite {
    std::priority_queue<Choice> heap;
  public:
    void offer(const Choice &c) {
        if (heap.size() == 16) {
            if (!(c < heap.top())) return;
            heap.pop();
        }
        heap.push(c);
    }

    std::vector<Choice> take(std::uint64_t seed) {
        std::vector<Choice> v;
        while (!heap.empty()) {
            v.push_back(heap.top());
            heap.pop();
        }
        std::reverse(v.begin(), v.end());
        if (seed) {
            std::mt19937_64 rng(seed);
            std::vector<std::pair<double, Choice>> sampled;
            sampled.reserve(v.size());
            for (std::size_t i = 0; i < v.size(); ++i) {
                double u = (double(rng() >> 12) + 0.5) / 4503599627370496.0;
                sampled.emplace_back(std::log1p(double(i)) + std::log(-std::log(u)), v[i]);
            }
            std::sort(sampled.begin(), sampled.end(), [](const auto &lhs, const auto &rhs) {
                if (lhs.first != rhs.first) return lhs.first < rhs.first;
                return lhs.second < rhs.second;
            });
            for (std::size_t i = 0; i < v.size(); ++i) v[i] = sampled[i].second;
        }
        return v;
    }
};

bool present(const Words &bits, int i) {
    return (bits[i / 64] >> (i % 64)) & 1;
}

void mark(Words &bits, int i) {
    bits[i / 64] |= Word{1} << (i % 64);
}

struct RowState {
    BitMask mask;
    std::vector<int> terms;
    int arrival_depth = 0;
    Load load = 0;
};

class RolloutState {
    int inputs_ = 0;
    int max_depth_ = 0;
    Deadline deadline_ = Deadline::max();
    bool valid_ = true;
    std::vector<NodeRecord> nodes_;
    NodeMap node_by_mask_;
    std::vector<RowState> rows_;

    RowState make_row(const BitMask &expected_mask, const std::vector<int> &terms) const {
        check_time(deadline_);
        RowState row;
        row.terms = normalize_terms(terms);
        std::vector<int> depths;
        depths.reserve(row.terms.size());
        for (int node : row.terms) {
            require(node >= 0 && std::size_t(node) < nodes_.size(), "invalid rollout node");
            row.mask ^= nodes_[node].mask;
            depths.push_back(nodes_[node].depth);
            row.load += kraft_weight(nodes_[node].depth);
        }
        require(row.mask == expected_mask, "rollout target mask mismatch");
        row.arrival_depth = combine_depth(depths);
        return row;
    }

    int put_node(int a, int b) {
        BitMask mask = nodes_[a].mask ^ nodes_[b].mask;
        if (mask.empty()) return -1;
        int id = lookup_node(node_by_mask_, mask);
        if (id >= 0) return id;
        id = int(nodes_.size());
        int depth = 1 + std::max(nodes_[a].depth, nodes_[b].depth);
        nodes_.push_back({mask, depth, a, b});
        node_by_mask_.emplace(std::move(mask), id);
        return id;
    }

  public:
    static RolloutState initial(const BitRows &targets, int inputs, int max_depth,
                                Deadline deadline) {
        check_time(deadline);
        RolloutState state;
        state.inputs_ = inputs;
        state.max_depth_ = max_depth;
        state.deadline_ = deadline;
        state.nodes_.reserve(inputs);
        for (int i = 0; i < inputs; ++i) {
            check_time(deadline);
            state.nodes_.push_back(NodeRecord{BitMask::unit(i), 0, -1, -1});
            state.node_by_mask_.emplace(state.nodes_.back().mask, i);
        }
        state.rows_.reserve(targets.size());
        for (std::size_t target = 0; target < targets.size(); ++target) {
            check_time(deadline);
            std::vector<int> terms;
            for (int bit = 0; bit < inputs; ++bit) {
                if (targets[target].bit(bit)) terms.push_back(bit);
            }
            auto row = state.make_row(targets[target], terms);
            if (row.arrival_depth > max_depth) {
                state.valid_ = false;
                return state;
            }
            state.rows_.push_back(std::move(row));
        }
        return state;
    }

    bool valid() const { return valid_; }

    bool complete() const {
        for (const auto &row : rows_) {
            check_time(deadline_);
            if (row.terms.size() > 1) return false;
        }
        return true;
    }

    std::size_t total_terms() const {
        std::size_t total = 0;
        for (const auto &row : rows_) total += row.terms.size();
        return total;
    }

    std::string signature() const {
        check_time(deadline_);
        std::vector<int> order(nodes_.size());
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            if (nodes_[a].mask != nodes_[b].mask) return nodes_[a].mask < nodes_[b].mask;
            if (nodes_[a].depth != nodes_[b].depth) return nodes_[a].depth < nodes_[b].depth;
            return a < b;
        });
        std::vector<int> canonical(nodes_.size());
        std::ostringstream out;
        for (std::size_t i = 0; i < order.size(); ++i) {
            check_time(deadline_);
            canonical[order[i]] = static_cast<int>(i);
            out << nodes_[order[i]].mask.decimal() << '@' << nodes_[order[i]].depth << ';';
        }
        out << '|';
        for (const auto &row : rows_) {
            check_time(deadline_);
            out << '[' << row.arrival_depth << ':';
            for (int node : row.terms) out << canonical[node] << ',';
            out << row.mask.decimal() << ';';
            out << ']';
        }
        return out.str();
    }

    Circuit rollout_cse_bounded(const BitRows &targets) const {
        check_time(deadline_);
        require(valid_, "cannot roll out invalid search state");
        Producers producers(nodes_);
        std::vector<CompletionRow> completion_rows;
        completion_rows.reserve(rows_.size());
        const Load cap = kraft_weight(max_depth_);
        for (const auto &row : rows_) {
            check_time(deadline_);
            CompletionRow crow{row.terms, 0};
            for (int term : crow.terms) crow.weight += producers.weight(term);
            require(crow.weight <= cap, "infeasible rollout row");
            completion_rows.push_back(std::move(crow));
        }

        Sharing(producers, completion_rows, max_depth_, deadline_).run();
        Circuit circuit;
        circuit.inputs = inputs_;
        circuit.zero_node = -1;
        for (std::size_t r = 0; r < completion_rows.size(); ++r) {
            check_time(deadline_);
            circuit.outputs.push_back(
                finish_row(producers, std::move(completion_rows[r].terms), targets[r], max_depth_));
        }
        for (int i = inputs_; i < int(producers.nodes.size()); ++i) {
            const auto &node = producers.nodes[i];
            circuit.ops.push_back({i, node.left, node.right});
        }
        circuit = circuit.pruned();
        circuit.verify(targets);
        require(depth_profile(circuit).depth <= max_depth_, "rollout exceeded depth limit");
        check_time(deadline_);
        return circuit;
    }

    std::vector<RolloutState> pair_children(int branch, std::uint64_t seed) const {
        const Load cap = kraft_weight(max_depth_);
        const int node_count = int(nodes_.size());
        const std::size_t row_words = (rows_.size() + 63) / 64;
        const std::size_t node_words = (nodes_.size() + 63) / 64;
        std::vector<Words> occ(nodes_.size(), Words(row_words, 0));
        std::vector<Words> row_bits;
        row_bits.reserve(rows_.size());
        std::vector<int> freq(nodes_.size(), 0);
        for (int r = 0; r < int(rows_.size()); ++r) {
            Words bits(node_words, 0);
            for (int id : rows_[r].terms) {
                mark(bits, id);
                mark(occ[id], r);
                ++freq[id];
            }
            require(rows_[r].load <= cap, "infeasible rollout row load");
            row_bits.push_back(std::move(bits));
        }

        Elite pairs;
        for (int a = 0; a < node_count; ++a) {
            if (!freq[a]) continue;
            check_time(deadline_);
            for (int b = a + 1; b < node_count; ++b) {
                if (!freq[b]) continue;
                const int w = lookup_node(node_by_mask_, nodes_[a].mask ^ nodes_[b].mask);
                const int depth = w < 0 ? 1 + std::max(nodes_[a].depth, nodes_[b].depth)
                                        : nodes_[w].depth;
                if (depth > max_depth_) continue;
                const Load base_delta = kraft_weight(depth) -
                    kraft_weight(nodes_[a].depth) - kraft_weight(nodes_[b].depth);
                Choice c{a, b};
                int feasible = 0;
                for (std::size_t k = 0; k < occ[a].size(); ++k) {
                    Word both = occ[a][k] & occ[b][k];
                    while (both) {
                        const int r = int(k * 64 + __builtin_ctzll(both));
                        both &= both - 1;
                        const bool cancel = w >= 0 && present(row_bits[r], w);
                        const Load delta = base_delta - (cancel ? 2 * kraft_weight(depth) : 0);
                        if (rows_[r].load + delta > cap) continue;
                        ++feasible;
                        const int reduction = cancel ? 3 : 1;
                        const double size = double(rows_[r].terms.size());
                        c.progress += reduction / (size * size);
                    }
                }
                if (feasible) {
                    c.score = feasible;
                    c.tie = -depth;
                    pairs.offer(c);
                }
            }
        }

        const auto choices = pairs.take(seed);
        std::vector<RolloutState> children;
        for (const auto &c : choices) {
            check_time(deadline_);
            RolloutState child = *this;
            const int w = child.put_node(c.a, c.b);
            require(w >= 0, "zero rollout pair");
            bool changed = false;
            for (std::size_t r = 0; r < rows_.size(); ++r) {
                const auto &terms = rows_[r].terms;
                if (!std::binary_search(terms.begin(), terms.end(), c.a) ||
                    !std::binary_search(terms.begin(), terms.end(), c.b)) {
                    continue;
                }
                std::vector<int> next_terms = terms;
                next_terms.insert(next_terms.end(), {c.a, c.b, w});
                auto updated = child.make_row(rows_[r].mask, next_terms);
                if (updated.arrival_depth <= max_depth_) {
                    child.rows_[r] = std::move(updated);
                    changed = true;
                }
            }
            if (changed) {
                children.push_back(std::move(child));
                if (int(children.size()) >= branch) break;
            }
        }
        return children;
    }
};

struct ScoredState {
    RolloutState state;
    int gates = 0;
    std::size_t terms = 0;
};

} // namespace

RolloutResult synthesize_rollout(const BitRows &targets, int inputs,
                                 const RolloutOptions &options) {
    validate_target_width(targets, inputs);
    require(options.max_depth >= 0 && options.max_depth <= 60 &&
                options.beam_width > 0 && options.branch_width > 0 &&
                options.max_rollouts > 0 && options.rewrite_trials >= 0 &&
                options.timeout_seconds >= 0,
            "invalid rollout options");

    RolloutResult result;
    result.requested_depth = options.max_depth;
    result.depth_lower_bound = depth_lower_bound(targets);
    if (options.max_depth < result.depth_lower_bound) {
        result.status = "infeasible_by_lower_bound";
        return result;
    }

    auto deadline = options.deadline;
    if (options.timeout_seconds > 0) {
        const auto timeout_end = std::chrono::steady_clock::now() +
            std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                std::chrono::duration<double>(options.timeout_seconds));
        deadline = std::min(deadline, timeout_end);
    }

    auto evaluate = [&](RolloutState state) {
        ++result.rollout_attempts;
        auto circuit = state.rollout_cse_bounded(targets);
        circuit.verify(targets);
        auto profile = depth_profile(circuit);
        require(profile.depth <= options.max_depth && circuit.pruned().cost() == circuit.cost(),
                "rollout published an invalid depth or live gate count");
        ++result.verified_by_depth[profile.depth];
        ++result.published_candidates;
        auto found = result.best_by_depth.find(profile.depth);
        if (found == result.best_by_depth.end() || circuit.cost() < found->second.cost())
            result.best_by_depth[profile.depth] = circuit;
        const std::size_t terms = state.total_terms();
        return ScoredState{std::move(state), circuit.cost(), terms};
    };

    result.rollout_stop = "frontier_exhausted";
    try {
        auto root = RolloutState::initial(targets, inputs, options.max_depth, deadline);
        require(root.valid(), "infeasible rollout root");
        std::vector<ScoredState> beam;
        beam.push_back(evaluate(std::move(root)));
        while (result.rollout_attempts < options.max_rollouts && !beam.empty()) {
            ++result.max_rounds;
            std::vector<ScoredState> next;
            std::set<std::string> seen;
            for (std::size_t parent = 0; parent < beam.size(); ++parent) {
                if (beam[parent].state.complete()) continue;
                ++result.explored_states;
                auto children = beam[parent].state.pair_children(
                    options.branch_width,
                    options.seed ? options.seed + result.explored_states - 1 : 0);
                if (!children.empty() && beam.size() > 1) {
                    const auto offset = (2 * parent + result.max_rounds - 1) % children.size();
                    std::rotate(children.begin(), children.begin() + offset, children.end());
                }
                const auto slots = std::min<std::size_t>(
                    static_cast<std::size_t>(options.beam_width) - next.size(),
                    beam.size() == 1 ? static_cast<std::size_t>(options.beam_width) : 2);
                std::size_t used = 0;
                for (auto &child : children) {
                    if (!child.valid() || !seen.insert(child.signature()).second) continue;
                    next.push_back(evaluate(std::move(child)));
                    if (++used == slots || result.rollout_attempts >= options.max_rollouts) break;
                }
                if (next.size() >= static_cast<std::size_t>(options.beam_width) ||
                    result.rollout_attempts >= options.max_rollouts)
                    break;
            }
            std::stable_sort(next.begin(), next.end(), [](const auto &left, const auto &right) {
                return std::tie(left.gates, left.terms) < std::tie(right.gates, right.terms);
            });
            beam = std::move(next);
        }
        if (result.rollout_attempts == options.max_rollouts) result.rollout_stop = "budget";
    } catch (const SearchDeadlineExceeded &) {
        result.rollout_stop = "timeout";
    }

    if (result.best_by_depth.empty()) {
        result.status = result.rollout_stop == "timeout" ? "timeout" : "search_failed";
        return result;
    }

    auto best = std::min_element(
        result.best_by_depth.begin(), result.best_by_depth.end(),
        [](const auto &left, const auto &right) { return left.second.cost() < right.second.cost(); });
    result.circuit = best->second;
    result.status = "verified";
    result.best_source = "beam_cse_rollout";

    if (options.rewrite_trials > 0) {
        try {
            int used = 0;
            auto rewritten = rewrite_depth_gates(result.circuit, targets, options.max_depth,
                                                 options.rewrite_trials, deadline, &used);
            result.rewrite_trials_used = static_cast<std::size_t>(used);
            if (rewritten.cost() < result.circuit.cost()) {
                rewritten = rewritten.pruned();
                rewritten.verify(targets);
                auto rp = depth_profile(rewritten);
                if (rp.depth <= options.max_depth) {
                    try {
                        auto balanced = rebalanced(rewritten, deadline).pruned();
                        balanced.verify(targets);
                        auto bp = depth_profile(balanced);
                        if (bp.depth <= options.max_depth && balanced.cost() <= rewritten.cost()) {
                            rewritten = std::move(balanced);
                            rp = bp;
                        }
                    } catch (const SearchDeadlineExceeded &) {
                        // Keep the already-verified rewritten circuit if rebalance times out.
                    }
                    ++result.verified_by_depth[rp.depth];
                    ++result.published_candidates;
                    auto it = result.best_by_depth.find(rp.depth);
                    if (it == result.best_by_depth.end() || rewritten.cost() < it->second.cost())
                        result.best_by_depth[rp.depth] = rewritten;
                    result.circuit = std::move(rewritten);
                    result.best_source = "beam_cse_rollout_rewritten";
                }
            }
        } catch (const SearchDeadlineExceeded &) {
            // Preserve the verified rollout circuit if post-rewrite times out.
        }
    }

    return result;
}

} // namespace xd
