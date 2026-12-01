#include "xd/depth.hpp"
#include <algorithm>
#include <array>
#include <set>

namespace xd {
namespace {
using Deadline = std::chrono::steady_clock::time_point;

void check_deadline(Deadline deadline) {
    if (deadline != Deadline::max() && std::chrono::steady_clock::now() >= deadline)
        throw SearchDeadlineExceeded();
}

struct RebalanceNetwork {
    int inputs = 0;
    int zero_node = 0;
    std::vector<BitMask> masks;
    std::vector<int> depth;
    std::vector<std::array<int, 3>> ops;
    std::unordered_map<BitMask, int, BitMaskHash> earliest_by_mask;

    explicit RebalanceNetwork(int input_count)
        : inputs(input_count), zero_node(input_count) {
        masks.reserve(static_cast<std::size_t>(input_count) + 64);
        depth.reserve(static_cast<std::size_t>(input_count) + 64);
        for (int i = 0; i < inputs; ++i) {
            BitMask unit = BitMask::unit(i);
            earliest_by_mask.emplace(unit, i);
            masks.push_back(std::move(unit));
            depth.push_back(0);
        }
        earliest_by_mask.emplace(BitMask(), zero_node);
        masks.emplace_back();
        depth.push_back(0);
    }

    int xor_depth_safe(int a, int b) {
        BitMask m = masks.at(a) ^ masks.at(b);
        if (m.empty()) return zero_node;
        const int d_new = 1 + std::max(depth.at(a), depth.at(b));
        auto it = earliest_by_mask.find(m);
        if (it != earliest_by_mask.end() && depth.at(it->second) <= d_new)
            return it->second;
        const int node = static_cast<int>(masks.size());
        masks.push_back(std::move(m));
        depth.push_back(d_new);
        ops.push_back({node, a, b});
        earliest_by_mask[masks.back()] = node;
        return node;
    }

    Circuit export_circuit(std::vector<int> outputs) const {
        Circuit out;
        out.inputs = inputs;
        out.has_zero = true;
        out.zero_node = zero_node;
        out.ops = ops;
        out.outputs = std::move(outputs);
        return out.pruned();
    }
};

int accumulate(RebalanceNetwork &net, std::vector<int> pool, Deadline deadline) {
    while (pool.size() > 1) {
        check_deadline(deadline);
        std::sort(pool.begin(), pool.end(), [&](int a, int b) {
            return net.depth.at(a) != net.depth.at(b) ? net.depth.at(a) < net.depth.at(b)
                                                      : a < b;
        });
        int a = pool[0], b = pool[1];
        pool.erase(pool.begin(), pool.begin() + 2);
        int node = net.xor_depth_safe(a, b);
        if (node == net.zero_node) continue;
        auto duplicate = std::find_if(pool.begin(), pool.end(), [&](int id) {
            return net.masks.at(id) == net.masks.at(node);
        });
        if (duplicate == pool.end())
            pool.push_back(node);
        else
            pool.erase(duplicate);
    }
    return pool.empty() ? net.zero_node : pool.front();
}
} // namespace

Circuit rebalanced(const Circuit &c, std::chrono::steady_clock::time_point deadline) {
    check_deadline(deadline);
    std::unordered_map<int, BitMask> value;
    for (int i = 0; i < c.inputs; ++i)
        value.emplace(i, BitMask::unit(i));
    if (c.has_zero)
        value.emplace(c.zero_node, BitMask());

    std::unordered_map<int, std::array<int, 2>> operands;
    std::unordered_map<int, int> consumers;
    for (const auto &op : c.ops) {
        check_deadline(deadline);
        require(value.emplace(op[0], value.at(op[1]) ^ value.at(op[2])).second,
                "duplicate or unavailable rebalance node");
        operands.emplace(op[0], std::array<int, 2>{op[1], op[2]});
        ++consumers[op[1]];
        ++consumers[op[2]];
    }

    std::set<int> outputs(c.outputs.begin(), c.outputs.end());
    auto foldable = [&](int node) {
        return operands.count(node) && consumers[node] == 1 && !outputs.count(node);
    };

    RebalanceNetwork net(c.inputs);
    std::unordered_map<int, int> mapped;
    for (int i = 0; i < c.inputs; ++i)
        mapped.emplace(i, i);
    if (c.has_zero)
        mapped.emplace(c.zero_node, net.zero_node);

    std::vector<int> pool, work;
    for (const auto &op : c.ops) {
        check_deadline(deadline);
        int node = op[0];
        if (foldable(node) || mapped.count(node))
            continue;
        pool.clear();
        work.assign({operands.at(node)[0], operands.at(node)[1]});
        while (!work.empty()) {
            int current = work.back();
            work.pop_back();
            if (foldable(current)) {
                work.push_back(operands.at(current)[0]);
                work.push_back(operands.at(current)[1]);
                continue;
            }
            int fresh = mapped.at(current);
            if (fresh == net.zero_node) continue;
            auto duplicate = std::find_if(pool.begin(), pool.end(), [&](int id) {
                return net.masks.at(id) == net.masks.at(fresh);
            });
            if (duplicate == pool.end())
                pool.push_back(fresh);
            else
                pool.erase(duplicate);
        }
        mapped.emplace(node, accumulate(net, std::move(pool), deadline));
    }

    std::vector<int> result;
    result.reserve(c.outputs.size());
    for (auto node : c.outputs) {
        check_deadline(deadline);
        auto it = mapped.find(node);
        require(it != mapped.end(), "rebalance output is not available");
        require(net.masks.at(it->second) == value.at(node), "rebalance changed an output mask");
        result.push_back(it->second);
    }
    auto out = net.export_circuit(std::move(result));
    check_deadline(deadline);
    require(out.cost() <= c.cost(), "rebalance increased the gate count");
    require(depth_profile(out).depth <= depth_profile(c).depth,
            "rebalance increased circuit depth");
    return out;
}
} // namespace xd
