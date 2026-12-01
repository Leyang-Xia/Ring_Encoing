#include "xd/experiments.hpp"
#include "xd/xsets.hpp"
#include <cstdio>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <limits>
#include <sstream>

using namespace xd;


template <class F> void rejects(F f) {
    bool rejected = false;
    try {
        f();
    } catch (const std::exception &) {
        rejected = true;
    }
    require(rejected, "invalid input accepted");
}

int main() {
    try {
        // A chain of three gates and a balanced tree over the same four terms.
        auto chained = synthesize({BitMask(15)}, 4);
        require(chained.cost() == 3 && depth_profile(chained).depth == 3, "chained depth");
        require(depth_lower_bound({BitMask(15), BitMask(3)}) == 2, "lower bound");
        require(depth_lower_bound({BitMask(1)}) == 0, "single input bound");
        require(depth_lower_bound({BitMask(0)}) == 0, "zero row bound");
        ScheduleOptions options;
        auto balanced = synthesize_schedule({BitMask(15)}, 4, options);
        require(balanced.cost() == 3 && depth_profile(balanced).depth == 2, "balanced depth");
        balanced.verify({BitMask(15)});

        // Without sharing, every row is its own balanced tree.
        options.share_threshold = 0;
        BitRows disjoint{BitMask(15), BitMask(0xf0)};
        auto lone = synthesize_schedule(disjoint, 8, options);
        require(lone.cost() == (4 - 1) + (4 - 1), "no-sharing cost");
        lone.verify(disjoint);

        // Re-association keeps the gate count and shortens the chain.
        auto repaired = rebalanced(chained);
        require(repaired.cost() == chained.cost(), "rebalance kept the gate count");
        require(depth_profile(repaired).depth == 2, "rebalance shortened a chain");
        repaired.verify({BitMask(15)});
        require(rebalanced(repaired).cost() == repaired.cost(), "rebalance is stable");

        BitRows rows{BitMask(15), BitMask(9), BitMask(6), BitMask(0)};
        auto shared = synthesize(rows, 4);
        auto fixed = rebalanced(shared);
        fixed.verify(rows);
        require(fixed.cost() <= shared.cost(), "rebalance cost is non-increasing");
        require(depth_profile(fixed).depth <= depth_profile(shared).depth,
                "rebalance depth is non-increasing");

        // Regression: rebalanced() must not alias a shallow signal to an earlier
        // deeper producer of the same mask and thereby increase circuit depth.
        {
            Circuit depth_trap;
            depth_trap.inputs = 6;
            depth_trap.zero_node = 6;
            // Deep path computing x0^x1 at depth 3 using non-foldable intermediate outputs:
            // 7 = x0^x2 (d1), 8 = 7^x3 (d2, output), 9 = x1^x2 (d1), 10 = 9^x3 (d2, output),
            // 11 = 8^10 = x0^x1 (d3, output).
            // Later output computes x0^x1^x4^x5 at depth 2 via foldable leaves {x0,x1,x4,x5}:
            // 12 = x0^x1 (d1, foldable), 13 = x4^x5 (d1, foldable), 14 = 12^13 (d2, output).
            depth_trap.ops = {
                {{7, 0, 2}},
                {{8, 7, 3}},
                {{9, 1, 2}},
                {{10, 9, 3}},
                {{11, 8, 10}},
                {{12, 0, 1}},
                {{13, 4, 5}},
                {{14, 12, 13}},
            };
            depth_trap.outputs = {8, 10, 11, 14};
            BitRows trap_rows{BitMask(13), BitMask(14), BitMask(3), BitMask(51)};
            depth_trap.verify(trap_rows);
            auto trap_rebalanced = rebalanced(depth_trap);
            trap_rebalanced.verify(trap_rows);
            auto trap_profile = depth_profile(trap_rebalanced);
            require(trap_profile.depth <= 3 && trap_profile.output_depth.at(3) == 2,
                    "rebalance aliased a shallow pair to a deeper producer");
            require(trap_rebalanced.cost() <= depth_trap.cost(),
                    "rebalance regression increased gate count");
        }

        // A shared gate can be removed only by rewriting all of its consumers
        // as one transaction while preserving the hard depth limit.
        Circuit multi;
        multi.inputs = 4;
        multi.zero_node = 4;
        multi.ops = {{{5, 0, 1}}, {{6, 0, 2}}, {{7, 0, 3}}, {{8, 5, 2}}, {{9, 5, 3}}};
        multi.outputs = {6, 7, 8, 9};
        BitRows multi_rows{BitMask(5), BitMask(9), BitMask(7), BitMask(11)};
        multi.verify(multi_rows);
        auto rewritten = rewrite_depth_gates(multi, multi_rows, 2, 40);
        rewritten.verify(multi_rows);
        require(rewritten.cost() == 4, "shared-gate rewrite removes one gate");
        require(depth_profile(rewritten).depth <= 2, "shared-gate rewrite keeps depth");
        rejects([&] { rewrite_depth_gates(multi, multi_rows, 1, 40); });

        // Malformed circuits are rejected, not silently measured.
        rejects([] { depth_profile(Circuit()); });
        auto broken = chained;
        broken.ops[0][1] = 9999;
        rejects([&] { depth_profile(broken); });
        auto duplicated = chained;
        duplicated.ops.push_back(duplicated.ops[0]);
        rejects([&] { depth_profile(duplicated); });

        // Exact unsigned 64-bit JSON round-trips and boundary rejections.
        require(Json::parse("0").uint64() == 0, "uint64 JSON accepts zero");
        require(Json::parse("18446744073709551615").uint64() ==
                    std::numeric_limits<std::uint64_t>::max(),
                "uint64 JSON accepts UINT64_MAX exactly");
        require(Json(std::numeric_limits<std::uint64_t>::max()).uint64() ==
                    std::numeric_limits<std::uint64_t>::max(),
                "uint64 JSON roundtrips UINT64_MAX");
        for (const std::string text : {"-1", "-0", "1.0", "1e0", "18446744073709551616"}) {
            rejects([&] { (void)Json::parse(text).uint64(); });
        }

        // X-Sets schedule import: the "Schedule:" trailer of a Plank X-Sets
        // run parses into a Circuit, verifies against the matrix, and feeds
        // rebalanced() directly.
        {
            const char *schedule_path = "/tmp/xd_xsets_test_schedule.txt";
            const char *matrix_path = "/tmp/xd_xsets_test_matrix.txt";
            {
                std::ofstream out(schedule_path);
                out << "Targets Left 300.  New Element 0111 Edge Weight: 2\n";
                out << "1011\n1101\n";
                out << "Schedule:\n";
                out << "s0 = x0\n";
                out << "s1 = x1\n";
                out << "s2 = x2\n";
                out << "s3 = x3\n";
                out << "s4 = s0 + s1\n";
                out << "s5 = s4 + s2\n";
                out << "s6 = s5 + s3\n";
                out << "b0 = s6\n";
                out << "Total XOR operations: 3\n";
            }
            {
                std::ofstream out(matrix_path);
                out << "1111\n";
            }
            auto parsed = parse_xsets_schedule(schedule_path, 4);
            require(parsed.circuit.inputs == 4, "xsets input count");
            require(parsed.circuit.cost() == 3, "xsets gate count");
            require(parsed.declared_xor == 3, "xsets declared xor trailer");
            // b0 = s6 (node 6).
            require(parsed.circuit.outputs == std::vector<int>{6},
                    "xsets bindings in b order");
            BitRows xsets_rows{BitMask(0xF)};
            parsed.circuit.verify(xsets_rows);
            require(depth_profile(parsed.circuit).depth == 3,
                    "xsets chain keeps its original depth");
            auto repaired = rebalanced(parsed.circuit);
            repaired.verify(xsets_rows);
            require(depth_profile(repaired).depth == 2,
                    "rebalance shortens the imported chain");

            // The one-shot command verifies before and after and reports both.
            Json report = rebalance_xsets(schedule_path, matrix_path);
            require(report["method"].string() == "XSETS_REBALANCE",
                    "rebalance result method");
            require(report["original"]["cost"].int32() == 3 &&
                        report["original"]["depth"].int32() == 3,
                    "rebalance report of the original");
            require(report["rebalanced"]["cost"].int32() == 3 &&
                        report["rebalanced"]["depth"].int32() == 2,
                    "rebalance report after re-association");
            require(report["original"]["depth_histogram"]["3"].int32() == 1,
                    "original depth histogram");
            require(report["rebalanced"]["depth_histogram"]["2"].int32() == 1,
                    "rebalanced depth histogram");
            auto from_report = Circuit::from_json(report["circuit"]);
            from_report.verify(xsets_rows);

            // The parser also consumes a raw stream, e.g. a piped X-Sets run.
            {
                std::istringstream piped(
                    "Schedule:\ns0 = x0\ns1 = x1\ns2 = x2\ns3 = x3\n"
                    "s4 = s0 + s1\ns5 = s4 + s2\ns6 = s5 + s3\nb0 = s6\n"
                    "Total XOR operations: 3\nSchedule Depth: 3\n"
                    "# technique=UBER_XSET thresh=0 nstart=0 giveup=0 rows=1 cols=4 xor=3 depth=3\n");
                auto streamed = parse_xsets_schedule(piped, 4);
                require(streamed.circuit.cost() == 3 && streamed.declared_xor == 3,
                        "streamed xsets parse");
                require(streamed.declared_depth == 3, "streamed depth trailer");
                streamed.circuit.verify(xsets_rows);
                // A disagreeing depth trailer is caught by the command.
                {
                    std::istringstream bad_stream(
                        "Schedule:\nb0 = s1\nSchedule Depth: 9\n");
                    rejects([&] {
                        Json report = rebalance_xsets(bad_stream, "bad", matrix_path);
                        (void)report;
                    });
                }
            }

            // An output gate is never folded away: a chain of two outputs
            // keeps its depth even after re-association.
            {
                std::ofstream out(schedule_path);
                out << "Schedule:\n";
                out << "s0 = x0\ns1 = x1\ns2 = x2\ns3 = x3\n";
                out << "s4 = s0 + s1\ns5 = s4 + s2\ns6 = s5 + s3\n";
                out << "b0 = s6\nb1 = s5\n";
            }
            {
                std::ofstream out(matrix_path);
                out << "1111\n1110\n";
            }
            auto chained_outputs = parse_xsets_schedule(schedule_path, 4);
            BitRows chain_rows{BitMask(0xF), BitMask(0x7)};
            chained_outputs.circuit.verify(chain_rows);
            auto kept = rebalanced(chained_outputs.circuit);
            kept.verify(chain_rows);
            require(depth_profile(kept).depth == 3,
                    "rebalance keeps output-gate chains");

            // Malformed schedules are rejected, not silently accepted.
            auto bad = [&](const char *text) {
                std::ofstream out(schedule_path);
                out << text;
                rejects([&] { parse_xsets_schedule(schedule_path, 4); });
            };
            bad("s0 = x0\n"); // no Schedule: header
            bad("Schedule:\ns0 = s1 + s2\n"); // use before definition
            bad("Schedule:\ns0 = x9\n"); // input index out of range
            bad("Schedule:\ns0 = s0 + x0\n"); // self reference before definition
            bad("Schedule:\ns0 = x0\ns0 = x1\n"); // redefinition
            bad("Schedule:\nb0 = x0\nb0 = x1\n"); // duplicate binding
            bad("Schedule:\ns0 = x0\ns0 = x0 ~ x1\n"); // unrecognized line
            bad("Schedule:\ns0 = x0 + x1\nTotal XOR operations: 9\n"); // trailer mismatch
            bad("Schedule:\nb1 = x0\n"); // binding gap: b0 missing

            // Target count must match the matrix in the command wrapper.
            {
                std::ofstream out(matrix_path);
                out << "1111\n1110\n0001\n";
            }
            {
                std::ofstream out(schedule_path);
                out << "Schedule:\nb0 = x0\nb1 = x1\n";
            }
            rejects([&] { rebalance_xsets(schedule_path, matrix_path); });

            std::remove(schedule_path);
            std::remove(matrix_path);
        }

        std::cout << "xd: depth metrics, balanced scheduling and re-association passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
