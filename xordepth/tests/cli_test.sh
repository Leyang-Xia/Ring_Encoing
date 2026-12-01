#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
tool="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
expect_fail() { if "$@" >"$tmp/out" 2>"$tmp/err"; then printf 'unexpected success\n' >&2; exit 1; fi; }

printf '0111\n1011\n1100\n' > "$tmp/matrix.txt"
printf '1111\n' > "$tmp/four.txt"

# --- rollout: depth-bounded CSE beam search & verification -----------------
"$tool" rollout "$tmp/four.txt" --depth 2 --beam 8 --branch 8 --max-rollouts 8 \
  --seed 0 --timeout 5 --output "$tmp/rollout.json" > /dev/null
grep -q '"method": "DEPTH_BOUNDED_ROLLOUT"' "$tmp/rollout.json"
grep -q '"status": "verified"' "$tmp/rollout.json"
grep -q '"depth_limit": 2' "$tmp/rollout.json"
grep -q '"max_rollouts": 8' "$tmp/rollout.json"
"$tool" verify "$tmp/rollout.json" | grep -q '"status": "verified"'

"$tool" rollout "$tmp/four.txt" --depth 2 --beam 4 --branch 4 --max-rollouts 4 \
  --no-timeout --rewrite-trials 40 --output "$tmp/rollout-rw.json" > /dev/null
grep -q '"timeout_seconds": 0' "$tmp/rollout-rw.json"
grep -q '"rewrite_trials": 40' "$tmp/rollout-rw.json"
"$tool" verify "$tmp/rollout-rw.json" | grep -q '"status": "verified"'

# Rollout supports depths > 30 up to 60 cleanly.
"$tool" rollout "$tmp/four.txt" --depth 40 --beam 2 --branch 2 --max-rollouts 2 \
  --no-timeout --output "$tmp/rollout-d40.json" > /dev/null
grep -q '"status": "verified"' "$tmp/rollout-d40.json"
grep -q '"depth_limit": 40' "$tmp/rollout-d40.json"
"$tool" verify "$tmp/rollout-d40.json" | grep -q '"status": "verified"'

"$tool" rollout "$tmp/four.txt" --depth 2 --max-rollouts 1 \
  --output "$tmp/rollout-budget.json" >/dev/null
grep -q '"rollout_stop": "budget"' "$tmp/rollout-budget.json"
"$tool" verify "$tmp/rollout-budget.json" | grep -q '"status": "verified"'

"$tool" rollout "$tmp/four.txt" --depth 1 --output "$tmp/rollout-infeasible.json" > /dev/null
grep -q '"status": "infeasible_by_lower_bound"' "$tmp/rollout-infeasible.json"
"$tool" verify "$tmp/rollout-infeasible.json" | grep -q '"result_status": "infeasible_by_lower_bound"'

"$tool" rollout "$root/data/matrices/gf8_10x10_expanded.txt" --depth 6 --beam 8 --branch 8 \
  --max-rollouts 64 --timeout 0.000001 --output "$tmp/timeout.json" > /dev/null || true
grep -q '"status": "timeout"' "$tmp/timeout.json"
grep -q '"cost": null' "$tmp/timeout.json"
! grep -q '"circuit"' "$tmp/timeout.json"
"$tool" verify "$tmp/timeout.json" | grep -q '"result_status": "timeout"'

# Tamper rejections on rollout results.
cp "$tmp/rollout-budget.json" "$tmp/tampered-attempts.json"
perl -0pi -e 's/"rollouts_attempted":\s*1/"rollouts_attempted": 0/' "$tmp/tampered-attempts.json"
expect_fail "$tool" verify "$tmp/tampered-attempts.json"

cp "$tmp/rollout.json" "$tmp/tampered-depth.json"
perl -0pi -e 's/"depth":\s*2/"depth": 99/' "$tmp/tampered-depth.json"
expect_fail "$tool" verify "$tmp/tampered-depth.json"

cp "$tmp/rollout.json" "$tmp/tampered-bound.json"
perl -0pi -e 's/"depth_lower_bound":\s*2/"depth_lower_bound": 99/' "$tmp/tampered-bound.json"
expect_fail "$tool" verify "$tmp/tampered-bound.json"

# --- frontier & audit ------------------------------------------------------
"$tool" frontier "$tmp/matrix.txt" --share 2,0 --output "$tmp/frontier.json" > /dev/null
grep -q '"pareto_front"' "$tmp/frontier.json"
grep -q '"target_masks"' "$tmp/frontier.json"
grep -q '"depth_lower_bound"' "$tmp/frontier.json"
"$tool" verify "$tmp/frontier.json" | grep -q '"candidates_verified"'

"$tool" audit "$tmp/frontier.json" --output "$tmp/audit.json" > /dev/null
grep -q '"rebalanced_depth"' "$tmp/audit.json"
before=$(shasum "$tmp/frontier.json" | cut -d' ' -f1)
"$tool" audit "$tmp/frontier.json" > /dev/null
test "$before" = "$(shasum "$tmp/frontier.json" | cut -d' ' -f1)"

"$tool" frontier "$tmp/matrix.txt" --share 2 \
  --also "$root/data/results/xordepth_full_threads4_mwsqpar_rerun_20261109/cauchy_7_4_direct.json" \
  --output "$tmp/also.json" > /dev/null
grep -q '"skipped"' "$tmp/also.json"

# --- dxsets: depth-bounded residual X-Sets CLI, verify, audit & tamper check -
"$tool" dxsets "$tmp/four.txt" --depth 2 --nstart 2 --thresh 0 --policy uber \
  --restarts 2 --top-k 2 --rewrite-trials 20 --threads 2 --seed 1 --no-timeout \
  --output "$tmp/dxsets.json" >/dev/null
grep -q '"method": "DEPTH_BOUNDED_DXSETS"' "$tmp/dxsets.json"
grep -q '"status": "verified"' "$tmp/dxsets.json"
"$tool" verify "$tmp/dxsets.json" | grep -q '"status": "verified"'
"$tool" audit "$tmp/dxsets.json" | grep -q '"status": "verified"'

"$tool" dxsets "$root/data/matrices/vandermonde_8to17_direct.txt" --depth 5 --policy mw_sq \
  --thresh 0 --nstart 0 --no-greedy-residual --mwsq-ties 0 \
  --endgame-work 512 --endgame-thresh 1 --endgame-nstart 2 \
  --beam 4 --branch 2 --beam-stride 4 --threads 2 --no-timeout \
  --output "$tmp/dxsets-beam.json" >/dev/null
grep -q '"mwsq_tie_limit": 0' "$tmp/dxsets-beam.json"
grep -q '"endgame_work": 512' "$tmp/dxsets-beam.json"
grep -q '"endgame_thresh": 1' "$tmp/dxsets-beam.json"
grep -q '"endgame_nstart": 2' "$tmp/dxsets-beam.json"
grep -q '"beam_width": 4' "$tmp/dxsets-beam.json"
grep -q '"branch_width": 2' "$tmp/dxsets-beam.json"
grep -q '"beam_stride": 4' "$tmp/dxsets-beam.json"
"$tool" verify "$tmp/dxsets-beam.json" | grep -q '"status": "verified"'
expect_fail "$tool" dxsets "$tmp/four.txt" --depth 2 --endgame-nstart 4 --output "$tmp/bad.json"
expect_fail "$tool" dxsets "$tmp/four.txt" --depth 2 --beam-stride 0 --output "$tmp/bad.json"

"$tool" dxsets "$tmp/four.txt" --depth 1 --output "$tmp/dxsets-infeasible.json" >/dev/null
grep -q '"status": "infeasible_by_lower_bound"' "$tmp/dxsets-infeasible.json"
"$tool" verify "$tmp/dxsets-infeasible.json" | grep -q '"status": "verified"'

cp "$tmp/dxsets.json" "$tmp/tampered-dxsets-depth.json"
perl -0pi -e 's/"depth_limit":\s*2/"depth_limit": 1/' "$tmp/tampered-dxsets-depth.json"
expect_fail "$tool" verify "$tmp/tampered-dxsets-depth.json"

# --- post-rewrite & merge across rollout, dxsets, and merged results -------
"$tool" post-rewrite "$tmp/rollout-budget.json" --rewrite-trials 4 --output "$tmp/post-rollout.json" >/dev/null
grep -q '"method": "POST_REWRITE"' "$tmp/post-rollout.json"
"$tool" verify "$tmp/post-rollout.json" | grep -q '"status": "verified"'

"$tool" post-rewrite "$tmp/dxsets.json" --rewrite-trials 4 --output "$tmp/post-dxsets.json" >/dev/null
grep -q '"method": "POST_REWRITE"' "$tmp/post-dxsets.json"
"$tool" verify "$tmp/post-dxsets.json" | grep -q '"status": "verified"'

"$tool" merge "$tmp/rollout.json" "$tmp/dxsets.json" "$tmp/post-rollout.json" \
  --output "$tmp/merged.json" >/dev/null
grep -q '"method": "MERGED_RESULT"' "$tmp/merged.json"
grep -q '"status": "verified"' "$tmp/merged.json"
grep -q '"published_candidates":' "$tmp/merged.json"
grep -q '"best_source":' "$tmp/merged.json"
grep -q '"incumbent_files":' "$tmp/merged.json"
"$tool" verify "$tmp/merged.json" | grep -q '"status": "verified"'
"$tool" audit "$tmp/merged.json" | grep -q '"status": "verified"'

"$tool" post-rewrite "$tmp/merged.json" --rewrite-trials 4 --output "$tmp/post-merged.json" >/dev/null
"$tool" verify "$tmp/post-merged.json" | grep -q '"status": "verified"'

# BASE target_masks may be exact uint64 numbers as well as decimal strings.
cp "$tmp/rollout.json" "$tmp/base-num.json"
perl -0pi -e 's/"target_masks":\s*\[\s*"\d+"\s*\]/"target_masks": [15]/' "$tmp/base-num.json"
grep -q '"target_masks": \[15\]' "$tmp/base-num.json"
"$tool" merge "$tmp/base-num.json" "$tmp/dxsets.json" \
  --output "$tmp/merged-num.json" > /dev/null
"$tool" verify "$tmp/merged-num.json" | grep -q '"status": "verified"'

# Tamper rejection on merged results.
cp "$tmp/merged.json" "$tmp/tampered-merge.json"
perl -0pi -e 's/"depth":\s*\d+/"depth": 99/' "$tmp/tampered-merge.json"
expect_fail "$tool" verify "$tmp/tampered-merge.json"

# --- rebalance: import an X-Sets schedule, verify, re-associate -------------
cat > "$tmp/xsets.txt" <<'EOF'
Targets Left 1.  New Element 1111 Edge Weight: 3
1000
0100
0010
0001
Schedule:
s0 = x0
s1 = x1
s2 = x2
s3 = x3
s4 = s0 + s1
s5 = s4 + s2
s6 = s5 + s3
b0 = s6
Total XOR operations: 3
EOF
"$tool" rebalance "$tmp/xsets.txt" --matrix "$tmp/four.txt" \
  --output "$tmp/rebalanced.json" > /dev/null
grep -q '"method": "XSETS_REBALANCE"' "$tmp/rebalanced.json"
grep -q '"cost": 3' "$tmp/rebalanced.json"
grep -q '"depth": 2' "$tmp/rebalanced.json"
grep -q '"depth_histogram"' "$tmp/rebalanced.json"
grep -q '"target_masks"' "$tmp/rebalanced.json"

cat "$tmp/xsets.txt" | "$tool" rebalance - --matrix "$tmp/four.txt" \
  --output "$tmp/rebalanced-stdin.json" > /dev/null
grep -q '"schedule": "<stdin>"' "$tmp/rebalanced-stdin.json"
grep -q '"depth": 2' "$tmp/rebalanced-stdin.json"

# --- historical DEPTH_BOUNDED_XSET_BEAM backward compatibility -------------
hist_verified="$root/data/results/xordepth_full_threads4_mwsqpar_rerun_20261109/dense_10x10_seed123.json"
hist_infeasible="$root/data/results/xordepth_full_threads4_mwsqpar_rerun_20261109/cauchy_7_4_direct.json"
"$tool" verify "$hist_verified" | grep -q '"result_status": "verified"'
"$tool" verify "$hist_infeasible" | grep -q '"result_status": "infeasible_by_lower_bound"'
"$tool" audit "$hist_verified" | grep -q '"status": "verified"'
"$tool" merge "$hist_verified" "$hist_verified" --output "$tmp/merged-hist.json" > /dev/null
"$tool" verify "$tmp/merged-hist.json" | grep -q '"status": "verified"'
"$tool" post-rewrite "$hist_verified" --rewrite-trials 4 --output "$tmp/post-hist.json" > /dev/null
"$tool" verify "$tmp/post-hist.json" | grep -q '"status": "verified"'

# --- error paths and retired CLI flags/commands ----------------------------
expect_fail "$tool" frontier "$tmp/matrix.txt"
expect_fail "$tool" frontier "$tmp/matrix.txt" --share abc --output "$tmp/bad.json"
expect_fail "$tool" frontier "$tmp/matrix.txt" --unknown-flag --output "$tmp/bad.json"
expect_fail "$tool" rollout "$tmp/four.txt" --depth 2 --max-rollouts 0 --output "$tmp/bad.json"
expect_fail "$tool" rollout "$tmp/four.txt" --depth 61 --output "$tmp/bad.json"
expect_fail "$tool" bounded "$tmp/four.txt" --depth 2 --output "$tmp/bad.json"
for flag in --greedy-restarts --greedy-mwsq --lookahead-width --lookahead-depth \
            --residual-pairs --residual-targets --allow-empty-toggle \
            --representations --rollout-mode --max-states --incumbent; do
  if [ "$flag" = "--greedy-mwsq" ] || [ "$flag" = "--allow-empty-toggle" ]; then
    expect_fail "$tool" rollout "$tmp/four.txt" --depth 2 "$flag" --output "$tmp/bad.json"
  else
    expect_fail "$tool" rollout "$tmp/four.txt" --depth 2 "$flag" 1 --output "$tmp/bad.json"
  fi
done
expect_fail "$tool" frontier "$tmp/absent.txt" --output "$tmp/bad.json"
expect_fail "$tool" frontier "$tmp/matrix.txt" --also "$tmp/absent.json" --output "$tmp/bad.json"
printf '01x\n' > "$tmp/bad.txt"
expect_fail "$tool" frontier "$tmp/bad.txt" --output "$tmp/bad.json"
printf '010\n0110\n' > "$tmp/ragged.txt"
expect_fail "$tool" frontier "$tmp/ragged.txt" --output "$tmp/bad.json"
expect_fail "$tool" rebalance "$tmp/xsets.txt" --output "$tmp/bad.json"
printf 'Schedule:\nb0 = x0\nb1 = x1\n' > "$tmp/short-schedule.txt"
expect_fail "$tool" rebalance "$tmp/short-schedule.txt" --matrix "$tmp/four.txt" \
  --output "$tmp/bad.json"
expect_fail "$tool" audit
expect_fail "$tool" verify "$tmp/matrix.txt"
expect_fail "$tool" bogus-command

printf 'CLI: rollout, dxsets, frontier, rebalance, post-rewrite, merge, audit, verify and compat checks passed\n'
