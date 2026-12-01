# KP4 300×200 完整收尾预算实验

固定输入为 `data/matrices/generated/kp4_300x200.txt`（相对 `xordepth/`），SHA-256 为 `40761ee587f563f08f27983afb43e3e5cbea6f5d992ab7989e8840c0240f1ca5`。每条电路均须计算同序的 300 个输出，成本为从 200 个输入到这些输出的活 XOR 总数。深度上限记作 D，实际最大输出深度记作 d。每次对一个状态执行完整收尾消耗一次预算，包括根状态。

以下命令从仓库根目录执行。使用包含 `--max-rollouts`、`--rollout-mode` 和 `post-rewrite` 的 Release 构建，依赖 Bash、jq、shasum 和系统的 /usr/bin/time。先用 `--list` 查看计划，此命令不需要构建。

```sh
driver=xordepth/tests/kp4_rollout_matrix.sh
"$driver" --list
make -C xordepth
export XORDEPTH="$PWD/xordepth/build/xordepth"
export KP4_OUT="$PWD/xordepth/data/results/kp4_carbon"
```

### 1. 建立 MW_SQ 参照

在取得完整的 MW_SQ 0 0 0 原始 schedule 后，使用同一矩阵校验原始和重平衡后的电路。保存结果到独立的新目录，记录每个候选的活门数、实际深度和 300 个输出的深度分布。只有满足相同上限的电路才可作该档的门数参照。单独的 8241 门计数无法确定可比的深度档位。[重平衡用法](rebalance.md)

```sh
reference=$(mktemp -d)
"$XORDEPTH" rebalance "$schedule" --matrix xordepth/data/matrices/generated/kp4_300x200.txt --output "$reference/mw.json"
```

### 2. 单次收尾与内存试跑

```sh
"$driver" --pilot
```

`pilot.tsv` 包含 seed 0 的四个探针。C0 和 C1 在 D=8、B=1 只完成根状态。C2 和 C3 在 D=13、B=17 测试跨行候选。低档宽度为 4，根加上四个满宽层共 17 次收尾。用峰值 RSS 检查 500 MiB 目标和 1 GiB 参考线。试跑数据单独保存。[历史对照](../data/results/kp4_300x200_followup/README.md)

### 3. 固定预算主矩阵

| 模式 | 候选与收尾 | D | 两档预算 × 三个 seed |
|---|---|---|---:|
| 0 · C0-Base | 普通 pair，浅层优先 CSE | 8、13 | 12 |
| 1 · C1-KraftCSE | 普通 pair，Kraft CSE | 8、13 | 12 |
| 2 · C2-SynBridge | 语法桥接和多行 toggle | 8、13 | 12 |
| 3 · C3-SemHub | 语义 hub 和残差桥接 | 8 至 13 | 36 |

收尾取每行排序后的第一条表示。在每行的 Kraft 负载内选择性替换，并使用按行出现的位集维护对索引。C1–C3 在最多八条高支持度候选中比较净项减少、归一化 Kraft 消耗和临近输出的进展。已存在的掩码可直接复用。完成后从输出回溯裁剪死门，以活门数和剩余项总数给 Beam 状态排序。

跨表示通道各保留至多 16 个候选，保留分通道名额。C2 的桥接用一个实际供体作二跳过滤，并将至多四个受体合在一次翻转中。C3 在每次展开时检查至多八个前序近邻行，以及已物化的内部中枢。非零 seed 只采样各通道的精英带。以上参数用于限制单次收尾及展开耗时，核验按实际完成的电路进行。

B=128 使用 beam/branch=4/6，B=1024 使用 8/8。各档均运行 seed 0、1、2。每格固定一个线程、一次 restart、4 个表示，使用 `--greedy-restarts 0 --rewrite-trials 0 --no-timeout`，不加载外部 incumbent。模式、宽度和分支参数由 CLI 解释。比较两个预算时，宽度和分支数也随之改变。

```sh
"$driver" --cell 2 128 13 1   # 模式、预算、深度上限、seed
"$driver" --all
```

也可并行执行不同格子。下例同时运行最多四个单线程进程，每格写独立证书、计时和 `cMODE-bB-dD-sSEED.tsv`。全部退出成功后，串行的 `--all` 复核并汇总；中途退出后也可单独调用 `--all` 复用已完成格子并补齐其余格子。记录对比耗时时所用的并发度。

```sh
"$driver" --list | xargs -n 4 -P 4 "$driver" --cell && "$driver" --all
```

`--all` 产生 72 行数据的 `summary.tsv`。每行含预算、实际收尾次数、停止原因、展开轮数、最佳活门数、对应的实际深度、墙钟秒数及峰值 RSS 字节数。两列 JSON 数组按 d=8、9、10、11、12、13 排列，分别给出各实际深度的已验证候选数和其中的最少活门数。同一电路多次发布可多次计数。空桶记 0 和 null，超过该行 D 的位置也按此规则补齐。以相同 mode、B、seed 比较不同 D；结合计数和最小值区分深层候选覆盖与门数改善。结果给出启发式上界。

macOS 采用 `/usr/bin/time -lp` 中的 real 和 maximum resident set size（字节）；Linux 使用 GNU time 的 %e 和 %M（KiB 换算为字节）。计时仅覆盖生成结果的 CLI 进程。独立 verify、摘要和缓存复核均在计时之外。

每个已完成格子占一个目录，含原始 `result.json`、`timing.txt`、记录参数及输入和可执行文件摘要的 `request`、以及 `SHA256`。驱动先执行 verify 并核对有序的 KP4 目标掩码字符串摘要，再检查参数、verified 状态、实际收尾次数等于 B 且停止原因为 budget。完整目录通过同文件系统的重命名发布。恢复时检查请求和文件摘要并重新 verify，沿用原计时。任何失败或不匹配都会中止；可用新输出目录保留旧记录并重跑。未跑满预算的结果无法进入同预算对照，失败或超时均不能推断门数下界。

每格通过独立的 `.<格子名>.lock` 符号链接互斥；重复启动同一格会报告冲突。若进程被强杀，可用 `cat` 读取该格锁所指的主机名和 PID，确认对应进程已退出后删除这个锁链接。遗留的隐藏暂存目录不会参与选优。

### 4. 对 C3 两端点做相同预算的 rewrite

```sh
"$driver" --step4
```

D=8 和 D=13 各从本档 C3 的两个预算、三个 seed 中选出全局最佳电路。先按活门数，再按实际深度、预算、seed 升序打破平局。驱动要求各端点六条记录都已完成、匹配当前运行配置且通过复核。每个端点执行一次以下命令，生成独立的 frontier JSON。

```sh
"$XORDEPTH" post-rewrite "$winning_result" --rewrite-trials 12378 --output "$new_file"
"$XORDEPTH" verify "$new_file"
```

历史对照在 40000 次上限下实际用了 12378 次尝试。此处两端都明确给定 12378 次上限，实际用量见结果字段 `rewrite_trials_used`。读取唯一的 `candidates[0]`，复核其活门数和实际深度，输出 `step4.tsv`，可按来源格子追溯 rewrite 前后的完整电路。D=13 的全局赢家可以落在较浅的实际深度。若另行研究具体深度桶，可从已验证记录中按该桶的非空 `min_cost_by_depth[d]` 选取最低门数的记录，再给 post-rewrite 增加 `--depth "$d"` 读取该桶见证，并保存至单独的新文件后 verify。该参数选择输入见证，输出仍遵守原 D。
