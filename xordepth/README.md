# xordepth：XOR 门数与关键路径深度

固定 GF(2) 线性变换的两种成本可以同时度量：

- **门数**：线路上实际的二输入 XOR 门个数，决定软件实现的工作量与硬件实现的面积；
- **深度**：从输入到输出的最长 XOR 门链，决定组合逻辑的关键路径。

现有 XOR 最小化工作（Plank 式 CSE、X-Sets/Uber 一类搜索）只优化前者。这个实验把两者放进同一个读数里，回答三个具体问题：

1. 现有线路在 `(门数, 深度)` 平面上落在哪里；
2. 在**不增加任何门**的前提下，深度还能压低多少；
3. 要再往下压，需要付出多少门。

这是一个独立实验：它不参与仓库其他命令行、证据文件或验证流程。xordepth 自己实现精确 JSON、任意长度 bit mask、线路构造、Plank 式 CSE 和验证逻辑。

## 构建

```bash
cd xordepth
make -j4          # 生成 build/xordepth
make test         # 单元检查 + CLI 检查 + 12 矩阵 sample
make test-full    # 再运行 57 矩阵完整集合
```

只依赖 C++17 编译器和 GNU Make。xordepth 可以在没有仓库其他 core 源码的情况下单独编译。

## 架构与用法

核心由两个深度硬约束引擎与两个后处理算子组成：

- **引擎 `dxsets`**：基于 GF(2) 残差基分拆与 Kraft 深度预算的 X-Sets（Find_Two / `uber` / `uber_shallow` / `bp` / `mw_sq`）启发式搜索；
- **引擎 `rollout`**：基于列 bitset 交集与浅 CSE 补全的 Kraft 有界 rollout beam 搜索（`--beam` / `--branch` / `--max-rollouts`，支持深度 `0..60`）；
- **后处理 `rebalance` & `post-rewrite`**：单消费者累加树重结合（`rebalanced`）与保留深度上限的多消费者共享门重写（`rewrite_depth_gates`）；
- **`frontier` / `merge` / `audit` / `verify`**：无约束 CSE 前沿、多结果零搜索合并、只读深度审计以及所有当前与历史证书的逐门符号验证。

```bash
# 1. 深度硬约束残差 X-Sets 搜索（支持内联后重写）
./build/xordepth dxsets data/matrices/generated/dense_100x100_seed123.txt \
  --depth 6 --policy uber_shallow --nstart 2 --restarts 4 \
  --rewrite-trials 2000 --threads 4 --no-timeout --output /tmp/dxsets.json
./build/xordepth verify /tmp/dxsets.json

# 2. 深度硬约束 rollout beam 搜索（大矩阵 / 宽矩阵低延迟首选）
./build/xordepth rollout data/matrices/generated/kp4_300x200.txt \
  --depth 8 --max-rollouts 128 --beam 4 --branch 6 --seed 1 \
  --no-timeout --output /tmp/rollout.json
./build/xordepth verify /tmp/rollout.json

# 3. 共享门后重写与多引擎结果合并
./build/xordepth post-rewrite /tmp/rollout.json --rewrite-trials 2000 --output /tmp/post.json
./build/xordepth merge /tmp/rollout.json /tmp/dxsets.json /tmp/post.json --output /tmp/merged.json
./build/xordepth verify /tmp/merged.json

# 4. 一个矩阵的计数–深度前沿与只读审计
./build/xordepth frontier data/matrices/vandermonde_8to17_direct.txt \
  --share 2,3,0 --also ../data/certificates/structured_ring_example.json \
  --output /tmp/frontier.json
./build/xordepth audit /tmp/frontier.json --output /tmp/audit.json
```

`MATRIX.txt`：每行一个输出，每列一个输入，只允许 `0`/`1` 与空白。

- `dxsets` 参数：`--depth D`（硬深度上限）、`--policy uber|uber_shallow|bp|mw_sq`、`--nstart 0..3`、`--thresh N`、`--max-reps N`、`--top-k N`、`--restarts N`、`--threads N`、`--no-greedy-residual`、`--rewrite-trials N`。
- `rollout` 参数：`--depth D`（`0..60`）、`--max-rollouts N`（默认 64）、`--beam N`（默认 64）、`--branch N`（默认 16）、`--rewrite-trials N`、`--seed N`、`--timeout SEC` / `--no-timeout`。
- `merge BASE.json CANDIDATE.json... --output FILE` 零搜索时间合并多个已有 verified 结果，逐门验证后按 `(门数, 深度)` 取最优输出 `MERGED_RESULT`。
- `verify FILE.json` 自动分派校验 `DEPTH_BOUNDED_DXSETS`、`DEPTH_BOUNDED_ROLLOUT`、`MERGED_RESULT`、`POST_REWRITE`、`frontier` 以及历史 `DEPTH_BOUNDED_XSET_BEAM` 证书。

## 目录

```text
include/xd/          基础类型、深度/约束接口与实验接口
src/xd_depth.cpp     深度度量、下界与平衡 CSE 调度
src/xd_dxsets.cpp    深度硬约束残差基 X-Sets 引擎
src/xd_rollout.cpp   深度硬约束列 bitset rollout beam 引擎
src/xd_rebalance.cpp 单消费者累加锥重结合
src/xd_rewrite.cpp   深度约束下的多消费者共享门重写
src/xd_xsets.cpp     Plank X-Sets Schedule 解析与重结合导入
src/xd_frontier.cpp  前沿、合并、后重写、审计与全类型证据验证
apps/xordepth.cpp    命令行入口
tests/               单元、矩阵套件、CLI 与独立性检查
data/matrices/       实验输入（01 矩阵）
data/results/        测量结果（历史证书只读保留，含完整线路与目标掩码）
docs/                方法、证明与完整数据
```

方法与背景见 [技术手册](docs/technical-manual.md)、[深度硬约束搜索](docs/depth-bounded-search.md)、[rebalance 模块](docs/rebalance.md)、[深度约束后的共享门重写](docs/rewrite-depth-gates.md) 和 [矩阵测试集合](docs/matrix-suite.md)。

## 边界

- 深度是**门级逻辑深度**：二输入 XOR、单位延迟、扇出无代价。真实现件还要 LUT 映射、扇出驱动、布线与流水，本实验的结论只是第一层近似。
- 所有数字都是启发式上界。`depth_lower_bound` 很弱（只看单行权重），`深度 = 下界 + 1` 不代表接近最优。
- 重结合不改变任何输出的功能、不增加门数，因此不会改变原有效果的任何计数结论。
- `cost` 不计输入/输出接线、补零与输出别名。
