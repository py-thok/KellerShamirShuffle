# AGENT_TARGET

## 目标

本仓库后续工作的目标是：

1. 删除 `my_shuffle_1` 的实现、测试、文档和工具链依赖。
2. 将 `my_shuffle_2` 的初始化阶段改为基于 `keller` 路径，而不是继续依赖当前 `perm_mat_handle + permute_on` 这套批处理初始化。
3. 将项目从当前的 semi-honest 原型推进到 malicious secure，而不是只做“接口名改了但安全模型没变”的表面迁移。

这三个目标应按顺序推进，但第 3 点必须从一开始就约束设计，否则第 2 点很容易做成一个新的 semi-honest 变体。

## 当前项目判断

### 1. 当前安全模型

仓库当前是明显的 semi-honest 实现，核心依据如下：

- `README.md` 已明确声明 `semi-honest security`。
- `mpc_comm` 的 `share / recon / recon_for / mul / reduce / prepare_rand_*` 都默认各方按协议发送正确消息，没有一致性证明、MAC、sacrifice、VSS commitment、complaint/abort 机制。
- `my_shuffle_2` 在线阶段是明文链式传递：每个 party 本地应用自己的 `my_perm`，然后把 `y_i` 发给下一个 party。当前没有机制证明发送的 `y_i` 确实等于 `pi_i(z_i + y_{i-1})`。

结论：如果不先补齐底层 MPC 校验与 `my_shuffle_2` 链路校验，项目不能声称 malicious secure。

### 2. 当前协议分层

- `include/my_permute.h`
  - 把单方 permutation 编译成 Benes 分解后的 secret-shared permutation matrices。
- `include/my_shuffle_1.h`
  - 本质是把每个 party 的 permutation 逐个做 `permute_on`，是一个完整的 n-party shuffle。
- `include/my_shuffle_2.h`
  - 离线阶段：采样每方 `pi_i`，生成 `r_i`、`pi_i(r_i)`、`z_i`。
  - 在线阶段：`z_1` 打开给 `P1`，之后各方顺着链本地 permute 并转发，最后广播并重新加上 `pi_n(r_n)`。
- `include/keller_shuffle.h`
  - 也是 Benes-based precompute + online apply，但固定 `batch_size = 1`，结构上更接近“稳定、可验证的初始化路径”。
- `include/rpm_shuffle.h`
  - 已有 `verify_perm_mat_mpc`，说明仓库里已经存在“验证 permutation matrix 结构”的原型思路。
  - 但它依赖的 `mul / recon` 自身仍是 semi-honest，所以不能直接把项目升级成 malicious secure。

### 3. `my_shuffle_1` 的依赖面

`my_shuffle_1` 不只是一个头文件，当前还连着下面这些入口：

- `include/my_shuffle_auto.h`
- `tests/test_my_shuffle_1.cpp`
- `tests/test_my_shuffle_auto.cpp`
- `tests/test_rand_waste.cpp`
- `tools/opt_batch.cpp`
- `tools/benchmark_shuffle.cpp`
- `scripts/run_benchmarks.sh`
- `CMakeLists.txt`
- `README.md`
- `include/mpc_communicator.ipp` 的 resource clear / prepare 流程

结论：删掉 `my_shuffle_1` 时，必须同步处理 benchmark、auto batch、测试和 manifest prepare 流程，不能只删协议文件本身。

## 对“my_shuffle_2 用 keller 作为初始化”的工作假设

这里先固定一个推荐假设，后续实现默认按这个方向推进：

- 推荐解释：
  - “用 keller 作为初始化”指的是把 `instantiate_shuffle_2_resources()` 内部当前基于 `create_perm_mat_resource(..., batch_size)` 的初始化路径，替换成 Keller 风格的预计算和应用路径。
  - 也就是：`my_shuffle_2` 的 offline bootstrap 改为复用 `keller` 的 Benes 预计算思路，并在 malicious 路径上挂接 permutation verification。

- 这个解释的理由：
  - 它正好对应 `my_shuffle_2` 当前最容易替换的 seam：离线初始化。
  - 它与“删掉 `my_shuffle_1`”是同一方向的清理：不再保留一套独立的 batch-based shuffle 初始化。
  - 如果 Keller 初始化完全替代当前 batch 初始化，那么 `my_shuffle_2` 的 `batch_size` 大概率也会失去意义。

- 另一种可能解释：
  - 在线前先对 payload 做一次完整 `keller_shuffle`，再进入 `my_shuffle_2` 链式阶段。
  - 这是更大的协议改动，会影响 API、复杂度和安全证明，不建议在未确认前直接走这条路。

后续若无额外指示，默认采用上面的“替换 offline bootstrap”解释。

## 推荐执行路径

### Phase 0: 先收缩协议表面

目标：把仓库里“已经决定要删”的部分先从公共接口和工具链里剥离出来。

要做的事：

1. 删除 `my_shuffle_1` 相关实现与测试：
   - `include/my_shuffle_1.h`
   - `src/my_shuffle_1.cpp`
   - `tests/test_my_shuffle_1.cpp`
2. 从 `mpc_comm::prepare()` 和 `clear_resource()` 去掉 `shuffle_descriptors` / `clear_shuffle_resources()` / `instantiate_shuffle_resources()` 相关路径。
3. 清理所有 public entry：
   - `my_shuffle_1_auto`
   - benchmark 协议名 `my_shuffle_1_auto`
   - `run_benchmarks.sh` 中的 `my_shuffle_1_auto`
   - `README.md` 对 `my_shuffle_1_auto` 的说明
4. 更新 `CMakeLists.txt`，删掉 `test_my_shuffle_1` 和相关编译源。

验收标准：

- 全仓 `rg "my_shuffle_1"` 只剩迁移说明或兼容性占位，不再有正式代码路径。
- build/test/benchmark 不再要求 `my_shuffle_1` 存在。

### Phase 1: 把 `my_shuffle_2` 的初始化改成 Keller 路径

这是核心结构改造。

建议做法：

1. 重写 `shuffle_2_handle`，去掉当前对 `perm_mat_handle` 的依赖。
   - 当前字段：
     - `perm_handles`
     - `my_perm`
     - `my_z`
     - `r_1`
     - `pi_n_r_n`
   - 目标是把初始化所需的 permutation precompute 改成 Keller 风格的数据结构，避免再走 `my_permute` 的 batch 资源。

2. 在 `instantiate_shuffle_2_resources()` 中复用 Keller 的 Benes 预计算思路：
   - 为每个 party 采样 permutation。
   - 生成 Keller-style precomputed permutation resource。
   - 用这条路径得到 `pi_i(r_i)`，再继续构造 `z_i`、`r_1`、`pi_n(r_n)`。

3. 重新评估 `my_shuffle_2` API 是否还需要 `batch_size`。
   - 当前 `batch_size` 只在 offline bootstrap 中起作用。
   - 如果初始化完全切到 Keller，推荐直接删除 `batch_size` 参数。
   - 这样可以同步删除：
     - `include/my_shuffle_auto.h`
     - `include/opt_batch_table.h`
     - `tools/opt_batch.cpp`
     - `opt_batch_table.csv`
   - 如果为了平滑迁移短期保留 wrapper，也应把它们标成 transitional compatibility layer，而不是长期接口。

4. 更新测试和 benchmark：
   - `tests/test_my_shuffle_2.cpp`
   - `tests/test_my_shuffle_auto.cpp`（很可能整体删除或改名）
   - `tests/test_rand_waste.cpp`
   - `tools/benchmark_shuffle.cpp`
   - `scripts/run_benchmarks.sh`
   - `README.md`

推荐结果：

- `my_shuffle_2` 成为主协议。
- `keller_shuffle` 可以保留为独立 baseline，也可以只保留其内部初始化组件；这取决于后续 benchmark 是否还需要单独比较 Keller。

### Phase 2: 提炼可复用的 permutation verification

在进入 malicious secure 改造前，先把“验证 permutation matrix”的逻辑抽成公共组件。

建议：

1. 把 `rpm_shuffle.h` 中的 `verify_perm_mat_mpc` 提炼到公共 helper。
2. 让 Keller 初始化路径对所有 secret-shared permutation matrices 执行结构验证：
   - boolean check
   - row sum = 1
   - column sum = 1
3. 统一 manifest 记账，避免 verification 逻辑只在 runtime 生效、manifest 却漏算随机数和 round。

注意：

- 这一步只能算“malicious groundwork”。
- 因为验证本身仍依赖现有 `mul/recon`，它还不是完整 malicious secure。

### Phase 3: 真正把底层 MPC 提升到 malicious secure

这里是整个项目里最重的部分，也是不能跳过的部分。

必须覆盖的面：

1. `share / recon / recon_for / broadcast`
   - 需要防止恶意 party 发送不一致 share、伪造 opening、定向发不同值。
   - 至少要有可检测的一致性机制；理想上需要 VSS/commitment 或 authenticated sharing。

2. `mul / reduce / prepare_rand_double`
   - 当前乘法和 degree reduction 依赖 semi-honest 预处理。
   - malicious 版本必须给 triple / correlated randomness 加 sacrifice 或等价验证。

3. `prepare_rand / prepare_rand_bit / prepare_rand_selvec / prepare_rand_inv`
   - 这些预处理目前默认各方诚实生成。
   - malicious secure 需要让“随机资源本身”也变成可验证资源。

4. abort 语义
   - 一旦校验失败，协议必须能 deterministic abort。
   - 不能继续运行并给出未定义结果。

建议实现策略：

- 引入一个明确的 security mode，而不是在旧函数里静默混入 malicious 行为。
- 先让 manifest / prepare / runtime_mani 支持 malicious 资源类型和额外校验开销。
- 再把底层 primitive 逐步切换到 malicious 实现。

### Phase 4: 把 `my_shuffle_2` 在线链路补成可验证

这是 malicious secure 下 `my_shuffle_2` 的关键难点。

当前风险：

- `P_i` 在在线阶段拿到明文 `y_{i-1}` 与 `z_i` 后，本地计算 `y_i` 并发给下家。
- 恶意 `P_i` 可以：
  - 使用错误 permutation；
  - 发送和声明不一致的 `y_i`；
  - 直接发送任意向量；
  - 破坏输出但不被检测。

因此，单靠“离线初始化改成 Keller + 验证 permutation matrix”仍然不够。

推荐方向二选一：

1. 强校验路线，优先推荐：
   - 把每一步 `y_i = pi_i(z_i + y_{i-1})` 改成可验证的 MPC 子协议。
   - 即使这会增加在线通信，也比保留当前无法证明正确性的明文链更可靠。

2. 保留链式明文路线，但补证明：
   - 需要让每个 party 对“我确实按承诺的 permutation 作用了输入”给出可验证证明。
   - 这会涉及 commitment / MAC / random linear check / cut-and-choose 一类机制。
   - 从当前代码基线出发，实现复杂度明显更高。

没有完成这一步，不应把 `my_shuffle_2` 标成 malicious secure。

## 推荐文件改动清单

### 一定会改

- `include/my_shuffle_2.h`
- `include/keller_shuffle.h`
- `include/mpc_manifest.h`
- `include/mpc_communicator.h`
- `include/mpc_communicator.ipp`
- `tools/benchmark_shuffle.cpp`
- `CMakeLists.txt`
- `README.md`

### 很可能删除或大改

- `include/my_shuffle_1.h`
- `src/my_shuffle_1.cpp`
- `tests/test_my_shuffle_1.cpp`
- `include/my_shuffle_auto.h`
- `include/opt_batch_table.h`
- `tools/opt_batch.cpp`
- `opt_batch_table.csv`
- `tests/test_my_shuffle_auto.cpp`

### 需要补新测试

- 恶意 permutation matrix 被检测到
- 恶意 opening / inconsistent reconstruction 被检测到
- 恶意 chain message 被检测到
- `my_shuffle_2` 在 malicious mode 下仍保持 permutation correctness
- manifest / round / rand accounting 在新协议下仍正确

## 验收标准

### 目标 1: 删掉 `my_shuffle_1`

- 编译、测试、文档、benchmark 都不再依赖 `my_shuffle_1`。

### 目标 2: `my_shuffle_2` 用 Keller 初始化

- `my_shuffle_2` 的 prepare 路径不再依赖 `perm_mat_handle + batch_size` 初始化。
- 如果 `batch_size` 已无意义，应从 API 和工具链中删除，而不是保留死参数。

### 目标 3: 项目进入 malicious secure

至少要满足：

- 底层 opening / multiplication / preprocessing 有恶意行为检测机制。
- `my_shuffle_2` 在线链路中的恶意偏离会被检测并 abort。
- 测试中可以构造故意作弊的 party，并验证系统确实失败而不是静默给错结果。

## 实施顺序建议

推荐按下面的 PR/里程碑切分：

1. PR-1: 删除 `my_shuffle_1`，清理 benchmark / auto / docs。
2. PR-2: 把 `my_shuffle_2` 的 offline bootstrap 改成 Keller 初始化，并决定是否彻底删除 `batch_size`/`opt_batch`。
3. PR-3: 抽出 permutation verification 公共模块，并接到 Keller / `my_shuffle_2` 初始化路径。
4. PR-4: 升级底层 MPC primitive 到 malicious secure。
5. PR-5: 升级 `my_shuffle_2` 在线链路，使其在 malicious model 下可验证。
6. PR-6: 更新 benchmark、文档和最终安全声明。

## 关键提醒

不要把“用了 Keller 初始化”误当成“已经 malicious secure”。

当前代码里，真正决定 malicious 与否的不是 shuffle 的名字，而是：

- 底层 share/recon/mul/preprocess 是否可验证；
- `my_shuffle_2` 在线链上的每一步变换是否可验证；
- 失败时是否会 abort。

后续实现必须围绕这三点展开。
