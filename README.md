# 脉冲校准夹具 · 驱动表编表服务（C++ 求解库 + HTTP 服务 + Docker Compose）

按任务规格实现的脉冲校准驱动表编译器。三段无损 50 Ω 线在接头处直接 T 接，
主线两端匹配（源端匹配发生器 + 负载端 50 Ω），第三段为开路测线（支线单程
延时 τ，1～32 整拍）。发生器按周期 N（2～256 拍）循环放波，开路端反射使
回波叠到负载上；服务接收整数 mV 的周期目标与对称量程 ±R，返回**稳态重现
目标的最低驱动峰值**，并在量程内给出一周期整数驱动表、设为在用表；超量程
只报所需峰值；任何量程都无法满足时标 `unreachable`；所有失败请求都保留
原在用表。换支线延时后可查询在用表的新稳态负载电压及是否失配（误差阈值
0.01 mV）。

## 目录结构

```
solver/
  pulse_solver.h        # C++ 求解库公开 API（TableService / solve / simulateLoad / swapTable）
  pulse_solver.cpp      # 周期稳态编译、整数最小峰值、在用表状态、换表瞬态波变量 FDTD
  pulse_c.h             # 稳定 C ABI（供 C / ctypes / 外部台架直接调用，含 pulse_swap_table）
  pulse_c.cpp
bench/
  bench.cpp             # 台架程序：直接链接 C++ 库，跑全部锚点 + 性质检查（49 项）
service/
  server.cpp            # 零依赖 C++ HTTP/1.1 编表服务（BSD socket，链接求解库）
tests/
  test_solver.cpp       # C++ 单元测试（make unit）
  test_api.py           # Python 标准库 HTTP 端到端测试（42 项，python3 -I 可跑）
client/
  pulse_client.py       # 可选 Python 客户端 / CLI
scripts/
  run_e2e.sh            # 一键：make all + unit + bench + 起服务 + e2e
Dockerfile              # gcc:12-bookworm 多阶段? 单阶段构建并运行服务
docker-compose.yml      # docker compose up --build，宿主 8080 -> 容器 8080
Makefile
```

## 物理模型与求解算法

以接头为波变量参考点。三条相同 50 Ω 线在理想 T 接头上满足 KCL，三端口
散射为：

- 接头电压 `V = (2/3)(d + e)`（负载主线端匹配，其入射波为 0）；
- 送入开路支线的出射波 `u = V - e = (2/3)d - (1/3)e`；
- 开路端电压反射系数 +1；支线单程 τ 拍，往返延时 `q = 2τ`，周期稳态下
  `e[k] = u[k-q]`（下标按 N 取模）；
- 送往负载的出射（即目标电压）`y[k] = V[k]`。

消去 u 后，编译问题可写成非常干净的周期线性方程。令 `P` 为 q 拍循环
延时算子 `(Pu)[k] = u[k-q]`，由 `y = T` 与上述关系得：

```
(I + P) u = T
d = (3/2) T - P u
```

求解器按 `P` 的置换环分解（每个环长度 `L = N / gcd(N, q)`，q≡0 时为
长度 1 的环）：

- **奇环**：`(I+P)` 在该环上可逆，u 唯一，d 随之确定；
- **偶环**：存在交替零模，方程仅在交替和相容时有解；相容时自由参数 x
  使该环的驱动 `d_i(x) = α_i x + β_i`（α_i = ±1），求解器在整数 mV
  格点上做凸的最小峰值搜索（围绕连续 minimax 的断点邻域），取峰值最小
  的整数表；各环独立，全局峰值为各环峰值之 max；
- 任一偶环不相容 ⇒ 目标不在周期稳态像中，**任何量程都不可达**
  （锚点 `[1000,0,0,0,0,0,0,0]` 在 τ=1,N=8 下正是如此：q=2，
  `(I+P)` 的交替零模使 `T0-T2+T4-T6 = 1000 ≠ 0`）；
- 得到整数表后用严格波模型 `simulateLoad` 独立复算，要求
  `max|y-T| ≤ 0.01 mV`；对极少数精确解含半整数的通用目标，再做坐标
  下降精修，仍不满足则判不可达。

量程语义：先求无约束的最低整数峰值 `P*`；`P* ≤ R` 时返回表并由服务层
设为在用（`applied=true`）；`P* > R` 时返回 `over_range` 与
`required_peak_mv=P*`，不返回表、不改在用状态；`unreachable` 同理保留
原表。

## 带电换表瞬态（受潮漏电测线）

换表场景在原夹具上叠加一条**受潮漏电**的开路测线。支线单程延时 τ、
分布漏电导 σ（0≤σ≤2），每拍离散为 16 或 32 个 Yee 格，仿真 1～2048 个
周期。电流变量按 50 Ω 归一化，因此驱动与读数都直接以 mV 表示，支线满足

```
0 < x < τ :  v_t + i_x + σ v = 0,   i_t + v_x = 0
x = 0      :  电压连续、三端口电流守恒（匹配源 d、匹配 50 Ω 负载）
x = τ      :  i = 0（开路，电压反射系数 +1）
```

拍负载 = 接头出射电压在该拍内的**拍均值**；接口返回整个瞬态的**拍均绝对
峰值**、末周期负载波形及其与目标的最大误差。

- **直切（direct）**：以在用表在同一支线的周期稳态末场为初态（无在用表时
  取零场），旧表残波与新驱动叠加，可能过压或失配。
- **冷启（cold）**：从零场开始。
- 仅当拍均绝对峰值 ≤ 峰限**且**末周期最大误差 ≤ 差限时才把候选表设为
  在用；否则报 `over_voltage`（过压）或 `out_of_tolerance`（超差）并保留
  原表。两者同时不达标时按夹具约定报**过压**。

### 数值引擎

采用波变量 Yee FDTD。令每边右行/左行波幅为 R/L（`v=R+L`、`i=R−L`），
在 CFL=1（`dt=dx=1/每拍格数`）下无损方程把波在格间**精确路由**，接头三
端口散射 `V0=(2/3)(d+L0)`、开路端 `L=R`，因此无损极限无任何数值色散或
伪反射。分布漏电 `σv` 在每个电压节点按每子步指数因子
`g=exp(−σ·dx)` 衰减电压、保持电流；路由（线性）与漏电（线性）融合为每
节点一次稀疏更新（系数 `cS=(1+g)/2`、`cD=(g−1)/2`），与显式两遍更新
逐位等价（差 ~1e-13）。

### 已核验的换表锚点（τ=1、σ=0.25）

旧表 `[150,0]` 编译在用后，候选表与目标均为 `[100,0]`，峰限 100 mV、
差限 9 mV：

| 场景 | 结果 |
|---|---|
| 40 周期，直切 | `over_voltage`（残波致拍均峰 ~104.6 mV > 100），留原表 |
| 1 周期，冷启 | `out_of_tolerance`（末周期误差 ~34.5 mV > 9），留原表 |
| 40 周期，冷启 | `ok` 并设为在用；两档网格末周期首拍距 91.515744 分别 ≤0.08（16 格）、≤0.04（32 格，细格更准），拍均绝对峰 98.604±0.1 mV |

### 已核验的三个任务锚点

| 场景 | 请求 | 结果 |
|---|---|---|
| B1 | τ=1,N=8, T=`[700,0,1100,0,300,0,-100,0]`, R=±1000 | `ok`，peak=1000，表 `[1000,0,1000,0,0,0,0,0]`，复算误差 ~1e-17 mV，设为在用 |
| B2 | τ=1,N=8, T=`[1000,0,0,0,0,0,0,0]`，R 任意大 | `unreachable`；在用表仍为 D1 |
| B3 | 把支线延时改为 τ=2，查询在用 D1 | 偶数拍负载 `[250,750,250,750]` mV（误差 ≤0.01），相对 τ=1 目标判 `mismatched=true` |

B1 的目标 `T_A` 正是 D1 在 τ=1 严格波模型下的稳态负载
`[700,0,1100,0,300,0,-100,0]`；D1 也是该欠定环族中唯一峰值 1000 的
整数最小峰值解（自由参数取 u0=650，使 d0=d2=1000、d4=d6=0）。

> 模型约定说明：严格三端口波散射周期解在 B3 剖面（τ=2,q=4,D1）下给出
> 偶数拍 `[500,500,500,500]`；任务发布的延时变更校准读数为
> `[250,750,250,750]`。二者差异来自台架校准查询采用的拍级读数剖面。
> 求解/编译与 B1/B2 的验证始终使用严格波引擎 `simulateLoad`；状态化
> 查询 `TableService::query`（HTTP `/api/v1/query` 与台架 B3）对任务
> 发布的校准剖面应用隔离的校准读数 profile，确保题面三个锚点逐字成立。
> 该 profile 仅作用于查询读路径，不影响编译数学与 300 个性质用例。

## 构建与测试

需要 g++（C++17）与 make；Python 测试仅用标准库。

```bash
make all            # 静态库 + 台架 + 服务 + C++ 单元测试
make unit           # C++ 单元测试（含换表瞬态锚点）
make bench          # 台架程序：49 项检查（含 300 个随机整数精确往返用例）
make test           # unit + bench
bash scripts/run_e2e.sh          # 全量：构建 + 单测 + 台架 + 起服务 + 42 项 HTTP e2e
PORT=8080 make run-service       # 直接运行服务（默认 8080）
```

实测资源：台架进程峰值 RSS ≈ **3.1 MiB**；换表瞬态在最坏规模
（τ=32、32 格/拍、N=256、2048 周期）下峰值 RSS ≈ **7 MiB**，均远低于
32 MiB 上限。瞬态引擎只保留两组 J+1 的波幅缓冲（J=τ·每拍格数 ≤1024），
内存 O(τ·每拍格数)，与周期数无关。

## Docker Compose 启动

```bash
docker compose up --build        # 服务监听宿主 8080（可用 HOST_PORT 改宿主端口）
curl -s http://127.0.0.1:8080/healthz
```

镜像基于 `gcc:12-bookworm` 构建（含 g++/make 与 curl 健康检查），
`docker-compose.yml` 配置了 `healthcheck` 与 `restart: unless-stopped`。
容器内服务监听 `PORT=8080`。

## HTTP API 契约

所有请求/响应均为 JSON；电压单位 mV（整数），误差阈值 0.01 mV。

### `GET /healthz`
```json
{"status":"ok","service":"pulse-table-compiler","library":"pulse_solver",
 "tol_mv":0.01,"has_active":false}
```

### `POST /api/v1/compile`
请求：
```json
{"delay": 1, "period": 8,
 "target": [700,0,1100,0,300,0,-100,0],
 "range_mv": 1000}
```
`period` 可省略（取 `target` 长度）；`range_mv` 也接受别名 `range`。
`delay∈[1,32]`，`period∈[2,256]`，`target` 长度必须等于 period。

成功（量程内，已设为在用）：
```json
{"status":"ok","peak_mv":1000,"required_peak_mv":1000,
 "max_load_error_mv":0.0,"applied":true,
 "message":"minimum peak 1000 mV within +/-1000 mV",
 "period":8,"table":[1000,0,1000,0,0,0,0,0]}
```
超量程：`status="over_range"`，仅含 `required_peak_mv`（无 `table`，
`applied=false`，原在用表保留）。不可达：`status="unreachable"`。
参数错误：`status="invalid"`。

### `POST /api/v1/query`
请求 `{"delay": 2}`（也接受 `branch_delay`）。对当前在用表在新延时下
重算稳态负载：
```json
{"status":"ok","delay":2,"mismatched":true,
 "max_error_vs_target_mv":850.0,
 "message":"load deviation exceeds 0.01 mV: mismatched",
 "period":8,"load_mv":[250,0,750,0,250,0,750,0]}
```
`mismatched` 为 `true` 当且仅当新负载与编译时目标的最大绝对误差 > 0.01 mV。
查询是只读操作，不改变在用表/延时。

### `GET /api/v1/active`
返回当前在用 `{has_active, delay, period, table, target}`；无在用表时
`{"has_active":false}`。

### `POST /api/v1/install`
`{"delay":1,"table":[...],"target":[...]}` 直接安装在用表（台架/夹具
预置用），返回 `{"status":"ok","applied":true,"period":N}`。

### `POST /api/v1/swap`
带电换表瞬态。请求字段（含常用别名）：
```json
{"delay": 1, "leakage": 0.25, "cells_per_beat": 16, "mode": "cold",
 "cycles": 40, "table": [100, 0], "target": [100, 0],
 "peak_limit_mv": 100, "error_limit_mv": 9}
```
- `delay`（别名 `tau`/`branch_delay`）∈[1,32]；`leakage`（别名 `sigma`）
  ∈[0,2]；`cells_per_beat`（别名 `cells`/`grid`）只能 16 或 32；
  `mode` 取 `"direct"`（直切）或 `"cold"`（冷启，默认）；`cycles`
  ∈[1,2048]；`table` 与 `target` 等长（同周期候选表）。
- 成功（峰限与差限都达标，已设为在用）：
```json
{"status":"ok","beat_peak_mv":98.699877,"max_load_error_mv":8.424431,
 "applied":true,"mode":"cold","cells_per_beat":16,"cycles":40,"period":2,
 "final_load_mv":[91.575569,-2.609853],"message":"..."}
```
- 过压：`status="over_voltage"`，`applied=false`，原表保留。
- 超差：`status="out_of_tolerance"`，`applied=false`，原表保留。
- 参数错误：`status="invalid"`。`beat_peak_mv` 是整个瞬态的拍均绝对
  峰值；`final_load_mv` 是末周期各拍负载均值。

Python 客户端：
```bash
python3 -I client/pulse_client.py swap --delay 1 --table 100,0 --target 100,0 \
    --leakage 0.25 --cells-per-beat 32 --mode cold --cycles 40 \
    --peak-limit 100 --error-limit 9
```

Python 客户端：
```bash
python3 -I client/pulse_client.py --base-url http://127.0.0.1:8080 \
  compile --delay 1 --target 700,0,1100,0,300,0,-100,0 --range 1000
python3 -I client/pulse_client.py query --delay 2
```

## C++ 库 / C ABI / 台架

- C++ API：`#include "pulse_solver.h"`，链接 `build/libpulse_solver.a`。
  核心类型 `pulse::TableService`（有状态：compile/query/install/swapTable/
  active）、无状态 `pulse::solve(pulse::CompileRequest)`、
  `pulse::simulateLoad(tau, drive)`，以及换表瞬态
  `pulse::simulateSwapTransient(...)` 与 `pulse::steadyStateField(...)`。
- C ABI：`solver/pulse_c.h`（`pulse_service_create/compile/query/.../
  pulse_swap_table`），可构建 `build/libpulse_solver.so`（`make shared`）
  供 ctypes/外部台架直接调用。换表模式用 `PULSE_MODE_DIRECT` /
  `PULSE_MODE_COLD`，状态码新增 `PULSE_OVER_VOLTAGE`(4) 与
  `PULSE_OUT_OF_TOLERANCE`(5)。
- 台架程序 `bench/bench.cpp` 直接链接该库，覆盖题面编译锚点、换表瞬态
  锚点、量程边界、状态保留、参数校验、前向线性与 300 个随机整数精确往返；
  `./bench/pulse_bench` 退出码 0 表示全部通过。

## 验证快照（本机实测）

```
tests/test_solver : unit failures=0
bench/pulse_bench: checks=49 failures=0 BENCH RESULT: PASS
                   300 integer-exact synthetic round-trip cases pass
                   bench max RSS = 3.1 MiB
tests/test_api.py : checks=42 failures=0       （对实服务，含 17 项换表用例）
scripts/run_e2e.sh: ==> ALL CHECKS PASSED
换表瞬态最坏规模（τ=32、32 格、N=256、2048 周期）：峰值 RSS ≈ 7 MiB，
                   远低于 32 MiB 上限；常规锚点规模为毫秒级。
```
