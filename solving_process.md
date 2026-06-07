## 光纤供能传感网络能效最大化问题求解

### 1 问题建模

考虑一个包含 $N$ 台前端传感设备与一个控制中心的光纤供能传感网络（Power-over-Fiber Sensor Network）。控制中心通过光纤向各设备提供光能，设备完成数据采集、语义压缩和光纤回传。系统的能效（Energy Efficiency）定义为回传有效数据总量与控制中心总能耗之比。

#### 1.1 决策变量

系统包含以下五组决策变量：

- $f_{s,n}$：设备 $n$ 的采样频率（Hz）
- $o_n$：设备 $n$ 的语义压缩因子，$o_n \in [o_{\min}, 1]$
- $f_{\text{CPU},n}$：设备 $n$ 的本地 CPU 频率（Hz）
- $P_{0,n}$：控制中心分配给设备 $n$ 的光功率（W）
- $f_{\text{CC},n}$：控制中心分配给设备 $n$ 的恢复计算频率（Hz）

#### 1.2 中间量定义

设备 $n$ 在一个采样时间窗口 $T_s$ 内产生的原始数据量为：

$$d_n = f_{s,n} \cdot s \cdot T_s$$

其中 $s$ 为每采样点的比特数（ADC 分辨率）。

各时延分量：

$$T_{\text{cpu},n} = \frac{d_n \cdot n_{\text{flop}}}{o_n^x \cdot f_{\text{CPU},n}}, \quad T_{\text{tx},n} = \frac{o_n \cdot d_n}{R}, \quad T_{\text{CC},n} = \frac{d_n \cdot n_{\text{flop}}}{o_n^{y-1} \cdot f_{\text{CC},n}}$$

设备 $n$ 的工作时间（光纤供能持续时间）为：

$$\tau_n = T_s + T_{\text{cpu},n} + T_{\text{tx},n}$$

#### 1.3 目标函数

能效最大化问题 (P0) 表述为：

$$\max_{\{f_{s,n}, o_n, f_{\text{CPU},n}, P_{0,n}, f_{\text{CC},n}\}} \quad \eta_{EE} = \frac{N(\mathbf{x})}{D(\mathbf{x})}$$

其中分子为回传有效数据总量：

$$N(\mathbf{x}) = \sum_{n=1}^{N} o_n \cdot f_{s,n} \cdot s \cdot T_s$$

分母为控制中心总能耗：

$$D(\mathbf{x}) = \sum_{n=1}^{N} \left( \frac{P_{0,n}}{\eta_{eo}} \cdot \tau_n + C_{CC} \cdot n_{\text{flop}} \cdot f_{\text{CC},n}^2 \cdot \frac{d_n}{o_n^{y-1}} \right)$$

$D(\mathbf{x})$ 的第一项为控制中心激光器在设备工作期间的电能消耗（电-光转换效率 $\eta_{eo}$），第二项为控制中心恢复压缩数据的计算能耗。

#### 1.4 约束条件

$$\text{C1:} \quad f_{s,\min} \leq f_{s,n} \leq f_{s,\max}, \quad \forall n$$

$$\text{C2:} \quad f_{\text{CPU},\min} \leq f_{\text{CPU},n} \leq f_{\text{CPU},\max}, \quad \forall n$$

$$\text{C3:} \quad o_{\min} \leq o_n \leq 1, \quad \forall n$$

$$\text{C4:} \quad \sum_{n=1}^{N} f_{\text{CC},n} \leq f_{\text{CC},\max}$$

$$\text{C5:} \quad T_s + T_{\text{cpu},n} + T_{\text{tx},n} + T_{\text{CC},n} \leq T_{\max}, \quad \forall n$$

$$\text{C6:} \quad E_{s,n} + E_{\text{CPU},n} + E_{\text{tx},n} \leq \eta_{oe} \cdot P_{0,n} \cdot \beta_n \cdot \tau_n, \quad \forall n$$

$$\text{C7:} \quad \sum_{n=1}^{N} \left( \frac{P_{0,n}}{\eta_{eo}} \cdot \tau_n + E_{\text{CC},n} \right) \leq E_{\max}$$

其中各设备端能耗分量为：

$$E_{s,n} = C_s \cdot f_{s,n} \cdot T_s, \quad E_{\text{CPU},n} = C_{\text{CPU}} \cdot n_{\text{flop}} \cdot f_{\text{CPU},n}^2 \cdot \frac{d_n}{o_n^x}, \quad E_{\text{tx},n} = p_{\text{tx},n} \cdot \frac{o_n \cdot d_n}{R}$$

C6 表示光纤供能必须满足设备端全部能量需求，其中 $\beta_n = 10^{-\alpha L_n/10}$ 为光纤衰减因子，$\eta_{oe}$ 为光电转换效率。

---

### 2 Dinkelbach 变换

问题 (P0) 为分式规划，直接求解困难。引入 Dinkelbach 参数 $q$，将其等价转化为参数减法形式。

#### 2.1 等价变换

定义参数化子问题 (P1)：

$$\max_{\mathbf{x} \in \mathcal{F}} \quad F(q) = N(\mathbf{x}) - q \cdot D(\mathbf{x})$$

其中 $\mathcal{F}$ 为约束 C1-C7 定义的可行域。

**定理**：$\eta_{EE}^* = q^*$ 当且仅当 $\max_{\mathbf{x}} F(q^*) = N(\mathbf{x}^*) - q^* \cdot D(\mathbf{x}^*) = 0$。

#### 2.2 迭代算法

Dinkelbach 外层迭代过程如下：

1. 初始化 $q^{(0)} = N(\mathbf{x}^{(0)}) / D(\mathbf{x}^{(0)})$
2. **repeat**：
   - 以当前 $q^{(k)}$ 求解子问题 (P1)，得到 $\mathbf{x}^{(k+1)}$
   - 更新 $q^{(k+1)} = N(\mathbf{x}^{(k+1)}) / D(\mathbf{x}^{(k+1)})$
3. **until** $|q^{(k+1)} - q^{(k)}| / |q^{(k)}| < \epsilon_D$

Dinkelbach 算法具有超线性收敛性，通常在较少迭代次数内收敛。

---

### 3 块坐标下降（BCD）分解

子问题 (P1) 包含五组耦合变量，直接联合优化仍然困难。采用块坐标下降法，将其分解为五个子块交替优化：

$$\text{Block A:} \quad \{f_{s,n}\}, \quad \text{Block B:} \quad \{o_n\}, \quad \text{Block C:} \quad \{f_{\text{CPU},n}\}$$
$$\text{Block D:} \quad \{P_{0,n}\}, \quad \text{Block E:} \quad \{f_{\text{CC},n}\}$$

每个 BCD 迭代内，依次固定其他四组变量，优化当前变量块。收敛判据为 Dinkelbach 目标值 $F(q)$ 的相对变化量小于阈值 $\epsilon_B$。

---

### 4 各子块求解

#### 4.1 Block A：采样频率优化（线性规划）

固定 $(o, f_{\text{CPU}}, P_0, f_{\text{CC}})$ 后，目标函数 $F(q)$ 关于 $f_{s,n}$ 为线性函数，且各设备可分离。

**目标线性系数**：对设备 $n$，$F(q)$ 中与 $f_{s,n}$ 相关的项系数为：

$$\phi_n = o_n \cdot s \cdot T_s - q \cdot \frac{P_{0,n} \cdot s \cdot T_s \cdot n_{\text{flop}}}{\eta_{eo} \cdot o_n^x \cdot f_{\text{CPU},n}} - q \cdot \frac{P_{0,n} \cdot o_n \cdot s \cdot T_s}{\eta_{eo} \cdot R} - q \cdot \frac{C_{CC} \cdot n_{\text{flop}} \cdot f_{\text{CC},n}^2 \cdot s \cdot T_s}{o_n^{y-1}}$$

**求解策略**：由于目标对 $f_{s,n}$ 线性，最优解必在可行域边界取得。

- 若 $\phi_n \geq 0$：$f_{s,n}^* = f_{s,n}^{\text{ub}}$（取有效上界）
- 若 $\phi_n < 0$：$f_{s,n}^* = f_{s,\min}$（取下界）

**有效上界计算**：综合 C1、C5、C6、C7 约束的上界限制：

$$f_{s,n}^{\text{ub}} = \min\left\{ f_{s,\max},\ f_{s,n}^{\text{ub,C5}},\ f_{s,n}^{\text{ub,C6}},\ f_{s,n}^{\text{ub,C7}} \right\}$$

其中 C5 导出的上界为：

$$f_{s,n}^{\text{ub,C5}} = \frac{T_{\max} - T_s}{s \cdot T_s \cdot \left( \frac{n_{\text{flop}}}{o_n^x \cdot f_{\text{CPU},n}} + \frac{o_n}{R} + \frac{n_{\text{flop}}}{o_n^{y-1} \cdot f_{\text{CC},n}} \right)}$$

#### 4.2 Block B：压缩因子优化（凹最大化 + SCA）

固定 $(f_s, f_{\text{CPU}}, P_0, f_{\text{CC}})$ 后，目标函数关于 $o_n$ 逐设备可分。定义：

$$A_n = \frac{q \cdot P_{0,n} \cdot n_{\text{flop}}}{\eta_{eo} \cdot f_{\text{CPU},n}}, \quad B_n = \frac{q \cdot P_{0,n}}{\eta_{eo} \cdot R}, \quad C_n = q \cdot C_{CC} \cdot n_{\text{flop}} \cdot f_{\text{CC},n}^2$$

目标化简为：

$$g(o_n) = (1 - B_n) \cdot o_n - A_n \cdot o_n^{-x} - C_n \cdot o_n^{-(y-1)}$$

其一阶导数为：

$$g'(o_n) = (1 - B_n) + A_n \cdot x \cdot o_n^{-(x+1)} + C_n \cdot (y-1) \cdot o_n^{-y}$$

由于 $g''(o_n) < 0$（$A_n > 0$, $C_n > 0$ 时），$g(o_n)$ 为严格凹函数。

**C6 约束凸性判断**：定义

$$\alpha_n = C_{\text{CPU}} \cdot n_{\text{flop}} \cdot f_{\text{CPU},n}^2 - \eta_{oe} \cdot P_{0,n} \cdot \beta_n \cdot \frac{n_{\text{flop}}}{f_{\text{CPU},n}}$$

- **情况一**（$\alpha_n \geq 0$）：C6 约束为凸，构成凹目标+凸约束的标准问题。通过检查 $g'(o_{\min})$ 和 $g'(1)$ 的符号确定最优解位置：若驻点在可行域内，用二分法求解 $g'(o^*) = 0$；否则取相应边界值。

- **情况二**（$\alpha_n < 0$）：C6 中含凹项 $\alpha_n \cdot d_n / o_n^x$，需逐次凸近似（SCA）。在当前迭代点 $o_n^{(t)}$ 处，将凹项用一阶 Taylor 上界替代，使约束凸化后求解。SCA 内层迭代直到 $|o_n^{(t+1)} - o_n^{(t)}| / |o_n^{(t)}| < \epsilon_S$。

#### 4.3 Block C：CPU 频率优化（凸优化 / SCA）

固定 $(f_s, o, P_0, f_{\text{CC}})$ 后，目标中与 $f_{\text{CPU},n}$ 相关的项为：

$$-K_n / f_{\text{CPU},n}, \quad K_n = \frac{q \cdot P_{0,n} \cdot d_n \cdot n_{\text{flop}}}{\eta_{eo} \cdot o_n^x}$$

该项关于 $f_{\text{CPU},n}$ 严格递增（$K_n > 0$），因此最优解应尽可能取大值，受约束限制。

**C6 约束分析**：C6 关于 $f_{\text{CPU},n}$ 的约束函数为：

$$h(f) = a \cdot f^2 - b / f$$

其中 $a = C_{\text{CPU}} \cdot n_{\text{flop}} \cdot d_n / o_n^x$，$b = \eta_{oe} \cdot P_{0,n} \cdot \beta_n \cdot n_{\text{flop}} \cdot d_n / o_n^x$。

**凸性阈值**：$h''(f) = 2a - 2b/f^3$，当 $f > (b/a)^{1/3}$ 时 $h''(f) > 0$，C6 为凸。

- **情况一**（$f_{\text{CPU},\min} > (b/a)^{1/3}$）：C6 在整个可行域上为凸。目标单调递增，最优解为满足 C6 的最大 $f_{\text{CPU},n}$，通过求解三次方程 $h(f) = c$ 确定（二分法）。

- **情况二**：C6 在可行域部分区间非凸。将凹项 $-b/f$ 在当前点 $f^{(t)}$ 处线性化：

$$-b/f \leq -b/f^{(t)} + \frac{b}{(f^{(t)})^2} \cdot (f - f^{(t)}) = \frac{b}{(f^{(t)})^2} \cdot f - \frac{2b}{f^{(t)}}$$

替代后得凸约束 $a \cdot f^2 + \frac{b}{(f^{(t)})^2} \cdot f - \frac{2b}{f^{(t)}} \leq c$，由二次不等式确定上界后取最大可行值。SCA 迭代至收敛。

#### 4.4 Block D：光功率优化（线性规划 / 闭式解）

固定 $(f_s, o, f_{\text{CPU}}, f_{\text{CC}})$ 后，目标关于 $P_{0,n}$ 线性递减（系数 $q \cdot \tau_n / \eta_{eo} > 0$），因此最优解应取满足约束的最小值。

**闭式最优解**：由 C6 约束等号取得：

$$P_{0,n}^* = P_{0,n}^{\min} = \frac{E_{s,n} + E_{\text{CPU},n} + E_{\text{tx},n}}{\eta_{oe} \cdot \beta_n \cdot \tau_n}$$

**C7 验证**：计算松弛量 $\Delta = \sum_{n} a_n \cdot P_{0,n}^{\min} - \tilde{E}_{\max}$，其中 $a_n = \tau_n / \eta_{eo}$，$\tilde{E}_{\max} = E_{\max} - \sum_n E_{\text{CC},n}$。

- 若 $\Delta \leq 0$：C7 满足，取闭式解 $P_0^* = P_0^{\min}$。
- 若 $\Delta > 0$：C7 违反，采用回溯保持策略或等比缩放投影。

#### 4.5 Block E：控制中心算力分配（凸优化）

固定 $(f_s, o, f_{\text{CPU}}, P_0)$ 后，目标中 $f_{\text{CC},n}$ 的项为凹二次 $-w_n \cdot f_{\text{CC},n}^2$（最大化等价于最小化 $\sum w_n f_{\text{CC},n}^2$），其中：

$$w_n = q \cdot C_{CC} \cdot n_{\text{flop}} \cdot d_n / o_n^{y-1}$$

**约束**：

- C4（总算力）：$\sum_n f_{\text{CC},n} \leq f_{\text{CC},\max}$
- C5（时延下界）：$f_{\text{CC},n} \geq f_{\text{CC},n}^{\text{lb}} = \frac{d_n \cdot n_{\text{flop}}}{o_n^{y-1} \cdot \tau_{\text{rem},n}}$，其中 $\tau_{\text{rem},n} = T_{\max} - T_s - T_{\text{cpu},n} - T_{\text{tx},n}$
- C7（能量）：$\sum_n V_n \cdot f_{\text{CC},n}^2 \leq e_{CC}$，其中 $V_n = C_{CC} \cdot n_{\text{flop}} \cdot d_n / o_n^{y-1}$

**求解策略**：由于目标为最小化凸二次函数且约束包含下界，最优策略为各设备取 C5 下界 $f_{\text{CC},n}^* = f_{\text{CC},n}^{\text{lb}}$（最小能耗且满足时延）。若下界之和超出 C4 或 C7 预算，则按比例缩放分配。

---

### 5 总体算法

#### 5.1 三层嵌套结构

算法整体为三层嵌套：

- **外层（Dinkelbach）**：更新能效参数 $q$，收敛阈值 $\epsilon_D$
- **中层（BCD）**：交替优化五个变量块，收敛阈值 $\epsilon_B$
- **内层（SCA）**：处理 Block B/C 中的非凸约束，收敛阈值 $\epsilon_S$

#### 5.2 算法伪代码

```
输入：系统参数，初始可行解 x^(0)
输出：最优能效 q* 和最优决策变量 x*

1.  计算 q^(0) = N(x^(0)) / D(x^(0))
2.  for k = 1, 2, ..., K_max（Dinkelbach 外层）
3.      F_prev = -∞
4.      for l = 1, 2, ..., L_max（BCD 中层）
5.          fs ← solve_blockA(fs, o, fCPU, P0, fCC, q)      // 线性规划
6.          o  ← solve_blockB(fs, o, fCPU, P0, fCC, q)      // 凹最大化+SCA
7.          fCPU ← solve_blockC(fs, o, fCPU, P0, fCC, q)    // 凸优化/SCA
8.          P0 ← solve_blockD(fs, o, fCPU, P0, fCC, q)      // 闭式解
9.          fCC ← solve_blockE(fs, o, fCPU, P0, fCC, q)     // 凸优化
10.         F_curr = N(x) - q * D(x)
11.         if |F_curr - F_prev| / |F_prev| < ε_B then break
12.         F_prev = F_curr
13.     end for
14.     q^(k+1) = N(x^(k+1)) / D(x^(k+1))
15.     if |q^(k+1) - q^(k)| / |q^(k)| < ε_D then break
16. end for
17. 返回 q* = q^(k+1), x* = x^(k+1)
```

#### 5.3 收敛性分析

- **BCD 收敛性**：每个子块优化保证 $F(q)$ 非减（各子块均在可行域内求解全局或局部最优），加之 $F(q)$ 有上界，BCD 保证收敛。
- **Dinkelbach 收敛性**：Dinkelbach 变换对于连续可微的分式规划具有超线性收敛性。
- **SCA 收敛性**：逐次凸近似产生的目标值序列单调非减且有界，保证收敛至 KKT 点。

---

### 6 最优性验证

#### 6.1 Dinkelbach 终止条件

收敛后验证：

$$|N(\mathbf{x}^*) - q^* \cdot D(\mathbf{x}^*)| < \epsilon_D$$

此即分式规划的最优性必要充分条件。

#### 6.2 约束可行性验证

对所有约束 C1-C7 计算违反量，验证 $\max\{\text{violation}\} \leq 10^{-8}$（允许微小数值误差）。

---

### 7 参数取值

| 参数 | 符号 | 取值 | 来源 |
|------|------|------|------|
| 前端设备数量 | $N$ | 10 | — |
| 光纤距离 | $L_n$ | 0.5 ~ 5 km | 均匀分布 |
| ADC 分辨率 | $s$ | 16 bits/sample | — |
| 采样时间窗口 | $T_s$ | 0.1 s | — |
| 采样功耗因子 | $C_s$ | $10^{-6}$ W/Hz | — |
| 采样频率范围 | $[f_{s,\min}, f_{s,\max}]$ | [1, 100] kHz | — |
| 压缩复杂度指数 | $x$ | 2 | — |
| 恢复复杂度指数 | $y$ | 2 | — |
| 最小压缩因子 | $o_{\min}$ | 0.1 | 10:1 压缩比 |
| CPU 周期/bit | $n_{\text{flop}}$ | 500 cycles/bit | — |
| 设备 CPU 效率因子 | $C_{\text{CPU}}$ | $10^{-28}$ | 有效开关电容系数 |
| 控制中心 CPU 效率因子 | $C_{CC}$ | $10^{-28}$ | 有效开关电容系数 |
| 设备 CPU 频率范围 | $[f_{\text{CPU},\min}, f_{\text{CPU},\max}]$ | [0.1, 1.0] GHz | — |
| 控制中心总算力 | $f_{\text{CC},\max}$ | 10 GHz | — |
| 光纤衰减系数 | $\alpha$ | 0.2 dB/km | ITU-T G.652 |
| 光纤传输速率 | $R$ | 1 Gbps | — |
| 光电转换效率 | $\eta_{oe}$ | 0.40 | — |
| 电光转换效率 | $\eta_{eo}$ | 0.50 | — |
| 接收机灵敏度 | $P_{\text{rec}}$ | -25 dBm | — |
| 系统裕度 | MS | 3 dB | — |
| 最大端到端时延 | $T_{\max}$ | 1.0 s | — |
| 总能量上限 | $E_{\max}$ | 50 J | — |
| Dinkelbach 收敛阈值 | $\epsilon_D$ | $10^{-4}$ | — |
| BCD 收敛阈值 | $\epsilon_B$ | $10^{-3}$ | — |
| SCA 收敛阈值 | $\epsilon_S$ | $10^{-3}$ | — |
