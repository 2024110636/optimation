function [feasible, max_violation] = check_feasibility(fs, o, fCPU, P0, fCC, params)
% CHECK_FEASIBILITY 检验当前解是否满足所有约束 C1-C7
%
% 对应报告第 1.2 节的约束条件定义和第 7.1 节的最优性验证。
%
% 约束列表：
%   C1: fs_min <= f_s,n <= fs_max
%   C2: fCPU_min <= f_CPU,n <= fCPU_max
%   C3: o_min <= o_n <= 1
%   C4: 0 <= sum(fCC_n) <= fCC_max
%   C5: Ts + T_cpu,n + T_tx,n + T_CC,n <= Tmax (时延约束)
%   C6: Es + ECPU + Etx <= eta_oe * P0_n * beta_n * tau_n (能量供给约束)
%   C7: sum(P0_n/eta_eo * tau_n) + sum(E_CC_n) <= Emax (总能量约束)
%
% 输入：
%   fs, o, fCPU, P0, fCC - 决策变量向量 (各 1×N)
%   params - 系统参数结构体
%
% 输出：
%   feasible      - logical, 是否满足所有约束
%   max_violation - 最大约束违反量（≤0 表示可行）

N = params.N;
violations = [];  % 记录所有约束违反量

%% ===== C1: 采样频率边界约束 =====
for n = 1:N
    violations(end+1) = params.fs_min - fs(n);    % 下界违反
    violations(end+1) = fs(n) - params.fs_max;    % 上界违反
end

%% ===== C2: CPU 频率边界约束 =====
for n = 1:N
    violations(end+1) = params.fCPU_min - fCPU(n);
    violations(end+1) = fCPU(n) - params.fCPU_max;
end

%% ===== C3: 压缩因子边界约束 =====
for n = 1:N
    violations(end+1) = params.o_min - o(n);
    violations(end+1) = o(n) - 1.0;
end

%% ===== C4: 总算力约束 =====
violations(end+1) = sum(fCC) - params.fCC_max;
violations(end+1) = -sum(fCC);  % 非负约束

%% ===== C5: 时延约束 =====
for n = 1:N
    d_n = fs(n) * params.s * params.Ts;
    
    % 各时延分量
    T_cpu_n = d_n * params.nflop / (o(n)^params.x * fCPU(n));
    T_tx_n = o(n) * d_n / params.R;
    T_CC_n = d_n * params.nflop / (o(n)^(params.y-1) * fCC(n));
    T_total_n = params.Ts + T_cpu_n + T_tx_n + T_CC_n;
    
    violations(end+1) = T_total_n - params.Tmax;
end

%% ===== C6: 能量供给约束 =====
for n = 1:N
    d_n = fs(n) * params.s * params.Ts;
    
    % 设备端能耗
    E_s_n = params.Cs * fs(n) * params.Ts;
    E_CPU_n = params.C_CPU * params.nflop * fCPU(n)^2 * d_n / o(n)^params.x;
    E_tx_n = params.ptx_n(n) * o(n) * d_n / params.R;
    E_device_n = E_s_n + E_CPU_n + E_tx_n;
    
    % 光纤供能可用能量
    T_cpu_n = d_n * params.nflop / (o(n)^params.x * fCPU(n));
    T_tx_n = o(n) * d_n / params.R;
    tau_n = params.Ts + T_cpu_n + T_tx_n;
    E_supply_n = params.eta_oe * P0(n) * params.beta_n(n) * tau_n;
    
    violations(end+1) = E_device_n - E_supply_n;
end

%% ===== C7: 总能量约束 =====
E_total = 0;
for n = 1:N
    d_n = fs(n) * params.s * params.Ts;
    T_cpu_n = d_n * params.nflop / (o(n)^params.x * fCPU(n));
    T_tx_n = o(n) * d_n / params.R;
    tau_n = params.Ts + T_cpu_n + T_tx_n;
    
    E_fiber_n = P0(n) / params.eta_eo * tau_n;
    E_CC_n = params.C_CC * params.nflop * fCC(n)^2 * d_n / o(n)^(params.y-1);
    
    E_total = E_total + E_fiber_n + E_CC_n;
end
violations(end+1) = E_total - params.Emax;

%% ===== 判定可行性 =====
max_violation = max(violations);
feasible = (max_violation <= 1e-8);  % 允许微小数值误差

end
