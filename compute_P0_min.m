function P0_min = compute_P0_min(fs, o, fCPU, fCC, params)
% COMPUTE_P0_MIN 计算各设备满足 C6 约束的最小光功率
%
% 对应报告第 5.4 节 Block D 闭式解：
%   P0_min_n = (E_s,n + E_CPU,n + E_tx,n) / (eta_oe * beta_n * tau_n)
%
% 物理意义：控制中心为每台设备分配恰好满足其能量需求的最小光功率
%
% 输入：
%   fs, o, fCPU, fCC - 决策变量向量 (各 1×N)
%   params - 系统参数结构体
%
% 输出：
%   P0_min - 最小光功率向量 (1×N)，单位 W

N = params.N;
P0_min = zeros(1, N);

for n = 1:N
    d_n = fs(n) * params.s * params.Ts;
    
    % 计算设备端能耗分量
    E_s_n = params.Cs * fs(n) * params.Ts;                                     % 采样能耗
    E_CPU_n = params.C_CPU * params.nflop * fCPU(n)^2 * d_n / o(n)^params.x;  % 计算能耗
    E_tx_n = params.ptx_n(n) * o(n) * d_n / params.R;                         % 传输能耗
    
    % 计算设备工作时间 tau_n
    T_cpu_n = d_n * params.nflop / (o(n)^params.x * fCPU(n));
    T_tx_n = o(n) * d_n / params.R;
    tau_n = params.Ts + T_cpu_n + T_tx_n;
    
    % 闭式最小光功率
    P0_min(n) = (E_s_n + E_CPU_n + E_tx_n) / (params.eta_oe * params.beta_n(n) * tau_n);
end

end

