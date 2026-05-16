function [Numer, Denom] = compute_objective_components(fs, o, fCPU, P0, fCC, params)
% COMPUTE_OBJECTIVE_COMPONENTS 计算能效目标函数的分子和分母
%
% 对应报告第 1.2 节和第 4.1 节：
%   分子 N(x) = sum(o_n * f_s,n * s * Ts)  —— 回传语义数据总量 (bits)
%   分母 D(x) = sum(P0_n/eta_eo * tau_n) + sum(E_CC_n)  —— 控制中心总能耗 (J)
%
% 能效 eta_EE = N(x) / D(x) (bits/J)
%
% 输入：
%   fs, o, fCPU, P0, fCC - 决策变量向量 (各 1×N)
%   params - 系统参数结构体
%
% 输出：
%   Numer - 分子（回传数据总量，bits）
%   Denom - 分母（总能耗，J）

N = params.N;

%% 计算分子：回传语义数据总量
% N(x) = sum_{n=1}^{N} o_n * f_s,n * s * Ts
% 物理意义：所有设备经压缩后实际回传的有效数据总量
Numer = sum(o .* fs * params.s * params.Ts);

%% 计算分母：控制中心总能耗
% D(x) = sum(P0_n/eta_eo * tau_n) + sum(E_CC_n)
% 第一部分：光纤传输总能耗（电→光→光纤→设备的电能消耗）
% 第二部分：控制中心恢复计算能耗

Denom = 0;

for n = 1:N
    d_n = fs(n) * params.s * params.Ts;
    
    %% 第一部分：光纤传输能耗
    % tau_n = Ts + T_cpu,n + T_tx,n
    T_cpu_n = d_n * params.nflop / (o(n)^params.x * fCPU(n));   % 本地处理时延
    T_tx_n = o(n) * d_n / params.R;                               % 光纤传输时延
    tau_n = params.Ts + T_cpu_n + T_tx_n;                         % 设备总工作时间
    
    % 光纤供能总电能 = P0_n / eta_eo * tau_n
    % 物理意义：控制中心激光器在设备工作期间消耗的总电能
    E_fiber_n = P0(n) / params.eta_eo * tau_n;
    
    %% 第二部分：控制中心恢复计算能耗
    % E_CC_n = C_CC * nflop * fCC_n^2 * d_n / o_n^(y-1)
    % 物理意义：控制中心为恢复设备 n 的压缩数据所消耗的计算能量
    E_CC_n = params.C_CC * params.nflop * fCC(n)^2 * d_n / o(n)^(params.y - 1);
    
    Denom = Denom + E_fiber_n + E_CC_n;
end

end
