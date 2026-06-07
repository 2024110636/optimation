% MAIN_DINKELBACH_BCD 光纤供能传感网络能效最大化 - 主求解程序
%
% 算法结构：Dinkelbach（外层）+ BCD（中层）+ SCA（内层）
% 对应报告：第4节 Dinkelbach变换 + 第5节 块坐标下降分解 + 第6节 总体算法
%
% 问题 (P0):
%   max  eta_EE = sum(o_n * f_s_n * s * Ts) / (sum(P0_n/eta_eo * tau_n) + sum(E_CC_n))
%   s.t. C1-C7
%
% Dinkelbach 变换将分式目标转为参数减法形式：
%   (P1) max F(q) = N(x) - q * D(x)
%   其中 N(x) = sum(o_n * f_s_n * s * Ts) 为分子
%        D(x) = sum(P0_n/eta_eo * tau_n) + sum(E_CC_n) 为分母

clear; clc; close all;

%% =================== 第一步：加载系统参数 ===================
params = init_params();
N = params.N;

fprintf('=========================================================\n');
fprintf('  光纤供能传感网络能效最大化 - Dinkelbach+BCD+SCA 求解器\n');
fprintf('=========================================================\n');
fprintf('  设备数量: N = %d\n', N);
fprintf('  光纤距离: %.1f ~ %.1f km\n', min(params.Ln), max(params.Ln));
fprintf('  收敛阈值: eps_D=%.0e, eps_B=%.0e, eps_S=%.0e\n', ...
    params.eps_D, params.eps_B, params.eps_S);
fprintf('=========================================================\n\n');

%% =================== 第二步：生成初始可行解 ===================
% 选择可行域中间值作为初始点，确保满足所有约束 C1-C7
fprintf('[初始化] 生成初始可行解...\n');

% 初始采样频率：取可行域中间值
fs = ones(1, N) * 1.5e6;       % 取可行域中间值 (fs_min=1e6 ~ fs_max=2e6)

% 初始压缩因子：取中间值
o = ones(1, N) * 0.5;           % 0.5

% 初始 CPU 频率：取中间值
fCPU = ones(1, N) * 0.75e9;    % 750 MHz (fCPU_min=0.5e9 ~ fCPU_max=1e9)

% 初始控制中心算力：均分
fCC = ones(1, N) * (params.fCC_max / N);  % 1 GHz each

% 初始光功率：由 C6 约束的最小值确定（调用 Block D 闭式解）
P0 = compute_P0_min(fs, o, fCPU, fCC, params);

% 验证初始解可行性
[feasible, violation] = check_feasibility(fs, o, fCPU, P0, fCC, params);
if ~feasible
    warning('初始解不满足约束! 违反量: %.4e. 尝试调整初始值...', violation);
    % 降低采样频率以确保可行
    fs = ones(1, N) * params.fs_min;
    P0 = compute_P0_min(fs, o, fCPU, fCC, params);
    [feasible, ~] = check_feasibility(fs, o, fCPU, P0, fCC, params);
    if ~feasible
        error('无法找到初始可行解，请检查参数设置');
    end
end

fprintf('[初始化] 初始解可行性验证通过\n');

%% =================== 第三步：计算初始能效 q^(0) ===================
% q = N(x) / D(x)
% 分子 N(x) = sum(o_n * f_s_n * s * Ts)
% 分母 D(x) = sum(P0_n/eta_eo * tau_n) + sum(E_CC_n)

[Numer, Denom] = compute_objective_components(fs, o, fCPU, P0, fCC, params);
q = Numer / Denom;

fprintf('[初始化] 初始能效 q^(0) = %.6f (Mbits/J)\n\n', q * 1e-6);

%% =================== 第四步：Dinkelbach 外层迭代 ===================
% 算法1 (报告第4.3节)：
%   repeat:
%     1. 以当前 q 求解子问题 (P1)（使用 BCD）
%     2. 更新 q = N(x*) / D(x*)
%   until |N(x*) - q_prev * D(x*)| < eps_D

q_history = zeros(params.max_iter_Dink, 1);  % 记录能效迭代历史
q_history(1) = q;

fprintf('=================== Dinkelbach 外层迭代 ===================\n');

for k = 1:params.max_iter_Dink
    q_prev = q;
    
    %% ------ 第 4.1 步：BCD 中层迭代求解子问题 (P1) ------
    % 给定 q，最大化 F(q) = N(x) - q * D(x)，约束 C1-C7
    % 交替优化 5 个变量块
    
    F_prev = -inf;  % 上一轮 BCD 目标值
    
    for l = 1:params.max_iter_BCD
        
        %% Block A: 优化采样频率 {f_s,n}（线性规划，报告第5.1节）
        fs = solve_blockA(fs, o, fCPU, P0, fCC, q, params);
        
        %% Block B: 优化压缩因子 {o_n}（凹最大化+SCA，报告第5.2节）
        o = solve_blockB(fs, o, fCPU, P0, fCC, q, params);
        
        %% Block C: 优化 CPU 频率 {f_CPU,n}（凸优化/SCA，报告第5.3节）
        fCPU = solve_blockC(fs, o, fCPU, P0, fCC, q, params);
        
        %% Block D: 优化光功率 {P0_n}（线性规划/闭式，报告第5.4节）
        P0 = solve_blockD(fs, o, fCPU, P0, fCC, q, params);
        
        %% Block E: 优化控制中心算力 {f_CC,n}（凸优化，报告第5.5节）
        fCC = solve_blockE(fs, o, fCPU, P0, fCC, q, params);
        
        %% ------ BCD 收敛判断 ------
        % 计算当前 Dinkelbach 子问题目标值 F(q) = N(x) - q * D(x)
        [Numer, Denom] = compute_objective_components(fs, o, fCPU, P0, fCC, params);
        F_curr = Numer - q * Denom;
        
        % 相对变化量收敛判据（报告第6.1节算法2第9行）
        if abs(F_prev) > 1e-10
            rel_change_BCD = abs(F_curr - F_prev) / abs(F_prev);
        else
            rel_change_BCD = abs(F_curr - F_prev);
        end
        
        F_prev = F_curr;
        
        if rel_change_BCD < params.eps_B
            break;  % BCD 收敛
        end
    end
    
    %% ------ 第 4.2 步：更新 Dinkelbach 参数 q ------
    % q^(k+1) = N(x^(k+1)) / D(x^(k+1))
    [Numer, Denom] = compute_objective_components(fs, o, fCPU, P0, fCC, params);
    q = Numer / Denom;
    q_history(k + 1) = q;
    
    %% ------ Dinkelbach 收敛判断 ------
    % |q^(k+1) - q^(k)| / |q^(k)| < eps_D
    % 物理意义：能效的相对改善幅度已低于阈值
    rel_change_Dink = abs(q - q_prev) / abs(q_prev);
    
    fprintf('  Dinkelbach iter %2d: q = %.6e (Mbits/J), |Dq/q| = %.2e, BCD iters = %d\n', ...
        k, q * 1e-6, rel_change_Dink, l);
    
    if rel_change_Dink < params.eps_D
        fprintf('\n[收敛] Dinkelbach 外层在第 %d 次迭代收敛\n', k);
        break;
    end
end

q_history = q_history(1:k+1);

%% =================== 第五步：输出最优结果 ===================
fprintf('\n=========================================================\n');
fprintf('  优化结果\n');
fprintf('=========================================================\n');
fprintf('  最优能效: eta_EE* = %.4f Mbits/J\n', q * 1e-6);
fprintf('  Dinkelbach 迭代次数: %d\n', k);
fprintf('\n--- 各设备最优决策变量 ---\n');
fprintf('  %4s %10s %8s %10s %10s %10s\n', ...
    'n', 'fs(kHz)', 'o_n', 'fCPU(MHz)', 'P0(mW)', 'fCC(GHz)');
fprintf('  %s\n', repmat('-', 1, 60));
for n = 1:N
    fprintf('  %4d %10.2f %8.4f %10.1f %10.4f %10.4f\n', ...
        n, fs(n)/1e3, o(n), fCPU(n)/1e6, P0(n)*1e3, fCC(n)/1e9);
end

%% =================== 第六步：最优性验证 ===================
% (报告第7节) 验证 KKT 条件和 Dinkelbach 收敛条件
fprintf('\n--- 最优性验证 ---\n');

% Dinkelbach 终止条件: |N(x*) - q* * D(x*)| < eps_D
[Numer, Denom] = compute_objective_components(fs, o, fCPU, P0, fCC, params);
Dink_residual = abs(Numer - q * Denom);
fprintf('  Dinkelbach 残差: |N - q*D| = %.4e (阈值 %.0e)\n', Dink_residual, params.eps_D);

% 约束可行性验证
[feasible, max_viol] = check_feasibility(fs, o, fCPU, P0, fCC, params);
fprintf('  约束可行性: %s (最大违反量 = %.4e)\n', ...
    conditional_str(feasible, '通过', '不通过'), max_viol);

%% =================== 第七步：绘制收敛曲线 ===================
figure('Name', '能效收敛曲线');
plot(0:length(q_history)-1, q_history * 1e-6, 'b-o', 'LineWidth', 1.5, 'MarkerSize', 6);
xlabel('Dinkelbach 迭代次数 k');
ylabel('能效 \eta_{EE} (Mbits/J)');
title('Dinkelbach 算法收敛过程');
grid on;

fprintf('\n[完成] 求解结束.\n');

%% =================== 辅助函数 ===================
function str = conditional_str(condition, true_str, false_str)
    if condition
        str = true_str;
    else
        str = false_str;
    end
end
