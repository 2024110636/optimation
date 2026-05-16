function P0_new = solve_blockD(fs, o, fCPU, P0, fCC, q, params)
% SOLVE_BLOCKD 求解 Block D 子问题：优化光功率 {P0_n}
%
% 对应报告第 5.4 节：
%   固定 (o, fs, fCPU, fCC) 后，(P1) 关于 {P0_n} 是线性规划。
%   目标: min sum(c_n * P0_n)，其中 c_n = q * tau_n / eta_eo > 0
%   C6 给出下界: P0_n >= P0_min_n = (Es + ECPU + Etx) / (eta_oe * beta_n * tau_n)
%   C7 给出总上界: sum(a_n * P0_n) <= E_tilde_max
%
%   由于目标单调递减（系数 c_n > 0），最优解取各设备最小需求功率。
%   然后验证 C7 是否满足：
%   - Delta < 0：C7 有松弛，取 P0* = P0_min（闭式解）
%   - Delta = 0：C7 刚好触及边界，取 P0* = P0_min
%   - Delta > 0：C7 违反，无可行解 → 采用回溯保持策略
%
% 输入/输出同 solve_blockA

N = params.N;
P0_new = zeros(1, N);

%% 第一步：计算各设备的最小需求光功率 P0_min_n（C6 闭式解）
% P0_min_n = (E_s,n + E_CPU,n + E_tx,n) / (eta_oe * beta_n * tau_n)

P0_min = zeros(1, N);
tau = zeros(1, N);

for n = 1:N
    d_n = fs(n) * params.s * params.Ts;
    
    % 计算各时延分量
    T_cpu_n = d_n * params.nflop / (o(n)^params.x * fCPU(n));
    T_tx_n = o(n) * d_n / params.R;
    
    % 前端设备工作时间 tau_n = Ts + Tcpu + Ttx
    tau(n) = params.Ts + T_cpu_n + T_tx_n;
    
    % 计算各能耗分量
    E_s_n = params.Cs * fs(n) * params.Ts;                                    % 采样能耗
    E_CPU_n = params.C_CPU * params.nflop * fCPU(n)^2 * d_n / o(n)^params.x; % 计算能耗
    E_tx_n = params.ptx_n(n) * o(n) * d_n / params.R;                        % 传输能耗
    
    % 闭式最小光功率（由 C6 约束等号取得）
    P0_min(n) = (E_s_n + E_CPU_n + E_tx_n) / (params.eta_oe * params.beta_n(n) * tau(n));
end

%% 第二步：计算 C7 松弛量 Delta
% Delta = sum(a_n * P0_min_n) - E_tilde_max
% 其中 a_n = tau_n / eta_eo, E_tilde_max = Emax - sum(E_CC_n)

% 控制中心能耗
E_CC_total = 0;
for n = 1:N
    d_n = fs(n) * params.s * params.Ts;
    E_CC_n = params.C_CC * params.nflop * fCC(n)^2 * d_n / o(n)^(params.y-1);
    E_CC_total = E_CC_total + E_CC_n;
end

E_tilde_max = params.Emax - E_CC_total;

% a_n = tau_n / eta_eo
a_n = tau / params.eta_eo;

% 计算 Delta = sum(a_n * P0_min) - E_tilde_max
Delta = sum(a_n .* P0_min) - E_tilde_max;

%% 第三步：根据 Delta 的符号确定最优解
if Delta <= 0
    %% 情况一/二：C7 满足（有松弛或刚好触及边界）
    % 最优解: P0* = P0_min
    % 物理意义：各设备按最小需求功率供电，总能量预算有剩余
    P0_new = P0_min;
    
else
    %% 情况三：Delta > 0，C7 被违反，当前配置下无可行解
    % 采用回溯保持策略：保持上一轮 BCD 的 P0 不变
    % 这保证了 BCD 目标值的单调性
    %
    % 物理意义：当前 (fs, o, fCPU, fCC) 导致各设备能耗需求过大，
    % 即使分配最小光功率也超出总预算。
    % BCD 下一轮迭代中 Block A/B/C/E 会自动降低能耗需求。
    
    % 策略1：回溯保持
    P0_new = P0;  % 保持上一轮值
    
    % 检查保持值是否满足 C6（可能因其他变量变化而不满足）
    for n = 1:N
        if P0_new(n) < P0_min(n)
            % C6 不满足，需要至少给 P0_min
            P0_new(n) = P0_min(n);
        end
    end
    
    % 如果回溯保持后仍违反 C7，尝试按比例缩放（松弛投影）
    Delta_new = sum(a_n .* P0_new) - E_tilde_max;
    if Delta_new > 0
        % 按比例缩放使 C7 刚好满足（可能导致部分 C6 违反）
        % P0_n = P0_min_n * E_tilde_max / sum(a_n * P0_min_n)
        scale_factor = E_tilde_max / sum(a_n .* P0_new);
        if scale_factor > 0
            P0_new = P0_new * scale_factor;
        end
    end
end

%% 第四步：确保非负
P0_new = max(P0_new, 0);

end
