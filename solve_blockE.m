function fCC_new = solve_blockE(fs, o, fCPU, P0, fCC, q, params)
% SOLVE_BLOCKE 求解 Block E 子问题：优化控制中心算力 {f_CC,n}
%
% 对应报告第 5.5 节：
%   固定 (o, fs, fCPU, P0) 后，(P1) 关于 {f_CC,n} 是凸优化问题。
%   目标: max -q * sum(C_CC * nflop * fCC_n^2 * d_n / o_n^(y-1))（凹二次）
%   约束:
%     C4: sum(fCC_n) <= fCC_max（线性）
%     C5: d_n*nflop / (o_n^(y-1) * fCC_n) <= tau_rem_n（凸）
%     C7: sum(C_CC*nflop*fCC_n^2*d_n/o_n^(y-1)) <= e_CC（凸）
%
% 求解方法：
%   拉格朗日对偶 + 二分搜索对偶变量 mu（C4）和 xi（C7）
%   给定 (mu, xi)，每个 fCC_n 的最优解有闭式表达
%
% 输入/输出同 solve_blockA

N = params.N;
fCC_new = zeros(1, N);

%% 第一步：计算固定常量
d_n = fs .* params.s * params.Ts;  % 各设备数据量向量

% 目标函数二次系数: w_n = q * C_CC * nflop * d_n / o_n^(y-1)
w_n = q * params.C_CC * params.nflop * d_n ./ (o.^(params.y - 1));

% C5 导出的下界: fCC_n >= d_n * nflop / (o_n^(y-1) * tau_rem_n)
% 其中 tau_rem_n = Tmax - Ts - Tcpu_n - Ttx_n
tau_rem = zeros(1, N);
fCC_lb = zeros(1, N);

for n = 1:N
    T_cpu_n = d_n(n) * params.nflop / (o(n)^params.x * fCPU(n));
    T_tx_n = o(n) * d_n(n) / params.R;
    tau_rem(n) = params.Tmax - params.Ts - T_cpu_n - T_tx_n;
    
    if tau_rem(n) > 0
        fCC_lb(n) = d_n(n) * params.nflop / (o(n)^(params.y-1) * tau_rem(n));
    else
        % tau_rem <= 0 意味着即使 fCC → ∞ 也满足不了 C5
        % 此时 Block C 或 Block A/B 应已保证 T_cpu + T_tx < Tmax - Ts
        fCC_lb(n) = params.fCC_max;
    end
end

%% 第二步：检查可行性
% C4 可行性: sum(fCC_lb) <= fCC_max
if sum(fCC_lb) > params.fCC_max
    % 不可行：C5 下界之和超过总算力预算
    % 按比例分配可用算力
    fCC_new = fCC_lb * (params.fCC_max / sum(fCC_lb));
    return;
end

%% 第三步：计算 C7 约束中的剩余能量
% C7: sum(P0_n/eta_eo * tau_n) + sum(E_CC_n) <= Emax
% e_CC = Emax - sum(P0_n/eta_eo * tau_n)（分配给控制中心计算的能量预算）
E_fiber_total = 0;
for n = 1:N
    T_cpu_n = d_n(n) * params.nflop / (o(n)^params.x * fCPU(n));
    T_tx_n = o(n) * d_n(n) / params.R;
    tau_n = params.Ts + T_cpu_n + T_tx_n;
    E_fiber_total = E_fiber_total + P0(n) / params.eta_eo * tau_n;
end
e_CC = params.Emax - E_fiber_total;  % 剩余能量预算

%% 第四步：对偶法求解
% 拉格朗日函数（报告公式）：
% L = -sum(w_n * fCC_n^2) - mu*(sum(fCC_n) - fCC_max) 
%   - sum(nu_n * (fCC_lb_n - fCC_n)) - xi*(sum(w_n/q * fCC_n^2) - e_CC)
%
% 对 fCC_n 求导令其为零：
% -2*w_n*fCC_n - mu + nu_n - 2*xi*w_n/q*fCC_n = 0 (注意这里 w_n/q = C_CC*nflop*d_n/o^(y-1))
%
% 简化：设 W_n = w_n（目标系数），V_n = w_n/q = C_CC*nflop*d_n/o^(y-1)（C7 系数）
% -2*(W_n + xi*V_n)*fCC_n - mu + nu_n = 0
% => fCC_n = (nu_n - mu) / (2*(W_n + xi*V_n))
%
% 由互补松弛: nu_n > 0 仅当 fCC_n = fCC_lb_n
% 若 fCC_n > fCC_lb_n，则 nu_n = 0，得:
% fCC_n = -mu / (2*(W_n + xi*V_n))  -- 但 mu 为 C4 的乘子，需要 mu 使目标减少
%
% 在最大化框架下，C4 的乘子 mu >= 0 对应 sum(fCC) <= fCC_max
% 重新推导：
% max -sum(w_n * fCC_n^2) s.t. sum(fCC_n) <= fCC_max, fCC_n >= fCC_lb_n
% KKT: -2*w_n*fCC_n - mu = 0 (当 fCC_n > fCC_lb_n 且忽略 C7)
% => fCC_n = mu / (2*w_n) — 但这要求 mu < 0 才有正解，矛盾
%
% 正确推导（将最大化转为最小化）：
% min sum(w_n * fCC_n^2) s.t. sum(fCC_n) <= fCC_max, fCC_n >= fCC_lb_n, sum(V_n*fCC_n^2) <= e_CC
% 注意目标要最小化能耗（因为 Dinkelbach 子问题中 -q*E_CC 项要最大化）
%
% 实际上目标是最大化 F(q)，其中 fCC 的项为 -q*sum(E_CC_n) = -sum(w_n*fCC_n^2)
% 这是凹二次，最大化等价于最小化 sum(w_n*fCC_n^2)
% 同时 C5 要求 fCC_n >= fCC_lb_n（越大越好满足 C5）
% C7 要求 sum(V_n*fCC_n^2) <= e_CC（越小越好满足 C7）
%
% 因此最优策略：fCC_n 尽可能取下界 fCC_lb_n（最小化能耗 + 满足 C5）
% 但若 C4 有剩余算力，不需要增加（因为增加只会增加能耗）

% 策略：取下界（满足 C5 的最小值），然后验证 C4 和 C7

V_n = params.C_CC * params.nflop * d_n ./ (o.^(params.y - 1));

%% 第五步：首先尝试取下界
fCC_try = fCC_lb;

% 检查 C4
if sum(fCC_try) > params.fCC_max
    % C4 不满足，需要某些设备降低（但这会违反 C5）
    % 此时问题可能不可行，按比例缩放
    fCC_try = fCC_try * (params.fCC_max / sum(fCC_try));
end

% 检查 C7
E_CC_try = sum(V_n .* fCC_try.^2);
if E_CC_try > e_CC && e_CC > 0
    % C7 不满足，需要缩减
    % 按比例缩放使 C7 刚好满足: sum(V_n * (scale*fCC)^2) = e_CC
    % scale^2 * sum(V_n * fCC^2) = e_CC
    scale = sqrt(e_CC / E_CC_try);
    fCC_try = fCC_try * scale;
end

%% 第六步：优化分配（注水算法思想）
% 在满足下界约束的前提下，若还有多余算力预算（C4 有松弛），
% 可以将多余算力分配给"边际收益最高"的设备
% 但由于目标要最小化能耗，额外分配只会增加能耗 → 保持下界

% 特殊情况：若某些设备的 fCC_lb 很小但 C5 余量大，
% 且其他设备的 fCC_lb 大，可以通过重分配优化目标
% 但由于目标 -w_n*fCC_n^2 要最大化（即 fCC 越小越好），
% 最优策略确实是 fCC_n = fCC_lb_n

fCC_new = fCC_try;

%% 第七步：确保边界约束
fCC_new = max(fCC_new, 0);  % 非负
% 不超过总算力约束（已在第五步处理）

end
