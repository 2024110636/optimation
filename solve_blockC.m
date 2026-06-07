function fCPU_new = solve_blockC(fs, o, fCPU, P0, fCC, q, params)
% SOLVE_BLOCKC 求解 Block C 子问题：优化本地 CPU 频率 {f_CPU,n}
%
% 对应报告第 5.3 节：
%   固定 (o, fs, P0, fCC) 后，目标函数关于 f_CPU,n 为凹函数 -K_n/f，
%   约束 C5、C7 为凸，但 C6 可能非凸。
%
%   拉格朗日函数（报告公式）：
%   L(f, mu, nu, xi) = -K_n/f 
%       - mu_n * (a*f^2 - b/f - c_n)      [C6]
%       - nu_n * (d_n*nflop/(o^x*f) - tau_other)  [C5]
%       - xi_n * (P0*d_n*nflop/(eta_eo*o^x*f) - e_n)  [C7]
%
%   KKT 驻点条件:
%   dL/df = K_n/f^2 - mu_n*(2a*f + b/f^2) + nu_n*d_n*nflop/(o^x*f^2) 
%           + xi_n*P0*d_n*nflop/(eta_eo*o^x*f^2) = 0
%
%   互补松弛条件:
%   mu_n * (a*f^2 - b/f - c_n) = 0
%   nu_n * (d_n*nflop/(o^x*f) - tau_other) = 0
%   xi_n * (P0*d_n*nflop/(eta_eo*o^x*f) - e_n) = 0
%
% 求解策略：
%   枚举所有活跃约束组合（8种），对每种组合检验 KKT 条件，
%   取目标值最大且满足所有约束的解为最优解。
%   当 C6 非全局凸时，嵌入 SCA 内层迭代。
%
% 输入/输出同 solve_blockA

N = params.N;
fCPU_new = zeros(1, N);

for n = 1:N
    %% ========== 第一步：计算固定常量 ==========
    d_n = fs(n) * params.s * params.Ts;
    
    % 目标函数系数: K_n = q * P0_n * d_n * nflop / (eta_eo * o_n^x)
    K_n = q * P0(n) * d_n * params.nflop / (params.eta_eo * o(n)^params.x);
    
    % C6 约束系数: h(f) = a*f^2 - b/f <= c_n
    % a = C_CPU * nflop * d_n / o_n^x
    a_coeff = params.C_CPU * params.nflop * d_n / o(n)^params.x;
    % b = eta_oe * P0_n * beta_n * nflop * d_n / o_n^x
    b_coeff = params.eta_oe * P0(n) * params.beta_n(n) * params.nflop * d_n / o(n)^params.x;
    
    % C6 右端常数: c_n = eta_oe * P0 * beta * (Ts + Ttx) - Es - Etx
    Es_n = params.Cs * fs(n) * params.Ts;
    Ttx_n = o(n) * d_n / params.R;
    Etx_n = params.ptx_n(n) * o(n) * d_n / params.R;
    c_n = params.eta_oe * P0(n) * params.beta_n(n) * (params.Ts + Ttx_n) - Es_n - Etx_n;
    
    % C5 约束: d_n*nflop/(o^x*f) <= tau_other
    % tau_other = Tmax - Ts - Ttx - TCC（C5 中不含 f_CPU 的部分）
    T_CC_n = d_n * params.nflop / (o(n)^(params.y-1) * fCC(n));
    tau_other = params.Tmax - params.Ts - Ttx_n - T_CC_n;
    
    % C5 系数
    c5_coeff = d_n * params.nflop / o(n)^params.x;  % C5 左端 = c5_coeff / f
    
    % C7 约束: P0*d_n*nflop/(eta_eo*o^x*f) <= e_n
    % e_n = Emax - sum_{j≠n}(P0_j/eta_eo * tau_j) - sum_j(E_CC_j) - P0_n/eta_eo*(Ts+Ttx)
    E_other = 0;
    for j = 1:N
        d_j = fs(j) * params.s * params.Ts;
        T_cpu_j = d_j * params.nflop / (o(j)^params.x * fCPU(j));
        T_tx_j = o(j) * d_j / params.R;
        tau_j = params.Ts + T_cpu_j + T_tx_j;
        E_CC_j = params.C_CC * params.nflop * fCC(j)^2 * d_j / o(j)^(params.y-1);
        if j ~= n
            E_other = E_other + P0(j) / params.eta_eo * tau_j + E_CC_j;
        else
            E_other = E_other + E_CC_j;  % 设备 n 的 E_CC 部分
        end
    end
    e_n = params.Emax - E_other - P0(n) / params.eta_eo * (params.Ts + Ttx_n);
    
    % C7 系数
    c7_coeff = P0(n) * d_n * params.nflop / (params.eta_eo * o(n)^params.x);  % C7 左端 = c7_coeff / f
    
    %% ========== 第二步：判断 C6 的凸性条件 ==========
    % 凸性阈值: (b/a)^(1/3)
    convexity_threshold = (b_coeff / a_coeff)^(1/3);
    is_globally_convex = (params.fCPU_min > convexity_threshold);
    
    % 可行域边界
    f_lb = params.fCPU_min;
    f_ub = params.fCPU_max;
    
    % C5 导出的下界
    if tau_other > 0
        fCPU_lb_C5 = c5_coeff / tau_other;
    else
        fCPU_lb_C5 = f_ub;  % 不可行
    end
    f_lb = max(f_lb, fCPU_lb_C5);
    
    if f_lb > f_ub
        fCPU_new(n) = f_ub;
        continue;
    end
    
    %% ========== 第三步：基于 KKT 条件枚举求解 ==========
    % 
    % KKT 系统（报告第 5.3 节）:
    %
    % 驻点条件:
    %   K_n/f^2 - mu*(2a*f + b/f^2) + nu*c5_coeff/f^2 + xi*c7_coeff/f^2 = 0
    %   整理: (K_n + nu*c5_coeff + xi*c7_coeff)/f^2 - mu*(2a*f + b/f^2) = 0
    %   乘以 f^2: (K_n + nu*c5_coeff + xi*c7_coeff) - mu*(2a*f^3 + b) = 0 ...(*)
    %
    % 互补松弛:
    %   mu * (a*f^2 - b/f - c_n) = 0        ... (CS1)
    %   nu * (c5_coeff/f - tau_other) = 0    ... (CS2)
    %   xi * (c7_coeff/f - e_n) = 0          ... (CS3)
    %
    % 对偶可行: mu >= 0, nu >= 0, xi >= 0
    %
    % 枚举活跃约束组合，对每种情况求解：
    
    if is_globally_convex
        %% ===== 情况一：C6 全局凸，标准 KKT 求解 =====
        
        candidates = [];  % 存储候选解 [f_value, objective_value]
        
        %% Case 1: 无约束活跃 (mu=0, nu=0, xi=0)
        % 驻点条件: K_n/f^2 = 0 → 无有限解（K_n > 0）
        % 目标 -K_n/f 单调递增，无约束时 f→∞
        % 因此取上界约束 f = f_ub
        f_candidate = f_ub;
        if check_all_constraints_C(f_candidate, a_coeff, b_coeff, c_n, c5_coeff, tau_other, c7_coeff, e_n, f_lb, f_ub)
            candidates(end+1, :) = [f_candidate, -K_n / f_candidate];
        end
        
        %% Case 2: 仅 C6 活跃 (mu>0, nu=0, xi=0)
        % 互补松弛 CS1: a*f^2 - b/f - c_n = 0
        % 即 a*f^3 - c_n*f - b = 0
        % 驻点条件(*): K_n - mu*(2a*f^3 + b) = 0  → mu = K_n / (2a*f^3 + b)
        % 需要 mu > 0，因 K_n > 0 且 2a*f^3 + b > 0，自动满足
        f_C6 = solve_cubic_C6(a_coeff, b_coeff, c_n, f_lb, f_ub);
        if ~isempty(f_C6)
            mu_val = K_n / (2 * a_coeff * f_C6^3 + b_coeff);
            if mu_val >= 0 && check_all_constraints_C(f_C6, a_coeff, b_coeff, c_n, c5_coeff, tau_other, c7_coeff, e_n, f_lb, f_ub)
                candidates(end+1, :) = [f_C6, -K_n / f_C6];
            end
        end
        
        %% Case 3: 仅 C5 活跃 (mu=0, nu>0, xi=0)
        % 互补松弛 CS2: c5_coeff/f = tau_other → f = c5_coeff / tau_other
        % 驻点条件(*): (K_n + nu*c5_coeff) = 0 → nu = -K_n/c5_coeff < 0
        % 违反对偶可行性，此情况不可行
        % （物理原因：目标递增而 C5 给出下界，C5 活跃时 f 在下界处被"推"向更大值）
        
        %% Case 4: 仅 C7 活跃 (mu=0, nu=0, xi>0)
        % 互补松弛 CS3: c7_coeff/f = e_n → f = c7_coeff / e_n
        % 驻点条件(*): (K_n + xi*c7_coeff) = 0 → xi = -K_n/c7_coeff < 0
        % 违反对偶可行性，此情况不可行
        % （与 Case 3 同理）
        
        %% Case 5: C6 和 C5 同时活跃 (mu>0, nu>0, xi=0)
        % CS1: a*f^2 - b/f = c_n → f = f_C6（同 Case 2）
        % CS2: c5_coeff/f = tau_other → f = c5_coeff / tau_other = fCPU_lb_C5
        % 两个方程需同时满足：仅当 f_C6 == fCPU_lb_C5 时成立（概率为零的巧合）
        % 一般情况：取 min(f_C6, fCPU_lb_C5) 再验证
        f_C5 = c5_coeff / max(tau_other, 1e-30);
        if f_C5 >= f_lb && f_C5 <= f_ub
            if check_all_constraints_C(f_C5, a_coeff, b_coeff, c_n, c5_coeff, tau_other, c7_coeff, e_n, f_lb, f_ub)
                candidates(end+1, :) = [f_C5, -K_n / f_C5];
            end
        end
        
        %% Case 6: C6 和 C7 同时活跃 (mu>0, nu=0, xi>0)
        % CS1: a*f^2 - b/f = c_n → f = f_C6
        % CS3: c7_coeff/f = e_n → f = c7_coeff / e_n
        if e_n > 0
            f_C7 = c7_coeff / e_n;
            if f_C7 >= f_lb && f_C7 <= f_ub
                if check_all_constraints_C(f_C7, a_coeff, b_coeff, c_n, c5_coeff, tau_other, c7_coeff, e_n, f_lb, f_ub)
                    candidates(end+1, :) = [f_C7, -K_n / f_C7];
                end
            end
        end
        
        %% Case 7: 边界解 f = f_lb（C2 下界活跃）
        if check_all_constraints_C(f_lb, a_coeff, b_coeff, c_n, c5_coeff, tau_other, c7_coeff, e_n, f_lb, f_ub)
            candidates(end+1, :) = [f_lb, -K_n / f_lb];
        end
        
        %% Case 8: 边界解 f = f_ub（C2 上界活跃）
        if check_all_constraints_C(f_ub, a_coeff, b_coeff, c_n, c5_coeff, tau_other, c7_coeff, e_n, f_lb, f_ub)
            candidates(end+1, :) = [f_ub, -K_n / f_ub];
        end
        
        %% 从候选解中选择目标值最大的（-K_n/f 最大 ↔ f 最大）
        if ~isempty(candidates)
            [~, best_idx] = max(candidates(:, 2));
            fCPU_opt = candidates(best_idx, 1);
        else
            % 所有候选均不可行，保持当前值
            fCPU_opt = fCPU(n);
        end
        
    else
        %% ===== 情况二：C6 非全局凸，SCA + KKT 求解 =====
        %
        % 将 -b/f 的凹部分进行一阶 Taylor 线性化（报告公式）：
        %   -b/f <= -b/f^(t) + b/(f^(t))^2 * (f - f^(t)) = b/(f^(t))^2 * f - 2b/f^(t)
        % 替换后: h_hat(f) = a*f^2 + b/(f^(t))^2 * f - 2b/f^(t)（凸函数）
        %
        % 在 SCA 近似下，KKT 驻点条件变为：
        %   K_n/f^2 - mu*(2a*f + b/(f^(t))^2) + nu*c5_coeff/f^2 + xi*c7_coeff/f^2 = 0
        
        f_curr = fCPU(n);  % SCA 初始点
        
        for t = 1:params.max_iter_SCA
            f_prev_sca = f_curr;
            
            % SCA 近似后的 C6: a*f^2 + b/f_curr^2 * f - 2b/f_curr <= c_n
            % 即: a*f^2 + (b/f_curr^2)*f - (c_n + 2b/f_curr) <= 0
            b_linear = b_coeff / f_curr^2;
            c_sca = c_n + 2 * b_coeff / f_curr;
            
            % 求 SCA 近似 C6 的上界（二次不等式正根）
            D_disc = b_linear^2 + 4 * a_coeff * c_sca;
            if D_disc >= 0
                f_ub_C6_sca = (-b_linear + sqrt(D_disc)) / (2 * a_coeff);
            else
                f_ub_C6_sca = f_ub;
            end
            
            % KKT 分析（SCA 近似下）：
            % 目标 -K/f 递增，约束给出上界。
            % 最紧的上界决定最优解：
            f_ub_C7 = inf;
            if e_n > 0
                f_ub_C7 = c7_coeff / e_n;  % C7 给出的上界（C7 左端 = c7_coeff/f <= e_n）
                % 注意：C7 是 c7_coeff/f <= e_n，即 f >= c7_coeff/e_n 时满足
                % 所以 C7 实际给出下界而非上界！
                % 重新理解：C7 约束为 sum(P0/eta_eo * tau) <= Emax
                % 其中 tau 含 1/f 项，f 越大 tau 越小 → C7 越容易满足
                % 因此 C7 给出下界: f >= c7_coeff / e_n（当 e_n > 0）
                f_lb_C7 = c7_coeff / e_n;
            else
                f_lb_C7 = f_ub;  % e_n <= 0 意味着 C7 不可行
            end
            
            % 综合各约束：
            % 下界: max(fCPU_min, fCPU_lb_C5, f_lb_C7)
            % 上界: min(fCPU_max, f_ub_C6_sca)
            f_effective_lb = max([f_lb, f_lb_C7]);
            f_effective_ub = min([f_ub, f_ub_C6_sca]);
            
            if f_effective_lb > f_effective_ub
                % 可行域为空，取最近可行点
                f_curr = f_effective_lb;
            else
                % 目标 -K/f 递增 → 取有效上界（KKT: C6 活跃约束边界）
                f_curr = f_effective_ub;
                
                % 验证 KKT 乘子非负性
                % 当解在 C6 边界上: mu = K_n / (2a*f^3 + b) > 0 ✓（自动满足）
            end
            
            % SCA 收敛判断
            if abs(f_curr - f_prev_sca) / max(abs(f_prev_sca), 1e-10) < params.eps_S
                break;
            end
        end
        
        fCPU_opt = f_curr;
    end
    
    %% ========== 第四步：最终赋值 ==========
    fCPU_new(n) = max(f_lb, min(f_ub, fCPU_opt));
end

end

%% =================== 辅助子函数 ===================

function feasible = check_all_constraints_C(f, a, b, c_n, c5_coeff, tau_other, c7_coeff, e_n, f_lb, f_ub)
% CHECK_ALL_CONSTRAINTS_C 检查候选解 f 是否满足 Block C 的所有约束
%
% 约束列表:
%   C2: f_lb <= f <= f_ub (边界)
%   C5: c5_coeff / f <= tau_other
%   C6: a*f^2 - b/f <= c_n
%   C7: c7_coeff / f <= e_n (当 e_n > 0)

tol = 1e-8;
feasible = true;

% C2 边界
if f < f_lb - tol || f > f_ub + tol
    feasible = false; return;
end

% C5
if c5_coeff / f > tau_other + tol
    feasible = false; return;
end

% C6
if a * f^2 - b / f > c_n + tol
    feasible = false; return;
end

% C7
if e_n > 0 && c7_coeff / f > e_n + tol
    feasible = false; return;
end

end

function f_root = solve_cubic_C6(a, b, c_n, f_lb, f_ub)
% SOLVE_CUBIC_C6 求解 C6 约束边界方程: a*f^2 - b/f = c_n
%
% 对应报告 KKT 互补松弛条件 CS1:
%   mu > 0 时 C6 取等: a*f^2 - b/f = c_n
%   等价于: a*f^3 - c_n*f - b = 0
%
% 使用二分法在 [f_lb, f_ub] 上求解

h = @(f) a * f^2 - b / f - c_n;

% 检查端点符号
h_lb = h(f_lb);
h_ub = h(f_ub);

if h_lb > 0
    % C6 在下界处已违反，无可行解
    f_root = [];
    return;
end

if h_ub <= 0
    % C6 在整个域内满足，不存在活跃边界
    f_root = [];
    return;
end

% h(f_lb) <= 0 且 h(f_ub) > 0，存在根
% 二分法求解
lo = f_lb;
hi = f_ub;
for iter = 1:200
    mid = (lo + hi) / 2;
    h_mid = h(mid);
    
    if abs(h_mid) < 1e-12 || (hi - lo) < 1e-12 * f_lb
        f_root = mid;
        return;
    end
    
    if h_mid > 0
        hi = mid;
    else
        lo = mid;
    end
end

f_root = (lo + hi) / 2;
end
