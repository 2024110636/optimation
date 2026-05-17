function o_new = solve_blockB(fs, o, fCPU, P0, fCC, q, params)
% SOLVE_BLOCKB 求解 Block B 子问题：优化压缩因子 {o_n}
%
% 对应报告第 5.2 节：
%   固定 (fs, P0, fCPU, fCC) 后，目标函数关于 o_n 是逐设备可分的凹函数。
%   g(o_n) = o_n - A_n * o_n^(-x) - B_n * o_n - C_n * o_n^(-(y-1))
%   二阶导数 g''(o_n) < 0，严格凹。
%
%   约束 C6 可能非凸（当 alpha_n < 0 时），需 SCA 处理。
%   无需 SCA 时，由一阶条件数值求解驻点方程。
%
% 求解方法：
%   - 若 alpha_n >= 0：凹最大化 + 凸约束，用二分法/fminbnd求解
%   - 若 alpha_n < 0：嵌入 SCA 内层迭代
%
% 输入/输出同 solve_blockA

N = params.N;
o_new = zeros(1, N);

for n = 1:N
    %% 第一步：计算固定常量 d_n 和目标函数系数 A_n, B_n, C_n
    % d_n = f_s,n * s * Ts（当前块中的已知常量）
    d_n = fs(n) * params.s * params.Ts;
    
    % A_n = q * P0_n * nflop / (eta_eo * fCPU_n)
    A_n = q * P0(n) * params.nflop / (params.eta_eo * fCPU(n));
    
    % B_n = q * P0_n / (eta_eo * R)
    B_n = q * P0(n) / (params.eta_eo * params.R);
    
    % C_n = q * C_CC * nflop * fCC_n^2
    C_n = q * params.C_CC * params.nflop * fCC(n)^2;
    
    %% 第二步：判断约束 C6 的凸性（alpha_n 的符号）
    % alpha_n = C_CPU * nflop * fCPU_n^2 - eta_oe * P0_n * beta_n * nflop / fCPU_n
    % 若 alpha_n < 0，C6 中含凹项，需 SCA
    alpha_n = params.C_CPU * params.nflop * fCPU(n)^2 - ...
              params.eta_oe * P0(n) * params.beta_n(n) * params.nflop / fCPU(n);
    
    % gamma_n = ptx_n - eta_oe * P0_n * beta_n
    gamma_n = params.ptx_n(n) - params.eta_oe * P0(n) * params.beta_n(n);
    
    %% 第三步：确定可行域边界
    % C3: o_min <= o_n <= 1
    o_lb = params.o_min;
    o_ub = 1.0;
    
    % C5 约束对 o_n 的可行域限制（数值检查）
    % T_total = Ts + d_n*nflop/(o^x*fCPU) + o*d_n/R + d_n*nflop/(o^(y-1)*fCC) <= Tmax
    % 此约束关于 o_n 不单调（含 o^(-x) 减项和 o 增项），需数值判断
    
    %% 第四步：定义目标函数 g(o) 及其导数
    % g(o) = (1-B_n)*o - A_n*o^(-x) - C_n*o^(-(y-1))
    % g'(o) = (1-B_n) + A_n*x*o^(-(x+1)) + C_n*(y-1)*o^(-y)
    % 注意: g'(o) 中 A_n*x 和 C_n*(y-1) 项为正（因 A_n>0, C_n>0, x>0, y>=1）
    
    g_func = @(oo) (1 - B_n) * oo - A_n * oo^(-params.x) - C_n * oo^(-(params.y-1));
    g_prime = @(oo) (1 - B_n) + A_n * params.x * oo^(-(params.x+1)) + ...
              C_n * (params.y-1) * oo^(-params.y);
    
    %% 第五步：根据 alpha_n 的符号选择求解策略
    if alpha_n >= 0
        %% 情况一：无需 SCA，凹最大化 + 凸约束
        % 策略：数值求解一阶条件 g'(o) = 0，结合边界检查
        
        % 检查边界处的导数符号
        gp_lb = g_prime(o_lb);
        gp_ub = g_prime(o_ub);
        
        if gp_lb <= 0
            % g 在整个可行域单调递减 → 取下界
            o_opt = o_lb;
        elseif gp_ub >= 0
            % g 在整个可行域单调递增 → 取上界
            o_opt = o_ub;
        else
            % 存在内点驻点 g'(o*) = 0，用二分法求解
            o_opt = bisection_root(g_prime, o_lb, o_ub, params.eps_S);
        end
        
        % 检查约束 C5 的满足情况
        o_opt = enforce_C5_constraint_blockB(o_opt, o_lb, o_ub, d_n, fCPU(n), fCC(n), params);
        
    else
        %% 情况二：需要 SCA，处理 C6 中的非凸项
        % alpha_n < 0 时，项 alpha_n / o^x 为凹函数
        % SCA: 在 o^(t) 处用一阶 Taylor 上界替代
        % alpha_n/o^x <= alpha_n*(1+x)/(o^(t))^x - alpha_n*x/(o^(t))^(x+1) * o
        
        o_curr = o(n);  % SCA 初始点为当前值
        
        for t = 1:params.max_iter_SCA
            o_prev_sca = o_curr;
            
            % 构造 C6 的凸近似约束
            % 原始 C6 左端中的凹项: alpha_n * d_n / o^x
            % Taylor 上界: alpha_n * d_n * [(1+x)/o_curr^x - x/o_curr^(x+1) * o]
            % 注意 alpha_n < 0，所以这是一个上界（凹函数的切线在函数上方）
            
            % 在 SCA 近似下，求解凹目标 + 凸约束问题
            % 使用 fminbnd 求解（取负以转为最小化）
            neg_g_with_constraint = @(oo) -g_func(oo) + ...
                penalty_C6_sca(oo, o_curr, d_n, fCPU(n), P0(n), n, alpha_n, gamma_n, params);
            
            % 在 [o_lb, o_ub] 上搜索（含 C6 约束罚函数）
            o_curr = fminbnd(neg_g_with_constraint, o_lb, o_ub, ...
                optimset('TolX', params.eps_S * 0.1));
            
            % 投影到 C5 约束可行域
            o_curr = enforce_C5_constraint_blockB(o_curr, o_lb, o_ub, d_n, fCPU(n), fCC(n), params);
            
            % SCA 收敛判断
            if abs(o_curr - o_prev_sca) / max(abs(o_prev_sca), 1e-10) < params.eps_S
                break;
            end
        end
        
        o_opt = o_curr;
    end
    
    %% 第六步：最终可行性投影
    o_new(n) = max(o_lb, min(o_ub, o_opt));
end

end

%% =================== 辅助子函数 ===================

function root = bisection_root(f, a, b, tol)
% BISECTION_ROOT 二分法求解 f(x) = 0，要求 f(a)*f(b) < 0
%
% 对应报告第 5.2 节中的驻点方程求解：
%   g'(o) = (1-B_n) + A_n*x*o^(-(x+1)) + C_n*(y-1)*o^(-y) = 0

fa = f(a);
for iter = 1:200
    mid = (a + b) / 2;
    fmid = f(mid);
    
    if abs(fmid) < tol * 0.01 || (b - a) / 2 < tol
        root = mid;
        return;
    end
    
    if fa * fmid < 0
        b = mid;
    else
        a = mid;
        fa = fmid;
    end
end
root = (a + b) / 2;
end

function o_out = enforce_C5_constraint_blockB(o_in, o_lb, o_ub, d_n, fCPU_n, fCC_n, params)
% 检查并强制满足 C5 约束
% C5: Ts + d_n*nflop/(o^x*fCPU) + o*d_n/R + d_n*nflop/(o^(y-1)*fCC) <= Tmax

o_out = o_in;

% 计算当前 o 下的总时延
T_total = params.Ts + ...
    d_n * params.nflop / (o_out^params.x * fCPU_n) + ...
    o_out * d_n / params.R + ...
    d_n * params.nflop / (o_out^(params.y-1) * fCC_n);

if T_total > params.Tmax
    % C5 不满足，需要调整 o
    % T_total 关于 o 先减后增（U形），搜索满足 C5 的区间
    % 尝试增大 o（减少计算量）
    o_test = linspace(o_in, o_ub, 50);
    for i = 1:length(o_test)
        T_test = params.Ts + ...
            d_n * params.nflop / (o_test(i)^params.x * fCPU_n) + ...
            o_test(i) * d_n / params.R + ...
            d_n * params.nflop / (o_test(i)^(params.y-1) * fCC_n);
        if T_test <= params.Tmax
            o_out = o_test(i);
            return;
        end
    end
    % 若仍不满足，取使时延最小的 o（可能在边界）
    o_out = o_ub;
end
end

function pen = penalty_C6_sca(o, o_ref, d_n, fCPU_n, P0_n, n_idx, alpha_n, gamma_n, params)
% C6 约束的 SCA 惩罚项（用于不可行时的惩罚方法）
% 当 C6 不满足时返回大惩罚值，否则返回 0

% C6 左端（使用 SCA 近似后的凸形式）
% 原始: alpha_n * d_n / o^x + gamma_n * o * d_n / R + Cs * d_n / s - eta_oe * P0 * beta * Ts
% SCA 近似: 将 alpha_n*d_n/o^x 替换为线性近似

% 简化处理：直接检查原始 C6
Es = params.Cs * d_n / params.s;  % Cs * fs * Ts = Cs * d_n / s
ECPU = params.C_CPU * params.nflop * fCPU_n^2 * d_n / o^params.x;
Etx = params.ptx_n(n_idx) * o * d_n / params.R;
tau = params.Ts + d_n * params.nflop / (o^params.x * fCPU_n) + o * d_n / params.R;
rhs = params.eta_oe * P0_n * params.beta_n(n_idx) * tau;

violation = (Es + ECPU + Etx) - rhs;
if violation > 0
    pen = 1e6 * violation;  % 大惩罚
else
    pen = 0;
end
end
