function fCPU_new = solve_blockC(fs, o, fCPU, P0, fCC, q, params)
% SOLVE_BLOCKC 求解 Block C 子问题：优化本地 CPU 频率 {f_CPU,n}
%
% 对应报告第 5.3 节：
%   固定 (o, fs, P0, fCC) 后，目标函数关于 f_CPU,n 为凹函数 -K_n/f，
%   约束 C5、C7 为凸，但 C6 可能非凸。
%
%   C6 约束函数: h(f) = a*f^2 - b/f
%   h''(f) = 2a - 2b/f^3
%   - 情况一: f_CPU_min > (b/a)^(1/3) → C6 全局凸 → 标准凸优化
%   - 情况二: 否则 → 需 SCA 处理凹部分 -b/f
%
% 求解方法：
%   情况一：直接在 [fCPU_min, fCPU_max] 上求解凹最大化（fminbnd）
%   情况二：SCA 内层迭代，将 -b/f 线性化后求解凸近似
%
% 输入/输出同 solve_blockA

N = params.N;
fCPU_new = zeros(1, N);

for n = 1:N
    %% 第一步：计算固定常量
    d_n = fs(n) * params.s * params.Ts;
    
    % 目标函数系数 K_n = q * P0_n * d_n * nflop / (eta_eo * o_n^x)
    K_n = q * P0(n) * d_n * params.nflop / (params.eta_eo * o(n)^params.x);
    
    % C6 约束系数
    % a = C_CPU * nflop * d_n / o_n^x
    a_coeff = params.C_CPU * params.nflop * d_n / o(n)^params.x;
    % b = eta_oe * P0_n * beta_n * nflop * d_n / o_n^x
    b_coeff = params.eta_oe * P0(n) * params.beta_n(n) * params.nflop * d_n / o(n)^params.x;
    
    %% 第二步：判断 C6 的凸性条件
    % 凸性阈值: (b/a)^(1/3) = (eta_oe * P0_n * beta_n / C_CPU)^(1/3)
    convexity_threshold = (b_coeff / a_coeff)^(1/3);
    is_globally_convex = (params.fCPU_min > convexity_threshold);
    
    %% 第三步：确定 C5 导出的可行域下界
    % C5: d_n * nflop / (o^x * f_CPU) <= Tmax - Ts - Ttx - TCC
    T_other = params.Tmax - params.Ts - ...
              o(n) * d_n / params.R - ...                               % T_tx
              d_n * params.nflop / (o(n)^(params.y-1) * fCC(n));       % T_CC
    
    if T_other > 0
        fCPU_lb_C5 = d_n * params.nflop / (o(n)^params.x * T_other);
    else
        fCPU_lb_C5 = params.fCPU_max;  % T_other <= 0 意味着无可行解
    end
    
    % 综合下界
    f_lb = max(params.fCPU_min, fCPU_lb_C5);
    f_ub = params.fCPU_max;
    
    if f_lb > f_ub
        fCPU_new(n) = f_ub;  % 可行域退化
        continue;
    end
    
    %% 第四步：求解优化问题
    if is_globally_convex
        %% 情况一：C6 全局凸 → 标准凹最大化
        % 目标: max -K_n / f  ⟺  min K_n / f
        % 目标单调递减（K_n > 0 → -K_n/f 关于 f 递增）
        % 因此最优解尽可能大，受约束限制
        
        % C6 约束上界: a*f^2 - b/f <= c_n
        % 其中 c_n = eta_oe * P0_n * beta_n * Ts - Es - Etx（不含 fCPU 的能耗项）
        Es_n = params.Cs * fs(n) * params.Ts;
        Etx_n = params.ptx_n(n) * o(n) * d_n / params.R;
        c_n = params.eta_oe * P0(n) * params.beta_n(n) * params.Ts - Es_n - Etx_n;
        
        % 加上 C6 中 tau 包含 fCPU 的部分的修正
        % 完整 C6: ECPU <= eta_oe * P0 * beta * tau - Es - Etx
        % 其中 tau = Ts + Tcpu + Ttx, Tcpu = d_n*nflop/(o^x*f)
        % ECPU = C_CPU * nflop * f^2 * d_n / o^x
        % 整理: C_CPU*nflop*d_n/o^x * f^2 <= eta_oe*P0*beta*(Ts + d_n*nflop/(o^x*f) + Ttx) - Es - Etx
        % => a*f^2 - b/f <= c_n + eta_oe*P0*beta*Ttx - Es - Etx
        % 简化: a*f^2 - b/f <= c_n_full
        Ttx_n = o(n) * d_n / params.R;
        c_n_full = params.eta_oe * P0(n) * params.beta_n(n) * (params.Ts + Ttx_n) - Es_n - Etx_n;
        
        % 求 C6 约束的上界: 解 a*f^2 - b/f = c_n_full
        % 即 a*f^3 - c_n_full*f - b = 0（乘以 f）
        % 用二分法求解
        h_C6 = @(f) a_coeff * f^2 - b_coeff / f - c_n_full;
        
        if h_C6(f_ub) <= 0
            % C6 在整个可行域内满足，最优解取上界
            fCPU_opt = f_ub;
        elseif h_C6(f_lb) > 0
            % C6 在下界处已违反，取下界
            fCPU_opt = f_lb;
        else
            % C6 约束活跃，用二分法找到 h(f) = 0 的根
            fCPU_opt = bisection_root_C(@(f) h_C6(f), f_lb, f_ub, params.eps_S * f_lb);
        end
        
    else
        %% 情况二：C6 非全局凸 → SCA 迭代
        % 将 -b/f 的凹部分进行一阶 Taylor 线性化：
        % -b/f <= -b/f^(t) + b/(f^(t))^2 * (f - f^(t)) = b/(f^(t))^2 * f - 2b/f^(t)
        % 替换后: h_hat(f) = a*f^2 + b/(f^(t))^2 * f - 2b/f^(t)（凸函数）
        
        f_curr = fCPU(n);  % SCA 初始点
        
        for t = 1:params.max_iter_SCA
            f_prev_sca = f_curr;
            
            % 构造 SCA 近似后的 C6 约束
            % h_hat(f) = a*f^2 + b/f_curr^2 * f - 2b/f_curr
            % 约束: h_hat(f) <= c_n_full
            Es_n = params.Cs * fs(n) * params.Ts;
            Etx_n = params.ptx_n(n) * o(n) * d_n / params.R;
            Ttx_n = o(n) * d_n / params.R;
            c_n_full = params.eta_oe * P0(n) * params.beta_n(n) * (params.Ts + Ttx_n) - Es_n - Etx_n;
            
            % SCA 近似约束: a*f^2 + b/f_curr^2 * f - 2b/f_curr <= c_n_full
            % 即: a*f^2 + (b/f_curr^2)*f - (c_n_full + 2b/f_curr) <= 0
            b_linear = b_coeff / f_curr^2;
            c_sca = c_n_full + 2 * b_coeff / f_curr;
            
            % 解二次不等式: a*f^2 + b_linear*f - c_sca <= 0
            % 判别式 D = b_linear^2 + 4*a*c_sca
            D_disc = b_linear^2 + 4 * a_coeff * c_sca;
            
            if D_disc < 0
                % 无实数根，约束始终满足或始终不满足
                if a_coeff * f_lb^2 + b_linear * f_lb - c_sca <= 0
                    f_ub_sca = f_ub;
                else
                    f_ub_sca = f_lb;
                end
            else
                % 正根为约束上界
                f_ub_sca = (-b_linear + sqrt(D_disc)) / (2 * a_coeff);
                f_ub_sca = min(f_ub_sca, f_ub);
            end
            
            % 目标 -K_n/f 递增 → 取上界（受约束限制）
            f_curr = max(f_lb, min(f_ub_sca, f_ub));
            
            % SCA 收敛判断
            if abs(f_curr - f_prev_sca) / max(abs(f_prev_sca), 1e-10) < params.eps_S
                break;
            end
        end
        
        fCPU_opt = f_curr;
    end
    
    %% 第五步：确保满足 C7 约束（全局耦合约束，保守处理）
    fCPU_new(n) = max(f_lb, min(f_ub, fCPU_opt));
end

end

%% =================== 辅助子函数 ===================

function root = bisection_root_C(f, a, b, tol)
% 二分法求解 f(x) = 0

fa = f(a);
for iter = 1:200
    mid = (a + b) / 2;
    fmid = f(mid);
    
    if abs(fmid) < tol * 0.01 || (b - a) < tol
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
