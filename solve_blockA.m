function fs_new = solve_blockA(fs, o, fCPU, P0, fCC, q, params)
% SOLVE_BLOCKA 求解 Block A 子问题：优化采样频率 {f_s,n}
%
% 对应报告第 5.1 节：
%   固定 (o, P0, fCPU, fCC) 后，(P1) 关于 {f_s,n} 是可分离的线性规划。
%   目标函数对 f_s,n 线性，约束 C5/C6/C7 中含 f_s,n 的项亦为线性。
%   最优解在可行域端点取得。
%
% 输入：
%   fs    - 当前采样频率向量 (1×N)
%   o     - 压缩因子向量 (1×N)
%   fCPU  - CPU 频率向量 (1×N)
%   P0    - 光功率向量 (1×N)
%   fCC   - 控制中心算力向量 (1×N)
%   q     - 当前 Dinkelbach 参数
%   params - 系统参数结构体
%
% 输出：
%   fs_new - 更新后的采样频率向量 (1×N)

N = params.N;
fs_new = zeros(1, N);

for n = 1:N
    %% 第一步：计算目标函数关于 f_s,n 的线性系数 phi_n
    % phi_n = o_n * s * Ts 
    %       - q * P0_n * s * Ts * nflop / (eta_eo * o_n^x * fCPU_n)
    %       - q * P0_n * o_n * s * Ts / (eta_eo * R)
    %       - q * C_CC * nflop * fCC_n^2 * s * Ts / o_n^(y-1)
    %
    % 若 phi_n > 0：目标关于 f_s,n 单调递增，取上界
    % 若 phi_n < 0：目标关于 f_s,n 单调递减，取下界
    % 若 phi_n = 0：任意值均可，取上界以最大化数据量
    
    term1 = o(n) * params.s * params.Ts;                                    % 分子贡献（正）
    term2 = q * P0(n) * params.s * params.Ts * params.nflop / ...
            (params.eta_eo * o(n)^params.x * fCPU(n));                      % 时延能耗项
    term3 = q * P0(n) * o(n) * params.s * params.Ts / ...
            (params.eta_eo * params.R);                                      % 传输能耗项
    term4 = q * params.C_CC * params.nflop * fCC(n)^2 * params.s * ...
            params.Ts / o(n)^(params.y - 1);                                % 控制中心能耗项
    
    phi_n = term1 - term2 - term3 - term4;
    
    %% 第二步：由约束 C5 计算时延上界 f_s,n^ub
    % C5: Ts + T_cpu + T_tx + T_CC <= Tmax
    % 所有时延项均正比于 f_s,n，整理得：
    % f_s,n <= (Tmax - Ts) / [s * Ts * (nflop/(o_n^x * fCPU_n) + o_n/R + nflop/(o_n^(y-1) * fCC_n))]
    
    delay_coeff = params.s * params.Ts * ( ...
        params.nflop / (o(n)^params.x * fCPU(n)) + ...      % T_cpu 系数
        o(n) / params.R + ...                                  % T_tx 系数
        params.nflop / (o(n)^(params.y-1) * fCC(n)) );        % T_CC 系数
    
    fs_ub_C5 = (params.Tmax - params.Ts) / delay_coeff;
    
    %% 第三步：由约束 C6 计算能量供给上界
    % C6: Es + ECPU + Etx <= eta_oe * P0_n * beta_n * tau_n
    % 各能耗项正比于 f_s,n（因固定其余变量时 tau_n 也含 f_s,n）
    % 此处采用保守估计：用当前 tau_n 近似
    
    % 计算 tau_n 中的 f_s,n 无关常数项
    % tau_n = Ts + Tcpu + Ttx 均正比于 f_s,n 的部分
    tau_coeff = params.s * params.Ts * ( ...
        params.nflop / (o(n)^params.x * fCPU(n)) + ...       % Tcpu 中的 fs 系数
        o(n) / params.R );                                     % Ttx 中的 fs 系数
    
    % E_device = Cs*fs*Ts + C_CPU*nflop*fCPU^2*fs*s*Ts/o^x + ptx*o*fs*s*Ts/R
    energy_coeff = params.Cs * params.Ts + ...                              % Es 系数
        params.C_CPU * params.nflop * fCPU(n)^2 * params.s * params.Ts / o(n)^params.x + ...  % ECPU 系数
        params.ptx_n(n) * o(n) * params.s * params.Ts / params.R;          % Etx 系数
    
    % C6 右端: eta_oe * P0_n * beta_n * (Ts + tau_coeff * fs)
    % 整理: energy_coeff * fs <= eta_oe * P0_n * beta_n * (Ts + tau_coeff * fs)
    % => fs * (energy_coeff - eta_oe*P0*beta*tau_coeff) <= eta_oe*P0*beta*Ts
    rhs_coeff = params.eta_oe * P0(n) * params.beta_n(n) * tau_coeff;
    lhs_net = energy_coeff - rhs_coeff;
    
    if lhs_net > 0
        fs_ub_C6 = params.eta_oe * P0(n) * params.beta_n(n) * params.Ts / lhs_net;
    else
        fs_ub_C6 = inf;  % C6 对 f_s,n 无有效上界
    end
    
    %% 第四步：由约束 C7 计算总能量上界（联合约束）
    % C7 是耦合约束，这里计算设备 n 单独的贡献上界（保守）
    % 总能量中设备 n 贡献正比于 fs_n
    E_other = 0;
    for j = 1:N
        if j ~= n
            % 其他设备的固定能量贡献
            tau_j = params.Ts + fs(j) * params.s * params.Ts * params.nflop / ...
                    (o(j)^params.x * fCPU(j)) + ...
                    o(j) * fs(j) * params.s * params.Ts / params.R;
            % 只取 tau 中不含 fs_n 的部分
            E_other = E_other + P0(j) / params.eta_eo * tau_j + ...
                      params.C_CC * params.nflop * fCC(j)^2 * fs(j) * params.s * params.Ts / o(j)^(params.y-1);
        end
    end
    
    % 设备 n 在 C7 中的贡献
    c7_coeff_n = P0(n) / params.eta_eo * (params.Ts + tau_coeff) + ...
                 params.C_CC * params.nflop * fCC(n)^2 * params.s * params.Ts / o(n)^(params.y-1);
    % 注意 tau_n 中也有 Ts 的常数项
    c7_const_n = P0(n) / params.eta_eo * params.Ts;
    c7_fs_coeff = P0(n) / params.eta_eo * tau_coeff + ...
                  params.C_CC * params.nflop * fCC(n)^2 * params.s * params.Ts / o(n)^(params.y-1);
    
    Emax_remain = params.Emax - E_other - c7_const_n;
    if c7_fs_coeff > 0 && Emax_remain > 0
        fs_ub_C7 = Emax_remain / c7_fs_coeff;
    else
        fs_ub_C7 = inf;
    end
    
    %% 第五步：综合所有上界和下界，确定有效可行域
    fs_upper = min([params.fs_max, fs_ub_C5, fs_ub_C6, fs_ub_C7]);
    fs_lower = params.fs_min;
    
    % 确保可行域非空
    if fs_upper < fs_lower
        fs_upper = fs_lower;  % 退化为下界点
    end
    
    %% 第六步：根据线性系数确定最优解
    % phi_n > 0 → 取上界; phi_n < 0 → 取下界; phi_n = 0 → 取上界
    if phi_n >= 0
        fs_new(n) = fs_upper;
    else
        fs_new(n) = fs_lower;
    end
end

end
