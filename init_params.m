function params = init_params()
% INIT_PARAMS 初始化光纤供能传感网络能效最大化问题的所有系统参数
%
% 参数取值依据：求解推导报告第10节（常量参数取值）
% 参考文献：ITU-T G.652, IEEE MEC, PoF 相关期刊
%
% 输出：
%   params - 结构体，包含所有系统常量和约束边界

%% =================== 系统规模参数 ===================
params.N = 10;                  % 前端传感设备数量

% 设备到控制中心的距离 (km)，均匀分布 0.5~5 km
params.Ln = linspace(5, 20, params.N);

%% =================== 传感与采样参数 ===================
params.s = 2;                  % bits/sample，16-bit ADC 分辨率
params.Ts = 0.5;                % 采样时间窗口 (s)
params.Cs = 2e-7;               % 采样功耗因子 (W/Hz)，P_ADC = Cs * fs
params.fs_min = 1e6;            % 最小采样频率 1 kHz
params.fs_max = 2e6;          % 最大采样频率 100 kHz

%% =================== 语义压缩参数 ===================
params.x = 2;                   % 压缩复杂度指数（传感端）
params.y = 2;                   % 恢复复杂度指数（控制中心）
params.o_min = 0.1;             % 最小压缩因子（10:1 最大压缩比）

%% =================== 计算模型参数 ===================
params.nflop = 100;             % 处理 1 bit 数据所需 CPU 周期数 (cycles/bit)
params.C_CPU = 1e-28;           % 传感设备 CPU 效率因子（有效开关电容系数）
params.C_CC = 1e-28;            % 控制中心 CPU 效率因子
params.fCPU_min = 0.5e9;        % 传感设备最低 CPU 频率 100 MHz
params.fCPU_max = 1e9;
params.fCC_max = 10e9;          % 控制中心总算力上限 10 GHz

%% =================== 光纤传输参数 ===================
params.alpha_fiber = 0.2;      % 光纤衰减系数 (dB/km)，G.652 单模 1550nm
params.R = 5e8;                 % 光纤传输速率 1 Gbps
params.eta_oe = 0.30;           % 光电转换效率（光→电）40%
params.eta_eo = 0.10;           % 电光转换效率（电→光）50%

%% =================== 链路预算参数 ===================
params.Prec = -25;              % 接收机灵敏度 (dBm)
params.alpha_con = 1.0;         % 连接器插入损耗 (dB)
params.alpha_splice = 1.0;      % 光纤接头损耗 (dB)
params.MS = 3;                  % 系统裕度 (dB)

%% =================== 系统约束参数 ===================
params.Tmax = 2;              % 最大允许端到端时延 (s)
params.Emax = 75;               % 控制中心总能量上限 (J)

%% =================== 算法收敛参数 ===================
params.eps_D = 1e-4;            % Dinkelbach 外层收敛阈值
params.eps_B = 1e-3;            % BCD 中层收敛阈值
params.eps_S = 1e-3;            % SCA 内层收敛阈值
params.max_iter_Dink = 50;      % Dinkelbach 最大迭代次数
params.max_iter_BCD = 100;      % BCD 最大迭代次数
params.max_iter_SCA = 20;       % SCA 最大迭代次数

%% =================== 派生参数计算 ===================
% 光纤衰减因子 beta_n = 10^(-alpha * Ln / 10)
params.beta_n = 10.^(-params.alpha_fiber * params.Ln / 10);
%params.fCPU_max = linspace(1.0e9, 0.4e9, params.N); 

% 每台设备的回传电功率 p_tx_n (W)，由链路预算确定
% 链路损耗 = alpha * L + alpha_con + alpha_splice (dB)
% 发射光功率 Ptx_dBm = Prec + 链路损耗 + 系统裕度
% 发射电功率 = 10^(Ptx_dBm/10) / 1000 / eta_eo
CL_n = params.alpha_fiber * params.Ln + params.alpha_con + params.alpha_splice;
Ptx_dBm = params.Prec + CL_n + params.MS;
params.ptx_n = (10.^(Ptx_dBm / 10) / 1000) / params.eta_eo;  % 电功率 (W)

end
