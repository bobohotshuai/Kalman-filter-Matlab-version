% =========================================================
% 直流电机离散状态空间模型与卡尔曼滤波对比 (主程序)
% =========================================================
clear; clc; close all;

%% =============== 1. 物理参数与连续模型 (Page 54) ===============
K_t = 0.05; 
J = 0.01; 
B_v = 0.1; 
C_m = 0.05; 
C_e = 0.05; 
R = 2.0; 
L = 0.5;

% 【练习】请根据 Page 54 式填写连续状态空间矩阵 A_tilde
A_tilde = [ 
    0              1                  0;
    0   -(B_v + C_m)/J         K_t/J;
    0      -C_e/L            -R/L
];

B_tilde = [ 
    0;
    0;
    1/L
];

C_tilde = [1 0 0];   % 只测角度

%% =============== 2. 系统离散化 (Page 54) ===============
Ts = 0.01; 
% 【练习】请填写离散化公式 (提示：使用 expm 和 integral)
Ad = expm(A_tilde * Ts);

Bd = integral(@(tau) expm(A_tilde * tau) * B_tilde, ...
              0, Ts, 'ArrayValued', true);

Cd = C_tilde;

%% =============== 3. 噪声与初始设置 ===============
Qk = diag([1e-6, 1e-5, 1e-4]); 
Rk = 1e-3;                     
x0_true = [0; 0; 0]; 
x0_hat = [0; 0; 0]; 
P0 = eye(3);
N = 5000; 
t = (0:N-1)' * Ts; 
ud = 12 * ones(N, 1);

%% =============== 4. 运行仿真 (调用子函数) ===============
% 1. 真实系统前向仿真
[x_true, y_true, y_meas] = forward_dynamics(Ad, Bd, Cd, Qk, Rk, x0_true, ud, N);

% 2. 标准卡尔曼滤波 (时变递推)
[x_hat_std, P_std, K_std] = kalman_filter(Ad, Bd, Cd, Qk, Rk, x0_hat, P0, y_meas, ud, N);

% 3. 新息形式卡尔曼滤波 (稳态增益)
K_steady = compute_steady_kalman_gain(Ad, Bd, Cd, Qk, Rk);
[x_hat_innov, y_hat_innov, e_innov] = innovation_form(Ad, Bd, Cd, K_steady, x0_hat, y_meas, ud, N);

%% =============== 7. 结果可视化 ===============
% 图1：状态估计跟踪对比
figure('Name', '状态估计跟踪', 'Position', [100, 100, 1000, 600]);
state_names = {'角度 x_1', '角速度 x_2', '电流 x_3'};
for i = 1:3
    subplot(3, 1, i);
    plot(t, x_true(i,:), 'k-', 'LineWidth', 1.5); hold on;
    plot(t, x_hat_std(i,:), 'b--', 'LineWidth', 1.5);
    plot(t, x_hat_innov(i,:), 'r-.', 'LineWidth', 1.2);
    ylabel(state_names{i}); grid on;
    if i == 1
        legend('真实状态', '标准KF估计', '稳态新息估计', 'Location', 'Best');
        title('标准卡尔曼滤波 vs 稳态新息模型 状态跟踪');
    end
end
xlabel('时间 (s)');

% 图2：稳态增益收敛性分析
figure('Name', '卡尔曼增益收敛分析', 'Position', [150, 150, 800, 400]);
plot(t, K_std(1,:), 'b-', 'LineWidth', 1.5); hold on;
plot(t, K_std(2,:), 'g-', 'LineWidth', 1.5);
plot(t, K_std(3,:), 'm-', 'LineWidth', 1.5);
yline(K_steady(1), 'b--', 'LineWidth', 2);
yline(K_steady(2), 'g--', 'LineWidth', 2);
yline(K_steady(3), 'm--', 'LineWidth', 2);
xlim([0, 0.5]); % 只看前 0.5 秒的收敛过程
title('标准KF增益 K_t 向稳态增益 K(\theta) 的收敛过程 (Zoomed)');
xlabel('时间 (s)'); ylabel('增益值'); grid on;
legend('K_t(1)', 'K_t(2)', 'K_t(3)', '稳态 K_1', '稳态 K_2', '稳态 K_3');

% 图3：新息序列 (预报误差)
figure('Name', '预报误差分析', 'Position', [200, 200, 800, 300]);
plot(t, e_innov, 'k-', 'LineWidth', 1);
title('稳态滤波的新息预报误差 e_t (应表现为零均值白噪声)');
xlabel('时间 (s)'); ylabel('e_t'); grid on;