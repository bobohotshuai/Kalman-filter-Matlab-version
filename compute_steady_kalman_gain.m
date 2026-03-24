function K_steady = compute_steady_kalman_gain(A, B, C, Q, R)
% 求解代数 Riccati 方程 (Page 55)

    R12 = zeros(size(A, 1), 1);
    
    % 求解稳态 Riccati 方程
    [P_bar, ~, ~] = idare(A', C', Q, R, R12, eye(size(A)));
    
    % 计算稳态卡尔曼增益
    K_steady = P_bar * C' / (C * P_bar * C' + R);
end