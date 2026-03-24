function [x_hat, y_hat, e_innov] = innovation_form(A, B, C, K_steady, x0_hat, y_meas, u, N)
% 基于稳态增益的新息形式滤波 (教材 Page 55 下半部分公式)

    nx = size(A, 1);
    x_hat = zeros(nx, N); 
    y_hat = zeros(1, N); 
    e_innov = zeros(1, N);
    
    x_curr = x0_hat;
    
    for k = 1:N
        % 1. 模型预测输出
        y_hat(k) = C * x_curr;
        
        % 2. 新息（预报误差）
        e_innov(k) = y_meas(k) - y_hat(k);
        
        x_hat(:, k) = x_curr;
        
        % 3. 稳态新息更新
        x_curr = A * x_curr + B * u(k) + K_steady * e_innov(k);
    end
end