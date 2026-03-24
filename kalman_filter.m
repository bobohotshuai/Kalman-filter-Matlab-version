function [x_hat, P_hist, K_hist] = kalman_filter(A, B, C, Q, R, x0_hat, P0, y_meas, u, N)
% 按照教材 Page 50 逻辑实现
    nx = size(A, 1);
    x_hat = zeros(nx, N); 
    K_hist = zeros(nx, N); 
    P_hist = zeros(nx, nx, N);
    
    x_prior = x0_hat; 
    P_prior = P0;
    
    for k = 1:N
        %% 1. 更新步骤 (Update Step)
        
        % 卡尔曼增益
        K = P_prior * C' / (C * P_prior * C' + R);
        
        % 后验状态估计
        x_post = x_prior + K * (y_meas(k) - C * x_prior);
        
        % 后验协方差
        P_post = (eye(nx) - K * C) * P_prior;
        
        x_hat(:, k) = x_post;
        K_hist(:, k) = K;
        P_hist(:,:,k) = P_post;
        
        %% 2. 预测步骤 (Prediction Step)
        
        % 状态预测
        x_prior = A * x_post + B * u(k);
        
        % 协方差预测
        P_prior = A * P_post * A' + Q;
    end
end