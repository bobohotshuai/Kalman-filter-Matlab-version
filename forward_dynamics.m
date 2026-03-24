function [x_true, y_true, y_meas] = forward_dynamics(A, B, C, Q, R, x0, u, N)
% 模拟真实电机系统响应

    nx = size(A, 1);
    x_true = zeros(nx, N); 
    y_true = zeros(1, N); 
    y_meas = zeros(1, N);
    
    x_curr = x0;
    
    for k = 1:N
        W = chol(Q)' * randn(nx,1);
        V = sqrt(R) * randn;    
        
        x_true(:, k) = x_curr;
        y_true(k) = C * x_curr;
        
        % 叠加观测噪声
        y_meas(k) = y_true(k) + V;
        
        % 状态演进
        x_curr = A * x_curr + B * u(k) + W;
    end
end