function q_k_approx = SL_InverseProblem1(k,lambda,N, alpha_k,num_points, x)
% This file solves the inverse Strum-Liouville problem on the star-shaped graph.
% solve_potential_IPk 使用 Algorithm 3.1 迭代求解近似的潜在函数 q_k(x)
% 输入：
% lambda_vals - 给定的特征值数组 {λ_n}
% alpha_vals - 权重数组 {α_nk}
% S_tilde - 已知问题 \tilde{L} 中的函数 \tilde{S}_k(x, λ) 的句柄
% dS_tilde - 已知问题 \tilde{L} 中的导数函数 \tilde{S}_k'(x, λ) 的句柄
% q_tilde - 模型问题的潜在函数 q̃_k(x)
% num_points - 空间离散的点数
% tolerance - 迭代误差容限
% max_iter - 最大迭代次数
%
% 输出：
% q_k_approx - 近似的潜在函数 q_k(x)

% by Wang Chao
% Nov 8 2024

%% initial 
% load S
% load dS
% load C
% load dC
% load lambda_zero_bis
% load alpha

%num_points = 100;
tolerance = 1e-10;
max_iter = 400;

%%

x_vals = linspace(0,x(k),num_points+1);
h = x_vals(2)-x_vals(1);
% N = length(lambda);

% for i=1:num_points+1
%     q_k(i) = q_funcs{k}(x_vals(i));
% end

% q_funcs_init = {@(x) 0, @(x) 0, @(x) 0, @(x) 0, @(x) 0};
% q_funcs_init = {@(x) 2-0.8603*x, @(x) 0.7788+0.2866*x, @(x) 2.0944, @(x) 2-1.5655*x, @(x) 10-9.082*x};

q_funcs_init = {
    @(x) 0.8580*x.^2 - 1.6390*x + 2.0000, ...
    @(x) -0.8626*x.^2 + 0.8626*x + 0.7788007831, ...
    @(x) 2.09439510239, ...
    @(x) -0.735010*x.^2 - 1.052825*x + 2, ... 
    @(x) 6.4230*x.^2 - 17.0000*x + 10.0000};

% q_funcs_init = {@(x) -0.1712*x^2-0.6537*x+2,...
%                 @(x) -0.1434*x^2+0.4290*x+0.7788,...
%                 @(x) 2.0944,...
%                 @(x) -1.0989*x^2-0.1331*x+2,...
%                 @(x) -4.1132*x^2-0.5046*x+10};
% q_funcs_init = {
%                 @(x) -0.428093*x.^2 - 0.472460*x + 2,...
%                 @(x)  0.132703*x.^2 + 0.199054*x + 0.778801,...
%                 @(x)  -0.6320216178*x.^2 + 0.5956563136*x + 2.1439588620,...
%                 @(x) -0.735010*x.^2 - 1.052825*x + 2,...
%                 @(x) -4.4466*x.^2 - 3.6107*x + 10};
% q_funcs_init = {@(x) abs(x-1)+1,...
%                 @(x) exp(-(x-1/2).^2),...
%                 @(x) sin(8*x)+2*pi/3,...
%                 @(x) cos(9*x.^2)+1,...
%                 @(x) 1./(x+0.1)};
% q_funcs_init = {
%     @(x) 0.6258693837*x.^2 + -1.4463421262*x + 2.0000000000;
%     @(x) -0.8790290591*x.^2 + 0.8749344835*x + 0.7788007831;
%     @(x) -0.6363818382*x.^2 + 0.5997712798*x + 2.1620793081;
%     @(x) -0.735010*x.^2 + - 1.052825*x + 2;
%     @(x) -4.4466*x.^2 - 3.6107*x + 10;
%     @(x) -79.4797687861*x.^2 + - 108.3815028902*x + 100.0000000000;
%     @(x) 4.4937638740*x.^2 + -0.4486345805*x + 1.0000000000;
%     @(x) 0.0000000000*x.^2 + 0.0000000000*x + 9.8696044011;
%     @(x) -0.6651132634*x.^2 + - 0.7126213536*x + 1.0000000000
% };

S_tilde_lambda_k = [];        dS_tilde_lambda_k = [];
S_tilde_lambdaTilde_k = [];   dS_tilde_lambdaTilde_k = [];

[lambda_tilde_init, alpha_tilde_init] = SL_DirectProblem(q_funcs_init, N, num_points, x);

for i=1:N

    [S, ~, dS, ~] = sol_SL2(q_funcs_init{k}, lambda(i), num_points, x(k));
    [S_tilde, ~, dS_tilde, ~] = sol_SL2(q_funcs_init{k}, lambda_tilde_init(i), num_points, x(k));

    S_tilde_lambda_k(:,i) = S;
    dS_tilde_lambda_k(:,i) = dS;
    S_tilde_lambdaTilde_k(:,i) = S_tilde;
    dS_tilde_lambdaTilde_k(:,i) = dS_tilde;

end

error_history = zeros(1,max_iter);

q_k_new = arrayfun(q_funcs_init{k},x_vals);

S_k = []; S_k_tilde = [];
dS_k = []; dS_k_tilde = [];

q_k_new_up = zeros(1,num_points+1);

for j = 1:max_iter

    for i = 1:N

        [S_k(:,i), dS_k(:,i)] = solve_SLk(q_k_new, lambda(i),x(k));
        [S_k_tilde(:,i), dS_k_tilde(:,i)] = solve_SLk(q_k_new, lambda_tilde_init(i),x(k));

    end

    for n = 1:num_points+1

        sum_term = 0;

        for i=1:N
            
            term1 = alpha_k(i)* dS_k(n,i)*S_tilde_lambda_k(n,i);
            term2 = alpha_k(i)* S_k(n,i)* dS_tilde_lambda_k(n,i);
            term3 = alpha_tilde_init(i,k)* dS_k_tilde(n,i)*S_tilde_lambdaTilde_k(n,i);
            term4 = alpha_tilde_init(i,k)* S_k_tilde(n,i)*dS_tilde_lambdaTilde_k(n,i);
             
            sum_term = sum_term + term1 + term2 - term3 - term4;
            % if j==1 && n == round(num_points/2)
            %    fprintf('i=%d: [%.2e, %.2e, %.2e, %.2e]\n', i, term1, term2, term3, term4);
            % end

        end

        % gamma = 1/norm(sum_term);
        gamma = 2;

        q_k_new_up(n) = q_funcs_init{k}(x_vals(n)) - gamma*sum_term;
        % q_k_new_up(n) = q_k_new(n) - gamma*sum_term;

    end

    error_history(j) = norm(q_k_new_up - q_k_new,2);

    if  j == max_iter || error_history(j)<tolerance
        q_k_approx = q_k_new_up;
        break;
    end

    q_k_new = q_k_new_up;

end

end

function [S, dS] = solve_SLk(q_vec,lambda,x)
    
    num_points = length(q_vec) - 1;
    h = x / num_points;
    % x_vals = linspace(0, x, num_points + 1);

    S = zeros(1, num_points + 1);
    dS = zeros(1, num_points + 1);

    S(1) = 0;      % S_k(r)(0, lambda) = 0
    dS(1) = 1;     % S_k(r)'(0, lambda) = 1

    for n = 1:num_points
        
        % x_n = x_vals(n);

        qn = q_vec(n);
        qn_half = ( q_vec(n) + q_vec(n+1) )/2;
        qn1 = q_vec(n+1);

        k1_1 = h*dS(n);
        k1_2 = h*( qn*S(n) - lambda*S(n) );

        k2_1 = h*( dS(n) + 0.5*k1_2 );
        k2_2 = h*( qn_half*(S(n)+0.5*k1_1) - lambda*(S(n)+0.5*k1_1) );

        k3_1 = h*( dS(n) + 0.5*k2_2 );
        k3_2 = h*( qn_half*(S(n)+0.5*k2_1) - lambda*(S(n)+0.5*k2_1) );

        k4_1 = h*( dS(n) + k3_2 );
        k4_2 = h*( qn1*(S(n)+k3_1) - lambda*(S(n)+k3_1) );

        S(n+1) = S(n) + (1/6)*(k1_1 + 2*k2_1 + 2*k3_1 + k4_1);
        dS(n+1) = dS(n) + (1/6)*(k1_2 + 2*k2_2 + 2*k3_2 + k4_2);
    end

end

