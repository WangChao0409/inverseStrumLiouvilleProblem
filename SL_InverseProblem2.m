function q_k_approx = SL_InverseProblem2(k,lambda, N, alpha_k,num_points, x)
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

%%

x_vals = linspace(0,x(k),num_points+1);
% h = x_vals(2)-x_vals(1);
% N = length(lambda);

% q_funcs_init = {@(x) 0, @(x) 0, @(x) 0, @(x) 0, @(x) 0};
% q_funcs_init = {@(x) 2-0.8603*x, @(x) 0.7788+0.2866*x, @(x) 2.0944, @(x) 2-1.5655*x, @(x) 10-9.082*x};
q_funcs_init = {
                @(x) -0.428093*x.^2 - 0.472460*x + 2,...
                @(x)  0.132703*x.^2 + 0.199054*x + 0.778801,...
                @(x)  x.^2+1,...
                @(x) -0.735010*x.^2 - 1.052825*x + 2,...
                @(x) -4.4466*x.^2 - 3.6107*x + 10};
% 
% q_funcs_init = {
%                  @(x) -0.9183985355*sin(pi*x/1.359140914229523) + 2.0000000000,...
%                  @(x)  0.2258196116*sin(pi*x/1.000000000000000) + 0.7788007831,...
%                  @(x)  0.0000000000*sin(pi*x/1.570796326794897) + 2.0943951024,...
%                  @(x) -1.2879495700*sin(pi*x/1.047197551196598) + 2.0000000000,...
%                  @(x) -13.1833048578*sin(pi*x/1.847264024732662) + 10.0000000000};

% q_funcs_init = {
%     @(x) 0.6258693837*x.^2 + -1.4463421262*x + 2.0000000000;
%     @(x) -0.8790290591*x.^2 + 0.8749344835*x + 0.7788007831;
%     @(x) -0.6363818382*x.^2 + 0.5997712798*x + 2.1620793081;
%     @(x) 1.7087316700*x.^2 + -2.8407020056*x + 3.0000000000;
%     @(x) 7.5264720689*x.^2 + -17.8159700551*x + 9.0000000000;
%     @(x) 14.9689813633*x.^2 + -33.6962546970*x + 100.0000000000;
%     @(x) 4.4937638740*x.^2 + -0.4486345805*x + 1.0000000000;
%     @(x) 15.7408774027*x.^2 + -17.7489723483*x + 0.0000000000;
%     @(x) -0.4738972183*x.^2 + 0.6749773144*x + 1.0000000000
% };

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

for i=1:num_points+1
    q_k_lambda(i) = q_funcs_init{k}(x_vals(i));
end

[lambda_tilde_init, alpha_tilde_init] = SL_DirectProblem(q_funcs_init, N, num_points, x);

S_tilde_lambda_k = [];        dS_tilde_lambda_k = [];
S_tilde_lambdaTilde_k = [];   dS_tilde_lambdaTilde_k = [];

% 4th order Runger Kutta 
for i=1:N

    [S, ~, dS, ~] = sol_SL2(q_funcs_init{k}, lambda(i), num_points, x(k));
    [S_tilde, ~, dS_tilde, ~] = sol_SL2(q_funcs_init{k}, lambda_tilde_init(i), num_points, x(k));

    S_tilde_lambda_k(:,i) = S;
    dS_tilde_lambda_k(:,i) = dS;
    S_tilde_lambdaTilde_k(:,i) = S_tilde;
    dS_tilde_lambdaTilde_k(:,i) = dS_tilde;

end
% % ode45
% for i=1:N
% 
%     [S, ~, dS, ~] = sol_SL2_ode45(q_funcs_init{k}, lambda(i), num_points, x(k));
%     [S_tilde, ~, dS_tilde, ~] = sol_SL2_ode45(q_funcs_init{k}, lambda_tilde_init(i), num_points, x(k));
% 
%     S_tilde_lambda_k_ode45(:,i) = S;
%     dS_tilde_lambda_k_ode45(:,i) = dS;
%     S_tilde_lambdaTilde_k_ode45(:,i) = S_tilde;
%     dS_tilde_lambdaTilde_k_ode45(:,i) = dS_tilde;
% 
% end

for m = 1:num_points+1

    % x = x_vals(m);

    % solve for S_k

    % construct D
    D = zeros(2*N,2*N);

    for i = 1:N
        for j = 1:N

            D(i,j) = safe_trapz(x_vals(1:m), S_tilde_lambda_k(1:m,i).*S_tilde_lambda_k(1:m,j));
            D(i,j+N) = safe_trapz(x_vals(1:m), S_tilde_lambda_k(1:m,i).*S_tilde_lambdaTilde_k(1:m,j));
            D(i+N,j) = safe_trapz(x_vals(1:m), S_tilde_lambdaTilde_k(1:m,i).*S_tilde_lambda_k(1:m,j));
            D(i+N,j+N) = safe_trapz(x_vals(1:m), S_tilde_lambdaTilde_k(1:m,i).*S_tilde_lambdaTilde_k(1:m,j));

        end
    end

    % construct A
    A = eye(2*N);
    b_S = [S_tilde_lambda_k(m,:)';S_tilde_lambdaTilde_k(m,:)'];

    for n = 1:N
        for s = 1:N

            A(n,s) = A(n,s) + alpha_k(n) * D(n,s);
            A(n,s+N) = A(n,s+N) - alpha_tilde_init(n,k) * D(n,s+N);
            A(n+N,s) = A(n+N,s) + alpha_k(n) * D(n+N,s);
            A(n+N,s+N) = A(n+N,s+N) - alpha_tilde_init(n,k) * D(n+N,s+N);

        end
    end

    conA(m)=cond(A);
    temp = A\b_S;
    S_lambda_k(m,:) = temp(1:N)';
    S_lambdaTilde_k(m,:) = temp(1+N:2*N)';

    % solve for dS_k
    A_prime = eye(2*N);
    b_dS = [dS_tilde_lambda_k(m,:)';dS_tilde_lambdaTilde_k(m,:)'];

    % construct D^prime
    for i = 1:N
        for j = 1:N
            dD(i,j) = S_tilde_lambda_k(m,i)*S_tilde_lambda_k(m,j);
            dD(i,j+N) = S_tilde_lambda_k(m,i)*S_tilde_lambdaTilde_k(m,j);
            dD(i+N,j) = S_tilde_lambdaTilde_k(m,i)*S_tilde_lambda_k(m,j);
            dD(i+N,j+N) = S_tilde_lambdaTilde_k(m,i)*S_tilde_lambdaTilde_k(m,j);
        end
    end

    % construct A^prime
    for n = 1:N
        sum_term1=0;
        sum_term2=0;
        for s = 1:N

            A_prime(n,s) = A_prime(n,s) + alpha_k(n) * D(n,s);
            A_prime(n,s+N) = A_prime(n,s+N) - alpha_tilde_init(n,k) * D(n,s+N);
            A_prime(n+N,s) = A_prime(n+N,s) + alpha_k(n) * D(n+N,s) ;
            A_prime(n+N,s+N) = A_prime(n+N,s+N) - alpha_tilde_init(n,k) * D(n+N,s+N);

            sum_term1 = sum_term1 + alpha_k(n)*dD(n,s)*S_lambda_k(m,s)...
                        - alpha_tilde_init(n,k)*dD(n,s+N)*S_lambdaTilde_k(m,s);
            sum_term2 = sum_term2 + alpha_k(n)*dD(n+N,s)*S_lambda_k(m,s)...
                        - alpha_tilde_init(n,k)*dD(n+N,s+N)*S_lambdaTilde_k(m,s);

        end

        b_dS(n) = b_dS(n) - sum_term1;
        b_dS(n+N) = b_dS(n+N) - sum_term2;

    end

    conAprime(m)=cond(A_prime);
    temp = A_prime\b_dS;
    dS_lambda_k(m,:) = temp(1:N)';
    dS_lambdaTilde_k(m,:) = temp(1+N:2*N)';

    % compute q_k_approx
    sum_term = 0;
    for n = 1:N

        sum_term = sum_term + alpha_k(n)*dS_lambda_k(m,n)*S_tilde_lambda_k(m,n)...
                  + alpha_k(n)*S_lambda_k(m,n)*dS_tilde_lambda_k(m,n)...
                  - alpha_tilde_init(n,k)*dS_lambdaTilde_k(m,n)*S_tilde_lambdaTilde_k(m,n)...
                  - alpha_tilde_init(n,k)*S_lambdaTilde_k(m,n)*dS_tilde_lambdaTilde_k(m,n);

    end
    q_k_approx(m) = q_k_lambda(m) - 2*sum_term;

end

save conA conA
save conAprime conAprime
end

function D = safe_trapz(x, s)
    if length(x) < 2
        D = 0;
    else
        D = trapz(x, s);
    end
end
