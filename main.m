
%% initial 
q_funcs = {@(x) abs(x-1)+1,...
           @(x) exp(-(x-1/2).^2),...
           @(x) sin(8*x)+2*pi/3,...
           @(x) cos(9*x.^2)+1,...
           @(x) 1./(x+0.1)};
L = [exp(1)/2, 1, pi/2, pi/3, exp(2)/4];


% q_funcs = {@(x) abs(x-1)+1,...
%            @(x) exp(-(x-1/2).^2),...
%            @(x) sin(8*x)+2*pi/3,...
%            @(x) cos(9*x.^2)+2,...
%            @(x) 1./(x+0.1),...
%            @(x) 1./(x+0.1).^2,...
%            @(x) exp(x),...
%            @(x) (x >= 0 & x < 0.25)  .* (-35.2*x.^2 + 17.6*x) + ...
%                 (x >= 0.25 & x < 0.75) .* (35.2*x.^2 - 35.2*x + 8.8) + ...
%                 (x >= 0.75 & x <= 1) .* (-35.2*x.^2 + 52.8*x - 17.6),...
%            @(x) besselj(0, 9*x)};
% L = [exp(1)/2, 1, pi/2, pi/3, exp(2)/4, 1.1, 1.2, 1, 1.4];
% 
% q_funcs = {@(x) abs(x-1)+1,...           % q1
%            @(x) exp(-(x-1/2).^2),...     % q2
%            @(x) sin(8*x)+2*pi/3,...      % q3
%            @(x) cos(9*x.^2)+1,...        % q4
%            @(x) 1./(x+0.1),...           % q5
%            @(x) 1./(x+0.1).^2,...        % q6
%            @(x) exp(x),...               % q7
%            @(x) pi^2,...                 % q8
%            @(x) besselj(0, 9*x)};        % q9
% L = [exp(1)/2, 1, pi/2, pi/3, exp(1)^2/4, 1.1, 1.2, 1.3, 1.4];

% q_funcs = {@(x) 0, @(x) 0, @(x) 0, @(x) 0, @(x) 0};
% L = [pi, pi, pi, pi, pi];

num_points = [80, 160, 320, 640, 1280, 2560];  % 
N = 150;  % number of eigenvalues to be computed

%% solve direct problem
p = length(num_points);
lambda_zero = cell(1,p); 
alpha = cell(1,p);

for i = 1:p
    [lambda_zero{i}, alpha{i}] = SL_DirectProblem(q_funcs, N, num_points(i), L);
end

save lambda_zero lambda_zero
save alpha alpha

%% error estimate for direct problem
for i=1:p-1
 
    err1(i)=abs(lambda_zero{i}(11)-lambda_zero{p}(11))/lambda_zero{p}(11);
    err2(i)=abs(lambda_zero{i}(21)-lambda_zero{p}(21))/lambda_zero{p}(21);
    err3(i)=abs(lambda_zero{i}(31)-lambda_zero{p}(31))/lambda_zero{p}(31);
    err4(i)=abs(lambda_zero{i}(41)-lambda_zero{p}(41))/lambda_zero{p}(41);

end

for i=1:p-3

    order1(i) = log(err1(i)/err1(i+1)) / log(2);
    order2(i) = log(err2(i)/err2(i+1)) / log(2);
    order3(i) = log(err3(i)/err3(i+1)) / log(2);
    order4(i) = log(err4(i)/err4(i+1)) / log(2);

end
%% solve inverse problem
q_k_approx = cell(1,p);
k = 5;
N=150;

for i = 1:p

    % % without noise
    % alpha_k = alpha{i}(:, k);
    % lambda_input = lambda_zero{i};

    % with noise
    alpha_init = alpha{i}(:,k);
    lambda_init = lambda_zero{i};

    eta_alpha = 0; %1e-2;
    eta_lambda = 0; %1e-2;

    alpha_k = alpha_init .* (1 + eta_alpha  * randn(size(alpha_init)));
    lambda_input = lambda_init .* (1 + eta_lambda * randn(size(lambda_init)));
    
    % solve
    q_k_approx{i} = SL_InverseProblem1(k, lambda_input, N, alpha_k, num_points(i), L);
    % q_k_approx{i} = SL_InverseProblem2(k, lambda_zero{i}, N, alpha_k, num_points(i), L);
    % q_k_approx{i} = SL_InverseRegularizedAlg(k, lambda_input, N, alpha_k, num_points(i), L, eta_alpha, eta_lambda);
end

%% error estimate for inverse problem

q_k=cell(1,p);
for i=1:p
% 
% grid and true q on this grid
    J = num_points(i) + 1;
    x_vals = linspace(0, L(k), J);

    % 若你的 q_funcs{k} 已向量化可直接调用；否则用 arrayfun
    try
        q_true = q_funcs{k}(x_vals);
    catch
        q_true = arrayfun(q_funcs{k}, x_vals);
    end
    q_true = q_true(:);                    % 列向量
    q_hat  = q_k_approx{i}(:);             % 近似值（列向量）

    % 误差向量
    e = q_hat - q_true;

    % ---- MAE ----
    MAE(i) = mean(abs(e));

    % ---- L2 error: sqrt( (1/Lk) * ∫ |e|^2 dx ) ----
    % 用 trapz 近似积分（与网格一致）
    L2err(i) = sqrt( (1 / L(k)) * trapz(x_vals, abs(e).^2) );

    % ---- Linfty error: max |e| ----
    Linf(i) = max(abs(e));
% 
end

%% plot
xx = linspace(0, L(k), 400);
for i=1:400
    yy(i)=q_funcs{k}(xx(i));
end
% yy = q_funcs{k}(xx);
figure;
plot(xx, yy, 'LineWidth', 2);

hold on;

plot(0:L(k)/num_points(p):L(k), q_k_approx{p}, 'r--', 'LineWidth', 2);
legend('Original Function', 'Approximated Function');
title('Comparison of Original and Approximated Functions');
xlabel('x');
ylabel('q(x)');
grid on;

