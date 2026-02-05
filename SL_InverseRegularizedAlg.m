function q_k_approx = SL_InverseRegularizedAlg(k,lambda,N, alpha_k,num_points, x, eta_alpha, eta_lambda)
% Inverse Sturm–Liouville on a star graph (edge k) with regularization:
% spectral taper/TSVD + damping + spatial smoothing + endpoint/mean projection.
% by Wang Chao (regularized edition)

tolerance = 1e-10;
max_iter  = 400;

% ---- grid ----
x_vals = linspace(0,x(k),num_points+1);
J = num_points+1;

% ---- model/initial functions ----
q_funcs_init = {
    @(x) 0.8580*x.^2 - 1.6390*x + 2.0000, ...
    @(x) -0.8626*x.^2 + 0.8626*x + 0.7788007831, ...
    @(x) 2.09439510239, ...
    @(x) -0.735010*x.^2 - 1.052825*x + 2, ... 
    @(x) 6.4230*x.^2 - 17.0000*x + 10.0000};

% evaluate q̃ and目标均值ω（若你有真实ω，可替换为真值）
q_tilde_vec  = arrayfun(q_funcs_init{k}, x_vals).';
omega_target = 0.5 * trapz(x_vals, q_tilde_vec);   % (1/2)∫ q̃

% ---- precompute S̃ at λ_n & λ̃_n ----
S_tilde_lambda_k = [];        dS_tilde_lambda_k = [];
S_tilde_lambdaTilde_k = [];   dS_tilde_lambdaTilde_k = [];

[lambda_tilde_init, alpha_tilde_init] = SL_DirectProblem(q_funcs_init, N, num_points, x);

for i=1:N
    [S, ~, dS, ~]       = sol_SL2(q_funcs_init{k}, lambda(i),              num_points, x(k));
    [S_tilde, ~, dS_t, ~] = sol_SL2(q_funcs_init{k}, lambda_tilde_init(i), num_points, x(k));
    S_tilde_lambda_k(:,i)        = S(:);
    dS_tilde_lambda_k(:,i)       = dS(:);
    S_tilde_lambdaTilde_k(:,i)   = S_tilde(:);
    dS_tilde_lambdaTilde_k(:,i)  = dS_t(:);
end

% ---- regularization knobs ----
%tau    = 0.40;        % damping in (0,1]
%beta   = 1e-4;        % spatial smoothing weight
%use_taper = true;     % true: polynomial taper; false: TSVD
%n0 = 30;  r = 2;      % taper parameters
%Neff = min(N,60);     % TSVD cutoff if use_taper=false

% spectral weights w_n
%if use_taper
%    n = (1:N).';
%    w = (1 + n/n0).^(-r);
%else
%    w = ones(N,1); w(Neff+1:end)=0;
%end

P = choose_reg_params(eta_lambda, eta_alpha, N, 'hann');  % 'hann' | 'tsvd' | 'poly'

tau  = P.tau;
beta = P.beta;
w    = P.w;   

% ---- iteration ----
q_old = q_tilde_vec;                 % 初值 = 模型函数
error_history = zeros(1,max_iter);

S_k = []; S_k_tilde = []; dS_k = []; dS_k_tilde = [];

for j = 1:max_iter

    % recompute S_k, S'_k at (λ_n) and (λ̃_n) for current q_old
    for i = 1:N
        [S_k(:,i), dS_k(:,i)]         = solve_SLk(q_old,              lambda(i),            x(k));
        [S_k_tilde(:,i), dS_k_tilde(:,i)] = solve_SLk(q_old,          lambda_tilde_init(i), x(k));
    end

    % weighted spectral sum (vector, size Jx1)
    sum_term = zeros(J,1);
    for i=1:N
        sum_term = sum_term + w(i) * ( ...
            alpha_k(i)            * dS_k(:,i)              .* S_tilde_lambda_k(:,i) ...
          + alpha_k(i)            *  S_k(:,i)              .* dS_tilde_lambda_k(:,i) ...
          - alpha_tilde_init(i,k) * dS_k_tilde(:,i)        .* S_tilde_lambdaTilde_k(:,i) ...
          - alpha_tilde_init(i,k) *  S_k_tilde(:,i)        .* dS_tilde_lambdaTilde_k(:,i) );
    end
    q_raw = q_tilde_vec - 2*sum_term;

    % damping
    q_new = (1 - tau)*q_old + tau*q_raw;

    % spatial smoothing: (I + beta*Lh) q = rhs (Neumann)
    q_new = smooth1D_neumann(q_new, beta, x(k));

    % projection: endpoints & mean
    q_new(1)   = q_tilde_vec(1);
    q_new(end) = q_tilde_vec(end);
    cur_omega  = 0.5 * trapz(x_vals, q_new);
    q_new = q_new + (omega_target - cur_omega)/(0.5*x(k));  % 加常数使均值匹配

    error_history(j) = norm(q_new - q_old,2);

    q_old = q_new;
    if error_history(j) < tolerance
        break;
    end
end

q_k_approx = q_old.';   % 按你原接口，返回行向量

end %==== function end ====


% ===== helper: marching solver at fixed λ =====
function [S, dS] = solve_SLk(q_vec,lambda_val,xL)
    num_points = length(q_vec) - 1;
    h = xL / num_points;

    S = zeros(num_points + 1,1);
    dS = zeros(num_points + 1,1);

    S(1) = 0;      % S(0,λ)=0
    dS(1) = 1;     % S'(0,λ)=1

    for n = 1:num_points
        qn      = q_vec(n);
        qn_half = 0.5*( q_vec(n) + q_vec(n+1) );
        qn1     = q_vec(n+1);

        k1_1 = h*dS(n);
        k1_2 = h*( qn      *S(n)           - lambda_val*S(n) );

        k2_1 = h*( dS(n) + 0.5*k1_2 );
        k2_2 = h*( qn_half*(S(n)+0.5*k1_1) - lambda_val*(S(n)+0.5*k1_1) );

        k3_1 = h*( dS(n) + 0.5*k2_2 );
        k3_2 = h*( qn_half*(S(n)+0.5*k2_1) - lambda_val*(S(n)+0.5*k2_1) );

        k4_1 = h*( dS(n) + k3_2 );
        k4_2 = h*( qn1    *(S(n)+k3_1)     - lambda_val*(S(n)+k3_1) );

        S(n+1)  = S(n)  + (1/6)*(k1_1 + 2*k2_1 + 2*k3_1 + k4_1);
        dS(n+1) = dS(n) + (1/6)*(k1_2 + 2*k2_2 + 2*k3_2 + k4_2);
    end
end

% ===== helper: (I + beta*Lh) q = rhs with Neumann ends =====
function q = smooth1D_neumann(q, beta, Lk)
    J = numel(q);
    if J<=2 || beta<=0, return; end
    h = Lk/(J-1);

    main = (1 + 2*beta/h^2)*ones(J,1);
    off  = (-beta/h^2)*ones(J-1,1);

    % Neumann 边界修正
    main(1)   = 1 + beta/h^2;
    main(end) = 1 + beta/h^2;

    % 把短对角向量补成 J×1，再一次性组装
    A = spdiags([ [off;0],  main,  [0;off] ], [-1 0 1], J, J);

    % 求解 (I + beta*Lh) q = rhs
    q = A \ q;
end


function P = choose_reg_params(eta_lambda, eta_alpha, N, taper_mode)
% CHOOSE_REG_PARAMS  Noise-aware regularization settings.
%   taper_mode: 'hann' (default), 'tsvd', or 'poly'

if nargin < 4, taper_mode = 'hann'; end

% use the worst of the two noise levels to be conservative
eta = max(eta_lambda, eta_alpha);
eta = max(1e-12, eta);                     % guard

% map noise -> (tau, beta, Neff fraction)
if     eta <= 1e-6
    tau = 0.40;  beta = 1e-4;    fNeff = 0.70;   % mild reg
elseif eta <= 1e-5
    tau = 0.30;  beta = 5e-4;    fNeff = 0.60;
elseif eta <= 1e-4
    tau = 0.20;  beta = 1.5e-3;  fNeff = 0.45;
elseif eta <= 1e-3
    tau = 0.15;  beta = 3e-3;    fNeff = 0.30;   % stronger reg
else
    tau = 0.12;  beta = 5e-3;    fNeff = 0.25;   % very noisy
end

Neff = max(5, min(N, round(fNeff*N)));

% build spectral weights w (N-by-1)
switch lower(taper_mode)
    case 'hann'   % smooth to Neff, then zero
        w = zeros(N,1);
        if Neff == 1
            w(1) = 1;
        else
            n = (0:Neff-1).';
            w(1:Neff) = 0.5*(1 + cos(pi*n/(Neff-1)));
        end
    case 'tsvd'   % hard cutoff
        w = ones(N,1); w(Neff+1:end) = 0;
    case 'poly'   % polynomial/Sobolev taper (milder than your original)
        n = (1:N).';
        n0 = max(10, round(0.5*Neff)); r = 1.25;    % gentler decay
        w = (1 + n/n0).^(-r);
        % softly zero beyond Neff to avoid ringing
        if Neff < N, w(Neff+1:end) = w(Neff)* ( (Neff+1:N)'/N ).^2; end
    otherwise
        error('Unknown taper_mode: %s', taper_mode);
end

P = struct('tau',tau,'beta',beta,'Neff',Neff,'w',w,'taper_mode',taper_mode);
end