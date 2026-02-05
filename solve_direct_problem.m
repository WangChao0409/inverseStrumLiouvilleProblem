% DIRECT PROBLEM: Compute spectral data {lambda_n, alpha_nk} from given potentials q_j on star graph

function [lambda, alpha] = solve_direct_problem(q_funcs, L, N)
    % INPUTS:
    % q_funcs: cell array of function handles for q_j(x)
    % L: vector of edge lengths L_j
    % N: number of eigenvalues to compute

    m = length(q_funcs);
    lambda_search = linspace(1, (N+5)^2, 1000); % rough range for zeros
    
    %% Step 1: Solve initial problems to get S_j(x,lambda) and C_j(x,lambda)
    x_eval = pi; % we compute at x = pi (or rescaled depending on L_j)
    S = cell(m,1); S_der = cell(m,1);
    C = cell(m,1); C_der = cell(m,1);

    for j = 1:m
        q = q_funcs{j};
        L_j = L(j);
        for i = 1:length(lambda_search)
            lam = lambda_search(i);
            % Solve using Runge-Kutta: [y1, y2] for S and C
            [~, yS] = ode45(@(x,y) schrodinger_rhs(x,y,q,lam), [0 L_j], [0;1]);
            [~, yC] = ode45(@(x,y) schrodinger_rhs(x,y,q,lam), [0 L_j], [1;0]);
            S{j}(i,:) = yS(end,:);
            C{j}(i,:) = yC(end,:);
        end
    end

    %% Step 2: Construct characteristic function Delta(lambda)
    Delta = zeros(size(lambda_search));
    for i = 1:length(lambda_search)
        prodS = 1;
        for j = 1:m
            prodS = prodS * S{j}(i,1);
        end
        sum_terms = 0;
        for j = 1:m
            Sjp = S{j}(i,2);
            prod_rest = prodS / S{j}(i,1);
            sum_terms = sum_terms + Sjp * prod_rest;
        end
        Delta(i) = sum_terms;
    end

    %% Step 3: Find eigenvalues as zeros of Delta(lambda)
    lambda = find_zeros(lambda_search, Delta, N);

    %% Step 4: Solve Sj(x, lambda_n) and derivatives again for each eigenvalue
    S_eval = zeros(m, N);
    Sp_eval = zeros(m, N);
    dotS_eval = zeros(m, N); % derivative w.r.t lambda

    for n = 1:N
        lam = lambda(n);
        for j = 1:m
            q = q_funcs{j};
            L_j = L(j);
            [~, y] = ode45(@(x,y) schrodinger_rhs(x,y,q,lam), [0 L_j], [0;1]);
            S_eval(j,n) = y(end,1);
            Sp_eval(j,n) = y(end,2);
            
            % Derivative w.r.t lambda using variation of parameters (or central difference)
            h = 1e-5;
            [~, y1] = ode45(@(x,y) schrodinger_rhs(x,y,q,lam-h), [0 L_j], [0;1]);
            [~, y2] = ode45(@(x,y) schrodinger_rhs(x,y,q,lam+h), [0 L_j], [0;1]);
            dotS_eval(j,n) = (y2(end,1)-y1(end,1))/(2*h);
        end
    end

    %% Step 5: Compute Delta_k and Delta' at lambda_n
    alpha = zeros(N, m);
    for k = 1:m
        for n = 1:N
            Sk_all = S_eval(:,n);
            Skp_all = Sp_eval(:,n);

            prod_all = prod(Sk_all);
            Delta_prime = 0;
            for j = 1:m
                prod_rest = prod_all / Sk_all(j);
                Delta_prime = Delta_prime + dotS_eval(j,n) * prod_rest;
            end

            % Delta_k
            Ck_prime = 1; Ck = 0; % approximation, adjust if you implement C_j(x, lambda)
            prod_no_k = prod(Sk_all([1:k-1 k+1:end]));
            sum_Sp = sum(Skp_all([1:k-1 k+1:end]) .* prod(Sk_all([1:k-1 k+1:end]))); % approx
            Delta_k = Ck_prime * prod_no_k + Ck * sum_Sp;

            alpha(n,k) = Delta_k / Delta_prime;
        end
    end
end

function dy = schrodinger_rhs(x, y, q, lambda)
    dy = zeros(2,1);
    dy(1) = y(2);
    dy(2) = (q(x) - lambda)*y(1);
end

function lambda = find_zeros(x, y, N)
    lambda = [];
    for i = 2:length(x)
        if y(i-1)*y(i) < 0
            root = fzero(@(z) interp1(x,y,z), [x(i-1), x(i)]);
            lambda = [lambda; root];
        end
        if length(lambda) >= N
            break;
        end
    end
end
