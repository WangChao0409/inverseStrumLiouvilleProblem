function [lambda_zero, alpha] = SL_DirectProblem(q_funcs, N, num_points, x)
% This file solves the direct Strum-Liouville problem on the star-shaped graph.
% by Wang Chao
% Nov 8 2024

% -y''_j(x_j) + q_j(x_j)y_j(x_j) = \lambda y_j(x_j), x_j\in (0,\pi), j=1,...,m
% boundary condition: y_j(0) = 0, j=1,...,m
% matching conditions: y_1(\pi)=y_j(\pi), j=2,...,m, \sum_{j=1}^m y'_j(\pi)=0
% we give the potionals q_j, and solves the spectral data

% Input parameters:
% m: number of edge;
% q_functions: potential functions {q1(x), q2(x), q3(x),..., qm(x)};
% lambda_min, lambda_max: interval of the eigenvalues;
% num_points: number of discrete points on each edge;
% tolerance: tolerance for the error

%% initial 

m = numel(q_funcs);

% lambda = 0;

%% 1 solve the Strum-Liouville problem by Runge-Kutta method
% S = zeros(num_points+1,m);
% C = zeros(num_points+1,m);
% dS = zeros(num_points+1,m);
% dC = zeros(num_points+1,m);
% 
% for j=1:m
%     % for each edge ( each m )
%    [S(:,j), C(:,j), dS(:,j), dC(:,j)] = sol_SL(q_funcs{j}, lambda, num_points);
% end

%% 2. construction of Delta(lambda)
% see the function compute_Delta

%% 3. use the grid search method to find rho

% grid search
rho_min = 0.001; % lower bound
rho_max = 200; % upper bounder
step_size = 0.05; % grid step
% lambda_zero = grid_search(lambda_min,lambda_max, step_size, m, N, num_points, q_funcs, x);
rho_zero = grid_search_fzero(rho_min,rho_max, step_size, m, N, num_points, q_funcs, x);
lambda_zero = rho_zero.^2;


%% 4. solve S_dot and dS_dot
   S = cell(N,m);
   dS = cell(N,m);
   C = cell(N,m);
   dC = cell(N,m);
   S_dot = cell(N,m);
   dS_dot = cell(N,m);

for i=1:N

   for j = 1:m

       [S{i,j}, C{i,j}, dS{i,j}, dC{i,j}] = sol_SL2(q_funcs{j}, lambda_zero(i), num_points, x(j));
       % compute S_j(x,lambda) and S_j'(x,lambda)
       [S_dot{i,j}, dS_dot{i,j}] = sol_Sdot2(q_funcs{j}, lambda_zero(i), S{i,j}, num_points, x(j));

   end

end

%% 5. compute Dlta_dot_val and Delta_k_val

 % alpha = compute_alpha1(S, C, dS, dC, S_dot, dS_dot, m, N); 
 
 alpha = compute_alpha2(S, m, N, num_points, x);

 % alpha = compute_alpha3(S, m, N, num_points, x, lambda_zero);


 %% 


