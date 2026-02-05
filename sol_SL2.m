function [S, C, dS, dC] = sol_SL2(q_func, lambda, num_points, x)
% This functions solves the Strum-Liouville functions by fourth order Runge-Kutta method
% by Wang Chao 
% Mar 28 2025

h = x/num_points;
x_vals = linspace(0, x, num_points+1);

% initial for S and C
S = zeros(num_points+1,1);
C = zeros(num_points+1,1);
dS = zeros(num_points+1,1);
dC = zeros(num_points+1,1);

% initial conditions
S(1) = 0; dS(1) = 1; % for S_j(0)=0, S_j'(0)=1
C(1) = 1; dC(1) = 0; % for C_j(0)=1, C_j'(0)=0

% by Runge-Kutta method (fourth order)
for n = 1:num_points

    % update S and C
    x_n = x_vals(n);
    % q_n = q_func(x_n); 

    % for S
    k1_1_S = h*dS(n);
    k1_2_S = h*( q_func(x_n)*S(n) - lambda*S(n) );

    k2_1_S = h*( dS(n) + 0.5*k1_2_S );
    k2_2_S = h*( q_func(x_n+0.5*h)*(S(n)+0.5*k1_1_S) - lambda*(S(n)+0.5*k1_1_S) );

    k3_1_S = h*( dS(n) + 0.5*k2_2_S );
    k3_2_S = h*( q_func(x_n+0.5*h)*(S(n)+0.5*k2_1_S) - lambda*(S(n)+0.5*k2_1_S) );

    k4_1_S = h*( dS(n) + k3_2_S );
    k4_2_S = h*( q_func(x_n+h)*(S(n)+k3_1_S) - lambda*(S(n)+k3_1_S) );

    S(n+1) = S(n) + (1/6)*(k1_1_S + 2*k2_1_S + 2*k3_1_S + k4_1_S);
    dS(n+1) = dS(n) + (1/6)*(k1_2_S + 2*k2_2_S + 2*k3_2_S + k4_2_S);

    % for C
    k1_1_C = h*dC(n);
    k1_2_C = h*( q_func(x_n)*C(n) - lambda*C(n) );

    k2_1_C = h*( dC(n) + 0.5*k1_2_C );
    k2_2_C = h*( q_func(x_n+0.5*h)*(C(n)+0.5*k1_1_C) - lambda*(C(n)+0.5*k1_1_C) );

    k3_1_C = h*( dC(n) + 0.5*k2_2_C );
    k3_2_C = h*( q_func(x_n+0.5*h)*(C(n)+0.5*k2_1_C) - lambda*(C(n)+0.5*k2_1_C) );

    k4_1_C = h*( dC(n) + k3_2_C );
    k4_2_C = h*( q_func(x_n+h)*(C(n)+k3_1_C) - lambda*(C(n)+k3_1_C) );

    C(n+1) = C(n) + (1/6)*(k1_1_C + 2*k2_1_C + 2*k3_1_C + k4_1_C);
    dC(n+1) = dC(n) + (1/6)*(k1_2_C + 2*k2_2_C + 2*k3_2_C + k4_2_C);

end
