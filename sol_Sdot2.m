function [S_dot, dS_dot] = sol_Sdot2(q_func, lambda, S, num_points, x)
% solve S_dot and S_dot' by using Runge-Kutta method (fourth order)
% input: 
% q_func: potential functions
% lambda: current eigenvalue
% S: from sol_SL
% num_points: number of discrete point

% output:
% S_dot: \dot{S}_j(x,lambda)
% dS_dot: \dot{S}_j'(x,lambda)

h = x/num_points;
x_vals = linspace(0,x,num_points+1);

S_dot = zeros(num_points+1,1);
dS_dot = zeros(num_points+1,1);

% initial conditions
S_dot(1) = 0; % \dot{S}_j(0,lambda) = 0
dS_dot(1) = 0; % \dot{S}_j'(0,lambda) = 0

% solve the equations by Runge-Kutta method

for n = 1:num_points

    x_n = x_vals(n);

    qn = q_func(x_n);
    qn_half = q_func(x_n + h/2);
    qn1 = q_func(x_n + h);

    Sn = S(n);
    Sn_half = ( S(n) + S(n+1) )/2;
    Sn1 = S(n+1);

    k1_1 = h*dS_dot(n);
    k1_2 = h*( qn*S_dot(n)-lambda*S_dot(n)-Sn );

    k2_1 = h*(dS_dot(n) + 0.5*k1_2 );
    k2_2 = h*( qn_half*(S_dot(n)+0.5*k1_1) - lambda*(S_dot(n)+0.5*k1_1) - Sn_half );

    k3_1 = h*(dS_dot(n)+0.5*k2_2);
    k3_2 = h*( qn_half*(S_dot(n)+0.5*k2_1) - lambda*(S_dot(n)+0.5*k2_1) - Sn_half );

    k4_1 = h*(dS_dot(n)+k3_2);
    k4_2 = h*( qn1*(S_dot(n)+k3_1) - lambda*(S_dot(n)+k3_1) - Sn1 );

    S_dot(n+1) = S_dot(n) + ( k1_1 +2*k2_1 + 2*k3_1 + k4_1 )/6;
    dS_dot(n+1) = dS_dot(n) + ( k1_2 + 2*k2_2 + 2*k3_2 + k4_2 )/6;

end
