function [S, C, dS, dC] = sol_SL2_ode45(q_func, lambda, num_points, xmax)
    x_vals = linspace(0, xmax, num_points+1);

    % ===== Solve S(x): y(0)=0, y'(0)=1 =====
    ode_fun_s = @(x, y) [y(2); (q_func(x) - lambda) * y(1)];
    [~, ys] = ode45(ode_fun_s, x_vals, [0; 1]);

    % ===== Solve C(x): y(0)=1, y'(0)=0 =====
    ode_fun_c = @(x, y) [y(2); (q_func(x) - lambda) * y(1)];
    [~, yc] = ode45(ode_fun_c, x_vals, [1; 0]);

    % Output solution and derivatives
    S = ys(:,1);
    dS = ys(:,2);
    C = yc(:,1);
    dC = yc(:,2);
end