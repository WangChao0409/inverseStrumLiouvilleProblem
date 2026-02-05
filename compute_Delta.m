function Delta_val = compute_Delta(rho, m, num_points, q_func, x)
% compute_Delta 
% input: 
% lambda: parameter of the eigenvalue
% return: Delta_val

S_pi = zeros(1,m);
dS_pi = zeros(1,m);

S = zeros(num_points+1,m);
C = zeros(num_points+1,m);
dS = zeros(num_points+1,m);
dC = zeros(num_points+1,m);

for j = 1:m

    [S(:,j), C(:,j), dS(:,j), dC(:,j)] = sol_SL2(q_func{j},rho^2, num_points, x(j));
    S_pi(j) = S(end,j); % value of S_j(pi,lambda)
    dS_pi(j) = dS(end,j);  % value of S_j'(pi,lambda)

end

Delta_val = 0; % initial for Delta_val

for j = 1:m

    % compute Pi_(r\neq j)S_r(Pi,lambda)
    product_term = 1;
    for r=1:m

        if r~=j
            product_term = product_term*S_pi(r);
        end

    end

    % compute the current term and add to Delta_val
    Delta_val = Delta_val + dS_pi(j)*product_term;

end