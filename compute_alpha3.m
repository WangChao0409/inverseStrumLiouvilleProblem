function alpha = compute_alpha3(S, m, N, num_points, x, lambda_zero)
% by Wang Chao on 22 Oct 2025
% compute_alpha3 - Compute weight numbers alpha_{n,k} for a fixed eigenvalue index n
% Inputs:
%   S  - a structure with fields:
%        .Sj     : cell array of function handles Sj{j}(x) = S_j(x, lambda_n)
%        .Sj_der : cell array of function handles for derivatives of S_j
%        .l      : vector of l_j values (domain lengths)
%   m  - number of subintervals
%   N  - fixed eigenvalue index n
%
% Output:
%   alpha - vector of size m with alpha(k) = α_{n,k}

alpha = zeros(N, m);  % initialize output

for i=1:N
    for k=1:m
        % Step 1: Compute coefficients c_nj using formula (2)
        c_n = zeros(m,1);
        c_n(k) = 1;
        S_pi_k=S{i,k}(end);
        for j = 1:m
            if j ~=k
                S_pi_j=S{i,j}(end);
                c_n(j)=S_pi_k/S_pi_j;
            end
        end

        % Step 2: Compute squared norm ||y_n||^2 by formula (3)
        norm_y_sq = 0;
        for j = 1:m
            l_j = x(j);
            x_j = linspace(0,l_j,num_points+1);
            S_j = S{i,j};
            integrad = trapz(x_j,lambda_zero(i)*c_n(j)^2*S_j.^2);
            norm_y_sq = norm_y_sq + integrad;
        end

        % Step 3: Compute alpha_{n,k} using formula (4)
        alpha(i,k) = c_n(k) / norm_y_sq;
    end
end

