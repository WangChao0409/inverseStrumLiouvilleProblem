function alpha = compute_alpha1(S, C, dS, dC, S_dot, dS_dot, m, N)
% by Wang Chao on 23 Jun 2025

Delta_dot_val = zeros(N,1);
Delta_k_val = zeros(N,m);

S_pi = zeros(1,m);
dS_pi = zeros(1,m);
C_pi = zeros(1,m);
dC_pi = zeros(1,m);
S_dot_pi = zeros(1,m);
dS_dot_pi = zeros(1,m);

for i=1:N

    for j = 1:m
        S_pi(j) = S{i,j}(end);
        C_pi(j) = C{i,j}(end);
        dS_pi(j) = dS{i,j}(end);
        dC_pi(j) = dC{i,j}(end);
        S_dot_pi(j) = S_dot{i,j}(end);
        dS_dot_pi(j) = dS_dot{i,j}(end);
    end
    
% to compute Delta_dot_val = 0
    for j=1:m
        product_term_S = prod(S_pi([1:j-1, j+1:end]));
        Delta_dot_val(i) = Delta_dot_val(i) + dS_dot_pi(j)*product_term_S;
    end

    for k=1:m
        sum_term1=0;
        for j=1:m
            if j~=k
               product_term_inner = prod(S_pi([1:j-1,j+1:end]));
               sum_term1 = sum_term1+dS_pi(j)*product_term_inner;
            end
        end
        Delta_dot_val(i) = Delta_dot_val(i) + S_dot_pi(k)*sum_term1;
    end

% to compute the Delta_k_val
    for k=1:m
        product_term_S = prod(S_pi([1:k-1,k+1:end]));
        sum_term = 0;
        for j = 1:m
            if j~=k
                product_term_inner = prod(S_pi([1:j-1,j+1:end]));
                sum_term = sum_term + dS_pi(j)*product_term_inner;
            end
        end
        Delta_k_val(i,k) = dC_pi(k)*product_term_S + C_pi(k) * sum_term;
    end

end

%% 6. find the weight numbers alpha_{nk}
alpha = zeros(N,m);

for i = 1:N
    for k = 1:m
        alpha(i,k) = Delta_k_val(i,k)/Delta_dot_val(i);
    end
end
