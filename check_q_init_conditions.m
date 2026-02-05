function check_q_init_conditions(q_funcs, q_init_funcs, L)
    % 检查每条边是否满足 q_init(0) = q(0)，以及积分匹配

    fprintf('%-9s | %-12s | %-12s | %-12s | %-12s\n', ...
        'j', 'q(0)', 'q_init(0)', '∫q', '∫q_init');
    fprintf(repmat('-', 1, 60)); fprintf('\n');

    for j = 1:length(q_funcs)
        q = q_funcs{j};
        q_init = q_init_funcs{j};
        Lj = L(j);

        % q(0) vs q_init(0)
        q0 = q(0);
        q0_init = q_init(0);

        % numerical integrals
        % x = linspace(0, Lj, 1000);
        q_integral = integral(q, 0, Lj,'ArrayValued', true);
        q_init_integral = integral(q_init, 0, Lj,'ArrayValued', true);

        fprintf('%-5d | %-12.6f | %-12.6f | %-12.6f | %-12.6f\n', ...
            j, q0, q0_init, q_integral, q_init_integral);
    end
end
