function rho_zeros = grid_search_fzero(rho_min, rho_max, step_size, m, N, num_points, q_func, x)
    % 设置搜索参数
    rho_values = rho_min:step_size:rho_max;
    rho_zeros = [];
    tolerance = 1e-12;

    % 遍历 rho 网格区间
    for i = 1:length(rho_values)-1
        rho1 = rho_values(i);
        rho2 = rho_values(i+1);

        % 构造 Delta(rho) 函数句柄
        Delta = @(rho) compute_Delta(rho, m, num_points, q_func, x);

        Delta1 = Delta(rho1);
        Delta2 = Delta(rho2);

        if abs(Delta1) < tolerance
            if isempty(rho_zeros) || abs(rho1 - rho_zeros(end)) > tolerance
                rho_zeros = [rho_zeros, rho1]; %#ok<AGROW>
            end
        elseif abs(Delta2) < tolerance
            if isempty(rho_zeros) || abs(rho2 - rho_zeros(end)) > tolerance
                rho_zeros = [rho_zeros, rho2]; %#ok<AGROW>
            end
        elseif Delta1 * Delta2 < 0
            % 在变号区间使用 fzero 求根
            lambda_root = fzero(Delta, [rho1, rho2]);
            if isempty(rho_zeros) || abs(lambda_root - rho_zeros(end)) > tolerance
                rho_zeros = [rho_zeros, lambda_root]; %#ok<AGROW>
            end
        end

        if length(rho_zeros) >= N
            break;
        end
    end
end
