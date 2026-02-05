function lambda_zeros = grid_search(lambda_min, lambda_max, step_size, m, N, num_points, q_func, x)
    tolerance = 1e-10; % 二分法终止条件
    % max_iter = 10000;
    % 生成 lambda 值的网格
    lambda_values = lambda_min:step_size:lambda_max;

    % 初始化结果存储
    lambda_zeros = []; % 存储找到的零点

    % 执行网格搜索，找到符号变化的区域
    for i = 1:length(lambda_values)-1
        lambda1 = lambda_values(i);
        lambda2 = lambda_values(i+1);

        % 计算两个点的 Delta 值
        Delta1 = compute_Delta(lambda1, m, num_points, q_func, x);
        Delta2 = compute_Delta(lambda2, m, num_points, q_func, x);

        % 检查是否某个端点本身就是零点
        if abs(Delta1) < tolerance
            % 避免重复存储零点
            if isempty(lambda_zeros) || abs(lambda1 - lambda_zeros(end)) > tolerance
                lambda_zeros = [lambda_zeros, lambda1]; %#ok<AGROW>
            end

        elseif abs(Delta2) < tolerance
            if isempty(lambda_zeros) || abs(lambda2 - lambda_zeros(end)) > tolerance
                lambda_zeros = [lambda_zeros, lambda2]; %#ok<AGROW>
            end

        % 检查符号是否变化，表示区间内有零点
        elseif Delta1 * Delta2 < 0 
            % 使用二分法精确寻找零点
            % iter = 0;
            a = lambda1;
            b = lambda2;
            while abs(b - a) > tolerance 
                c = (a + b) / 2;
                Delta_c = compute_Delta(c, m, num_points, q_func, x);
                Delta_a = compute_Delta(a, m, num_points, q_func, x);
                % Delta_b = compute_Delta(b, m, num_points, q_func, x);
                if abs(Delta_c) < tolerance
                    % 找到零点，退出二分搜索
                    lambda_zeros = [lambda_zeros, c]; %#ok<AGROW>
                    break;
                elseif Delta_c * Delta_a < 0
                    b = c; % 零点在左区间
                else
                    a = c; % 零点在右区间
                end
                % iter=iter+1;
            end
            % lambda_zeros = [lambda_zeros, c];
        end

        % 检查是否找到足够多的零点
        if length(lambda_zeros) >= N
            break;
        end
    end
end
