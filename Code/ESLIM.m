function res = ESLIM( y, params )
% Implementation of ESLIM

M           = length( y );
if isfield(params, 'fs')
    fs          = params.fs;
    t           = (0:M - 1).'/fs;
end
if isfield(params, 'f_grid_Hz')
    f_grid_Hz   = params.f_grid_Hz;
else
    f_grid_Hz = 1:length(params.alpha_rad(:)); % just for the plot option, the name is misused
end
if isfield(params, 'alpha')
    alpha = params.alpha;
else
    alpha = 1; % SLIM default is alpha=1 as variance multiplicative
end
if isfield(params, 'pNorm')
    pNorm = params.pNorm;
else
    pNorm = 2; % SLIM default is L2 norm
end
if isfield(params, 'iterate_over_q_flag')
    iterate_over_q_flag = params.iterate_over_q_flag;
else
    iterate_over_q_flag = 0; % SLIM's default
end
kernel_type = params.kernel_type;
x_and_p_init_type = params.x_and_p_init_type;
eta_init_type = params.eta_init_type;
n_iter = params.n_iter;
save_variables_debug_mode = params.save_variables_for_debug_mode;

% Generate A
if isfield(params, 'A')
    A = params.A;
    Ah = params.Ah; % for a better runtime, do it once
    diagAhA = params.diagAhA;
else % default is FFT
    A           = exp( 1i*2*pi*t*f_grid_Hz );
    Ah = A';
    diagAhA = diag(Ah*A);
end

if isfield(params, 'q')
    q = params.q;
else
    q = 0; % take 0 as default value (the sparsest case)
end
% Initialize x and p
switch x_and_p_init_type
    case 'MF p 1st, x 2nd' % MF = Matched Filter
        p_init = abs(Ah*y ./ diagAhA).^2;
        x_init = p_init.^(1/(2-q));
    case 'MF x 1st, p 2nd'
        x_init = Ah*y ./ diagAhA;
        p_init      = abs( x_init ).^(2-q);
    case 'pinv'
        x_init = params.pinvA * y;
        p_init = abs(x_init).^(2-q);
    case 'FOCUSS' % assuming MU-MIMO application
        lambda_FOCUSS = params.MMSE.sigma^2;
        x_init_FOCUSS = (Ah * A + lambda_FOCUSS * eye(size(Ah, 1))) \ (Ah * y);
        num_FOCUSS_max_iters = 10;
        p_FOCUSS = 0.5;
        x_init = FOCUSS_based_GSM_detection(A, y, x_init_FOCUSS, num_FOCUSS_max_iters, p_FOCUSS, lambda_FOCUSS);   
        p_init = abs( x_init ).^(2-q);
    case 'Almost GT'
        x_init = zeros(size(A, 2), 1);
        true_freqs = params.true_freqs;
        true_amps = params.g;
        [~, closest_indices] = min(abs(f_grid_Hz - true_freqs), [], 2);
        noisy_closest_indices = closest_indices + randi([-2, 2], size(closest_indices));
        noisy_amps = true_amps + rand(size(true_amps)) * 0.1 - 0.05;
        x_init(closest_indices) = true_amps;
        p_init      = abs( x_init ).^(2-q);
    otherwise % same as 'MF_x_1st_p_2nd'
        x_init = Ah*y ./ diagAhA;
        p_init      = abs( x_init ).^(2-q);
end

%% cont.:
switch kernel_type
    case 'Log'
        kernel_val = @(x)(log(x));
        deriv_val = @(x)(1 / x);
        h_val = @(x)(x * log(x));
    case 'Reg'
        kernel_val = @(x)(x);
        deriv_val = @(x)(1);
        h_val = @(x)(x);
        alpha = 1; % we override any possible params for regular SLIM, because this is the one we compare to
        pNorm = 2; % same
        iterate_over_q_flag = 0; % same
    case 'Sqrt'
        kernel_val = @(x)(sqrt(x));
        deriv_val = @(x)(1 / 2 / sqrt(x));
        h_val = @(x)(2 * x);
    case 'Linear'
        C = 0.001;
        kernel_val = @(x)(C*x);
        deriv_val = @(x)(C);
        h_val = @(x)(x);
    case 'Special Exp.'
        d = 2;
        kernel_val = @(x)(exp(x ^ (1 - d) / (1 - d)));
        deriv_val = @(x)(kernel_val(x) / (x ^ d));
        h_val = @(x)(x .^ d);
    case 'CubeRoot'
        d = 1/3;
        kernel_val = @(x)(x ^ d);
        deriv_val = @(x)(kernel_val(x) * d / x);
        h_val = @(x)(x / d);
    case 'Sigmoid'
        a = 1;
        kernel_val = @(x)(exp(-(2 * (x - 2 * log((1 - exp(x))))) / a));
        deriv_val = @(x)(kernel_val(x) / (a * (exp(x) / (1 + exp(x))) - 1 / 2));
        h_val = @(x)(a * (exp(x) / (1 + exp(x))) - 1 / 2);
    case 'Rational'
        a = 2;
        kernel_val = @(x)(x .* (a * x + 1) .^ (1 / a - 1));
        deriv_val = @(x)((x + 1) .* (a * x + 1) .^ (1 / a - 2));
        h_val = @(x)((x .* (a * x + 1)) ./ (x + 1));
    otherwise % same as 'Reg'
        kernel_val = @(x)(x);
        deriv_val = @(x)(1);
        h_val = @(x)(x);
end

switch eta_init_type
    case 'Percentile & Exp. Dist.'
        eta_init = initial_noise_est(y);
    case 'Kernel(Variance Est.)' % for regular SLIM (k(x)=x) it's becoming just Variance Est.
        eta_init = kernel_val(sum(abs(y-A*x_init).^2)) / M / alpha;
    case 'MF-Like Initial Noise Est.'
        eta_init = initial_noise_est_MF_like(y, A);
    case 'Generalized Noise Floor Est.'
        eta_init = initial_noise_est_generalized_noise_floor_estimation(y, params);
    case 'Small Constant'
        SMALL_CONST = 1e-2;
        eta_init = SMALL_CONST;
    otherwise % same as 'Percentile & Exp. Dist.'
        eta_init = initial_noise_est(y);
end

%%
% Set init values
p           = p_init;
x           = x_init;
eta         = eta_init;
N = length(x);

if save_variables_debug_mode
    p_t_cell = cell(n_iter+1, 1); % plus 1 because of init.
    res_squared_t = zeros(n_iter+1, 1);
    eta_t = zeros(n_iter+1, 1);
    eta_divided_by_deriv_val_t = zeros(n_iter+1, 1);
    PAh_t_cell = cell(n_iter+1, 1);
    APAh_t_cell = cell(n_iter+1, 1);
    R_t_cell = cell(n_iter+1, 1);
    x_t_cell = cell(n_iter+1, 1);
    APAh_sorted_eigenvectors_t_cell = cell(n_iter+1, 1);
    APAh_sorted_eigenvalues_t_cell = cell(n_iter+1, 1);
    h_val_divided_by_alphaM_t = zeros(n_iter+1, 1);
    
    x_t_first_part_by_attached_doc_cell = cell(n_iter+1, 1);
    x_t_second_part_by_attached_doc_cell = cell(n_iter+1, 1);
    
    gq_x_t_eta_t_1st_element = zeros(n_iter+1, 1); % t = 0, ..., n_iter (first element for gq(x(0), eta(0)), last element for gq(x(n_iter), eta(n_iter)))
    gq_x_t_eta_t_2nd_element = zeros(n_iter+1, 1); % same
    gq_x_t_eta_t_3rd_element = zeros(n_iter+1, 1); % same
    gq_x_t_eta_t = zeros(n_iter + 1, 1); % same
    
    gq_x_tPlus1_eta_t_1st_element = zeros(n_iter, 1); % t = 0, ..., n_iter-1 (first element for gq(x(1), eta(0)), last element for gq(x(n_iter), eta(n_iter-1)))
    gq_x_tPlus1_eta_t_2nd_element = zeros(n_iter, 1); % same
    gq_x_tPlus1_eta_t_3rd_element = zeros(n_iter, 1); % same
    gq_x_tPlus1_eta_t = zeros(n_iter, 1); % same
    
    norm_diff_xt_divided_by_norm_xt = zeros(n_iter, 1); % t = 0, ..., n_iter-1 (first element for abs(x(1)-x(0))/abs(x(0)), last element for abs(x(n_iter)-x(n_iter-1))/abs(x(n_iter-1)))
    
end

for k = 1 : n_iter
    %% current iteration, before update
    % Define R
    residual_vec = y-A*x;
    total_residual_val = norm(residual_vec, pNorm);
    res_squared = total_residual_val ^ 2;
    
    % faster way to calculate PAh:
    p_repmat = repmat(p, 1, size(Ah, 2));
    PAh = p_repmat.*Ah;
    
    sqrtP_repmat = repmat(sqrt(p), 1, size(Ah, 2));
    sqrtPAh = sqrtP_repmat .* Ah;
    APAh = sqrtPAh'*sqrtPAh;
    
    if pNorm ~= 2
        res_to_the_2_minus_pNorm_power = total_residual_val ^ (2 - pNorm);
        sqrtD_diag_vec = abs(residual_vec) .^ ((pNorm-2)/2);
        sqrtD_repmat_Nrows = repmat(sqrtD_diag_vec.', size(Ah, 1), 1);
        sqrtD_repmat_Mrows = repmat(sqrtD_diag_vec.', size(Ah, 2), 1);
        sqrtD_repmat_Mcols = sqrtD_repmat_Mrows.';
        sqrtDy = sqrtD_diag_vec .* y;
        PAh_times_sqrtD = PAh .* sqrtD_repmat_Nrows;
        APAh_times_sqrtD = APAh .* sqrtD_repmat_Mrows;
        sqrtD_times_APAh_times_sqrtD = sqrtD_repmat_Mcols .* APAh_times_sqrtD;
        R = sqrtD_times_APAh_times_sqrtD + eta * eye(M) / deriv_val(res_squared) / res_to_the_2_minus_pNorm_power;
    else
        if k == 1
            h_val_divided_by_alphaM = eta / deriv_val(res_squared); % misuse of the name for the 1st iteration, to make debug process easier
            R = APAh + h_val_divided_by_alphaM * eye(M);
        else
            h_val_divided_by_alphaM = h_val(res_squared) / alpha / M;
            R = APAh + h_val_divided_by_alphaM * eye(M);
        end
    end
    
    %% Save gq(x(t), eta(t)) for debug
    if save_variables_debug_mode
        p_t_cell{k} = p;
        res_squared_t(k) = res_squared;
        eta_t(k) = eta;
        eta_divided_by_deriv_val_t(k) = eta / deriv_val(res_squared);
        PAh_t_cell{k} = PAh;
        APAh_t_cell{k} = APAh;
        R_t_cell{k} = R;
        x_t_cell{k} = x;
        [eig_vecs_t_mat, eig_vals_t_mat] = eig(APAh);
        eig_vals_t = diag(eig_vals_t_mat);
        [APAh_sorted_eigenvalues_t_cell{k}, sortedIdxs] = sort(eig_vals_t);
        sorted_eig_vals_mat_by_eig_vals = eig_vals_t_mat(:, sortedIdxs);
        sorted_eig_vecs_by_eig_vals = eig_vecs_t_mat(:, sortedIdxs);
        APAh_sorted_eigenvectors_t_cell{k} = sorted_eig_vecs_by_eig_vals;
        if pNorm == 2
            h_val_divided_by_alphaM_t(k) = h_val_divided_by_alphaM;
            x_t_first_part_by_attached_doc_cell{k} = PAh * y / h_val_divided_by_alphaM;
            dominant_eig_vals_idxs = APAh_sorted_eigenvalues_t_cell{k} > h_val_divided_by_alphaM;
            x_t_second_part_by_attached_doc_cell{k} = PAh * sorted_eig_vecs_by_eig_vals(:, dominant_eig_vals_idxs) ...
                * inv(sorted_eig_vals_mat_by_eig_vals(dominant_eig_vals_idxs, dominant_eig_vals_idxs)) ...
                * sorted_eig_vecs_by_eig_vals(:, dominant_eig_vals_idxs)' * y; %#ok<MINV>
        end
        gq_x_t_eta_t_1st_element(k) = alpha * M * log(eta);
        gq_x_t_eta_t_2nd_element(k) = kernel_val(res_squared) / eta;
        if q == 0
            gq_x_t_eta_t_3rd_element(k) = 2 * sum(log(abs(x)));
        else
            gq_x_t_eta_t_3rd_element(k) = (2/q) * (sum(abs(x).^q - 1));
        end
        gq_x_t_eta_t(k) = gq_x_t_eta_t_1st_element(k) ...
            + gq_x_t_eta_t_2nd_element(k) + gq_x_t_eta_t_3rd_element(k);
        
        if pNorm == 2
            if params.plot_convergence_process
                figure;
                subplot(2, 1, 1);
                plot(f_grid_Hz, p);
                grid minor;
                xlabel('f [Hz]'); ylabel('|x|^{2-q}');
                title({sprintf('Kernel Type: %s, x and p init type = %s,', kernel_type, x_and_p_init_type), ...
                    sprintf('eta init type = %s, pNorm = %d, q = %d,', eta_init_type, pNorm, q), ...
                    sprintf('Iteration Number: %d, Eta(t) = %.3g, ||y-Ax(t)||_2 = %.3g', k-1, eta, total_residual_val)});
                subplot(2, 1, 2);
                stem(1 : M, APAh_sorted_eigenvalues_t_cell{k});
                grid minor;
                hold on;
                plot(1 : M, h_val_divided_by_alphaM_t(k) * ones(1, M), '--');
                legend('Eigs', 'h(squared res) / (\alpha * M)');
                xlabel('Eigenvalue Index');
                ylabel('Eigenvalue');
                title(sprintf('Min Eig(APA^{H}) = %.3g, Max Eig(APA^{H}) = %.3g, h(squared res) / (alpha * M) = %.3g', ...
                    min(APAh_sorted_eigenvalues_t_cell{k}), max(APAh_sorted_eigenvalues_t_cell{k}), h_val_divided_by_alphaM_t(k)));
                pause(5);
                close;
            end
        end
    end
    
    %% update x, p and eta before next iteration
    if rcond(R) < 1e-15 || isnan(rcond(R))
        break;
    end
    xt = x;
    if pNorm == 2
        % Solve system of equations (faster than inv)
        x = PAh * (R \ y);
    else
        x = PAh_times_sqrtD * (R \ sqrtDy);
    end
    if save_variables_debug_mode
        norm_diff_xt_divided_by_norm_xt(k) = norm(x-xt, 2) / norm(xt);
    end
    %% Preparations for re-estimating eta
    residual_vec = y-A*x;
    total_residual_val = norm(residual_vec, pNorm);
    res_squared = total_residual_val ^ 2;
    
    %% Save gq(x(t+1), eta(t)) for debug
    if save_variables_debug_mode
        gq_x_tPlus1_eta_t_1st_element(k) = gq_x_t_eta_t_1st_element(k); % eta is still eta(t)
        gq_x_tPlus1_eta_t_2nd_element(k) = kernel_val(res_squared) / eta;
        if q == 0
            gq_x_tPlus1_eta_t_3rd_element(k) = 2 * sum(log(abs(x)));
        else
            gq_x_tPlus1_eta_t_3rd_element(k) = (2/q) * (sum(abs(x).^q - 1));
        end
        gq_x_tPlus1_eta_t(k) = gq_x_tPlus1_eta_t_1st_element(k) ...
            + gq_x_tPlus1_eta_t_2nd_element(k) + gq_x_tPlus1_eta_t_3rd_element(k);
    end
    
    %% Re-estimate eta
    eta = kernel_val(res_squared) / M / alpha;
    
    %% Iterate over q if desired
    if iterate_over_q_flag
        qt = q;
        next_q = (sum(abs(x).^qt) - N) / (sum(abs(x).^qt .* log(abs(x))));
        if next_q >= 0 && next_q <= 1
            q = next_q;
        else
            LHS = 2*sum(log(abs(x)));
            RHS = 2*sum(abs(x)) - 2*N;
            if LHS <= RHS
                q = 0;
            else
                q = 1;
            end
        end
    end
    % Power
    p       = abs( x ).^( 2 - q );
    
    if params.plot_on && k == n_iter
        figure;
        hold off;
        stem( f_grid_Hz, p_init, 'b' );
        hold on;
        stem( f_grid_Hz, p, 'r', 'LineWidth', 2 );
        if isfield( params, 'true_freqs' )
            true_freqs   = params.true_freqs;
            n_sins       = length( true_freqs );
            g            = params.g;
            for sin_idx = 1:n_sins
                stem( true_freqs(sin_idx), abs( g(sin_idx) )^2, 'dm', 'LineWidth', 2 );
            end
            legend('FFT','SLIM','true');
            title(['Kernel SLIM, ', kernel_type]);
        end
    end
    
    if norm(x-xt, 2) / norm(xt) < 1e-10
        break;
    end
    
end

%% Last iteration updates and plots
if save_variables_debug_mode % Rewrite this section later if needed
    residual_vec = y-A*x;
    total_residual_val = norm(residual_vec, pNorm);
    res_squared = total_residual_val ^ 2;
    
    % faster way to calculate PAh:
    p_repmat = repmat(p, 1, size(Ah, 2));
    PAh = p_repmat.*Ah;
    
    sqrtP_repmat = repmat(sqrt(p), 1, size(Ah, 2));
    sqrtPAh = sqrtP_repmat .* Ah;
    APAh = sqrtPAh'*sqrtPAh;
    
    if pNorm ~= 2
        res_to_the_2_minus_pNorm_power = total_residual_val ^ (2 - pNorm);
        sqrtD_diag_vec = abs(residual_vec) .^ ((pNorm-2)/2);
        sqrtD_repmat_Nrows = repmat(sqrtD_diag_vec.', size(Ah, 1), 1);
        sqrtD_repmat_Mrows = repmat(sqrtD_diag_vec.', size(Ah, 2), 1);
        sqrtD_repmat_Mcols = sqrtD_repmat_Mrows.';
        sqrtDy = sqrtD_diag_vec .* y;
        PAh_times_sqrtD = PAh .* sqrtD_repmat_Nrows;
        APAh_times_sqrtD = APAh .* sqrtD_repmat_Mrows;
        sqrtD_times_APAh_times_sqrtD = sqrtD_repmat_Mcols .* APAh_times_sqrtD;
        R = sqrtD_times_APAh_times_sqrtD + eta * eye(M) / deriv_val(res_squared) / res_to_the_2_minus_pNorm_power;
    else
        R = APAh + eta * eye(M) / deriv_val(res_squared);
    end
    
    k = n_iter + 1;
    p_t_cell{k} = p;
    res_squared_t(k) = res_squared;
    eta_t(k) = eta;
    eta_divided_by_deriv_val_t(k) = eta / deriv_val(res_squared);
    PAh_t_cell{k} = PAh;
    APAh_t_cell{k} = APAh;
    R_t_cell{k} = R;
    x_t_cell{k} = x;
    APAh_sorted_eigenvalues_t_cell{k} = eig(APAh);
    h_val_divided_by_alphaM_t(k) = h_val(res_squared) / alpha / M;
    
    gq_x_t_eta_t_1st_element(k) = alpha * M * log(eta);
    gq_x_t_eta_t_2nd_element(k) = kernel_val(res_squared) / eta;
    if q == 0
        gq_x_t_eta_t_3rd_element(k) = 2 * sum(log(abs(x)));
    else
        gq_x_t_eta_t_3rd_element(k) = (2/q) * (sum(abs(x).^q - 1));
    end
    gq_x_t_eta_t(k) = gq_x_t_eta_t_1st_element(k) ...
        + gq_x_t_eta_t_2nd_element(k) + gq_x_t_eta_t_3rd_element(k);
    
    %% plots
    if params.debug_plot_flag
        
        MIN_YLIM_VALUE_PCT = 0.999;
        MAX_YLIM_VALUE_PCT = 1.001;
        
        ylim_min_value_func_handle = @(x)((MIN_YLIM_VALUE_PCT * (sign(min(x)) + 1) / 2 ...
            + MAX_YLIM_VALUE_PCT * (1 - sign(min(x))) / 2) * min(x));
        ylim_max_value_func_handle = @(x)((MAX_YLIM_VALUE_PCT * (sign(min(x)) + 1) / 2 ...
            + MIN_YLIM_VALUE_PCT * (1 - sign(min(x))) / 2) * max(x));
        
        figure;
        
        %% Plot cost function (gq(x(t), eta(t)) elements
        subplot(2, 2, 1);
        hold off;
        plot(0:n_iter, gq_x_t_eta_t_1st_element);
        hold on;
        plot(0:n_iter, gq_x_t_eta_t_2nd_element);
        plot(0:n_iter, gq_x_t_eta_t_3rd_element);
        plot(0:n_iter, gq_x_t_eta_t);
        legend('\alphaMlog\eta^{(t)}', 'Squared Residual^{(t)} / \eta^{(t)}', '-log(Prior_q(x^{(t)})', 'g_q(x^{(t)}, \eta^{(t)})');
        title('Cost Function Elements vs Iteration Number'); grid minor;
        xlabel('t');
        ylabel('Element Value');
        concat_cost_function_elements_except_from_init_guess = [gq_x_t_eta_t_1st_element(2:end); gq_x_t_eta_t_2nd_element(2:end); ...
            gq_x_t_eta_t_3rd_element(2:end); gq_x_t_eta_t(2:end)];
        ylim([ylim_min_value_func_handle(concat_cost_function_elements_except_from_init_guess), ...
            ylim_max_value_func_handle(concat_cost_function_elements_except_from_init_guess)]);
        
        %% Plot cost function elements differentials
        subplot(2, 2, 2);
        hold off;
        diff_1st_cost_function_element_t = diff(gq_x_t_eta_t_1st_element);
        plot(0:n_iter-1, diff_1st_cost_function_element_t);
        hold on;
        diff_2nd_cost_function_element_t = diff(gq_x_t_eta_t_2nd_element);
        plot(0:n_iter-1, diff_2nd_cost_function_element_t);
        diff_3rd_cost_function_element_t = diff(gq_x_t_eta_t_3rd_element);
        plot(0:n_iter-1, diff_3rd_cost_function_element_t);
        diff_cost_function_t = diff(gq_x_t_eta_t);
        plot(0:n_iter-1, diff_cost_function_t);
        legend('\alphaMlog\eta^{(t+1)} - \alphaMlog\eta^{(t)}', 'Squared Residual^{(t+1)} / \eta^{(t+1)} - Squared Residual^{(t)} / \eta^{(t)}', ...
            '-log(Prior_q(x^{(t+1)}) - (-log(Prior_q(x^{(t)}))', 'g_q(x^{(t+1)}, \eta^{(t+1)}) - g_q(x^{(t)}, \eta^{(t)})');
        title('Cost Function Elements Diffs vs Iteration Number'); grid minor;
        xlabel('t');
        ylabel('Element Diff Value');
        %% Highlight cases where diff > 0
        positive_diff_iters = find(diff_1st_cost_function_element_t > 0);
        if ~isempty(positive_diff_iters)
            plot(positive_diff_iters-1, diff_1st_cost_function_element_t(positive_diff_iters), 'k*');
        end
        positive_diff_iters = find(diff_2nd_cost_function_element_t > 0);
        if ~isempty(positive_diff_iters)
            plot(positive_diff_iters-1, diff_2nd_cost_function_element_t(positive_diff_iters), 'k*');
        end
        positive_diff_iters = find(diff_3rd_cost_function_element_t > 0);
        if ~isempty(positive_diff_iters)
            plot(positive_diff_iters-1, diff_3rd_cost_function_element_t(positive_diff_iters), 'k*');
        end
        positive_diff_iters = find(diff_cost_function_t > 0);
        if ~isempty(positive_diff_iters)
            plot(positive_diff_iters-1, diff_cost_function_t(positive_diff_iters), 'k*');
            fprintf([kernel_type, ' SLIM', ', q = ', num2str(q), ...
                ', x_and_p_init_type = ', x_and_p_init_type, ', eta_init_type = ', eta_init_type, ': Positive diff_cost_function_t exists!\n']);
        end
        concat_cost_function_elements_diffs_except_from_init_guess = [diff_1st_cost_function_element_t(2:end); diff_2nd_cost_function_element_t(2:end); ...
            diff_3rd_cost_function_element_t(2:end); diff_cost_function_t(2:end)];
        ylim([ylim_min_value_func_handle(concat_cost_function_elements_diffs_except_from_init_guess), ...
            ylim_max_value_func_handle(concat_cost_function_elements_diffs_except_from_init_guess)]);
        %% Plot Eta
        subplot(2, 2, 3);
        plot(0:n_iter, eta_t);
        title('\eta vs Iteration Number'); grid minor;
        xlabel('t');
        ylabel('\eta^{(t)}');
        ylim([ylim_min_value_func_handle(eta_t(2:end)), ...
            ylim_max_value_func_handle(eta_t(2:end))]);
        
        %% Plot squared residual
        subplot(2, 2, 4);
        plot(0:n_iter, res_squared_t);
        title('Squared Residual vs Iteration Number'); grid minor;
        xlabel('t');
        ylabel('Squared Residual^{(t)}');
        ylim([ylim_min_value_func_handle(res_squared_t(2:end)), ...
            ylim_max_value_func_handle(res_squared_t(2:end))]);
        
        suptitle({[kernel_type, ' SLIM', ', q = ', num2str(q)], ...
            ['x\_and\_p\_init\_type = ', x_and_p_init_type, ', eta\_init\_type = ', eta_init_type]});
        
        %% Plot cost function elements in separated plots
        figure;
        subplot(2, 2, 1);
        plot(0:n_iter, gq_x_t_eta_t_1st_element);
        xlabel('t'); ylabel('\alphaMlog\eta^{(t)}');
        title('1st Cost Func. Element vs Iteration Number'); grid minor;
        ylim([ylim_min_value_func_handle(gq_x_t_eta_t_1st_element(2:end)), ...
            ylim_max_value_func_handle(gq_x_t_eta_t_1st_element(2:end))]);
        
        subplot(2, 2, 2);
        plot(0:n_iter, gq_x_t_eta_t_2nd_element);
        xlabel('t'); ylabel('Squared Residual^{(t)} / \eta^{(t)}');
        title('2nd Cost Func. Element vs Iteration Number'); grid minor;
        ylim([ylim_min_value_func_handle(gq_x_t_eta_t_2nd_element(2:end)), ...
            ylim_max_value_func_handle(gq_x_t_eta_t_2nd_element(2:end))]);
        
        subplot(2, 2, 3);
        plot(0:n_iter, gq_x_t_eta_t_3rd_element);
        xlabel('t'); ylabel('-log(Prior_q(x^{(t)})');
        title('3rd Cost Func. Element vs Iteration Number'); grid minor;
        ylim([ylim_min_value_func_handle(gq_x_t_eta_t_3rd_element(2:end)), ...
            ylim_max_value_func_handle(gq_x_t_eta_t_3rd_element(2:end))]);
        
        subplot(2, 2, 4);
        plot(0:n_iter, gq_x_t_eta_t);
        xlabel('t'); ylabel('g_q(x^{(t)}, \eta^{(t)})');
        title('g_q(x^{(t)}, \eta^{(t)}) vs Iteration Number'); grid minor;
        ylim([ylim_min_value_func_handle(gq_x_t_eta_t(2:end)), ...
            ylim_max_value_func_handle(gq_x_t_eta_t(2:end))]);
        
        suptitle({[kernel_type, ' SLIM', ', q = ', num2str(q)], ...
            ['x\_and\_p\_init\_type = ', x_and_p_init_type, ', eta\_init\_type = ', eta_init_type]});
        
        %% gq(x(t+1), eta(t)) related plots
        figure;
        subplot(2, 2, 1);
        hold off;
        plot(0:n_iter-1, gq_x_tPlus1_eta_t_1st_element);
        hold on;
        plot(0:n_iter-1, gq_x_tPlus1_eta_t_2nd_element);
        plot(0:n_iter-1, gq_x_tPlus1_eta_t_3rd_element);
        plot(0:n_iter-1, gq_x_tPlus1_eta_t);
        legend('\alphaMlog\eta^{(t)}', 'Squared Residual^{(t+1)} / \eta^{(t)}', '-log(Prior_q(x^{(t+1)})', 'g_q(x^{(t+1)}, \eta^{(t)})');
        title('Cost Function Elements vs Iteration Number'); grid minor;
        xlabel('t');
        ylabel('Element Value');
        concat_cost_function_elements_except_from_init_guess = [gq_x_tPlus1_eta_t_1st_element(2:end); gq_x_tPlus1_eta_t_2nd_element(2:end); ...
            gq_x_tPlus1_eta_t_3rd_element(2:end); gq_x_tPlus1_eta_t(2:end)];
        ylim([ylim_min_value_func_handle(concat_cost_function_elements_except_from_init_guess), ...
            ylim_max_value_func_handle(concat_cost_function_elements_except_from_init_guess)]);
        
        %% Plot cost function elements differentials
        subplot(2, 2, 2);
        hold off;
        diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t_1st_element = gq_x_tPlus1_eta_t_1st_element - gq_x_t_eta_t_1st_element(1:end-1); % same value, no need to plot
        plot(0:n_iter-1, diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t_1st_element);
        hold on;
        diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t_2nd_element = gq_x_tPlus1_eta_t_2nd_element - gq_x_t_eta_t_2nd_element(1:end-1);
        plot(0:n_iter-1, diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t_2nd_element);
        diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t_3rd_element = gq_x_tPlus1_eta_t_3rd_element - gq_x_t_eta_t_3rd_element(1:end-1);
        plot(0:n_iter-1, diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t_3rd_element); % same as the next iteration plot for g(x(t), eta(t))
        diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t = gq_x_tPlus1_eta_t - gq_x_t_eta_t(1:end-1);
        plot(0:n_iter-1, diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t);
        legend('No Change in \alphaMlog\eta^{(t)}', 'Squared Residual^{(t+1)} / \eta^{(t)} - Squared Residual^{(t)} / \eta^{(t)}', ...
            '-log(Prior_q(x^{(t+1)}) - (-log(Prior_q(x^{(t)}))', 'g_q(x^{(t+1)}, \eta^{(t)}) - g_q(x^{(t)}, \eta^{(t)})');
        title('Cost Function Elements Diffs vs Iteration Number'); grid minor;
        xlabel('t');
        ylabel('Element Diff Value');
        %% Highlight cases where diff > 0
        positive_diff_iters = find(diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t_1st_element > 0);
        if ~isempty(positive_diff_iters)
            plot(positive_diff_iters-1, diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t_1st_element(positive_diff_iters), 'k*');
        end
        positive_diff_iters = find(diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t_2nd_element > 0);
        if ~isempty(positive_diff_iters)
            plot(positive_diff_iters-1, diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t_2nd_element(positive_diff_iters), 'k*');
        end
        positive_diff_iters = find(diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t_3rd_element > 0);
        if ~isempty(positive_diff_iters)
            plot(positive_diff_iters-1, diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t_3rd_element(positive_diff_iters), 'k*');
        end
        positive_diff_iters = find(diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t > 0);
        if ~isempty(positive_diff_iters)
            plot(positive_diff_iters-1, diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t(positive_diff_iters), 'k*');
            fprintf([kernel_type, ' SLIM', ', q = ', num2str(q), ...
                ', x_and_p_init_type = ', x_and_p_init_type, ', eta_init_type = ', eta_init_type, ': Positive diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t exists!\n']);
        end
        concat_cost_function_elements_diffs_except_from_init_guess = [diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t_1st_element; diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t_2nd_element; ...
            diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t_3rd_element; diff_gq_x_tPlus1_eta_t_and_gq_x_t_eta_t];
        ylim([ylim_min_value_func_handle(concat_cost_function_elements_diffs_except_from_init_guess), ...
            ylim_max_value_func_handle(concat_cost_function_elements_diffs_except_from_init_guess)]);
        
        subplot(2, 2, 3);
        hold off;
        diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t_1st_element = gq_x_t_eta_t_1st_element(2:end) - gq_x_tPlus1_eta_t_1st_element;
        plot(0:n_iter-1, diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t_1st_element);
        hold on;
        diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t_2nd_element = gq_x_t_eta_t_2nd_element(2:end) - gq_x_tPlus1_eta_t_2nd_element;
        plot(0:n_iter-1, diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t_2nd_element);
        diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t_3rd_element = gq_x_t_eta_t_3rd_element(2:end) - gq_x_tPlus1_eta_t_3rd_element;
        plot(0:n_iter-1, diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t_3rd_element);
        diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t = gq_x_t_eta_t(2:end) - gq_x_tPlus1_eta_t;
        plot(0:n_iter-1, diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t);
        legend('\alphaMlog\eta^{(t+1)} - \alphaMlog\eta^{(t)}', 'Squared Residual^{(t+1)} / \eta^{(t+1)} - Squared Residual^{(t+1)} / \eta^{(t)}', ...
            'No Change in -log(Prior_q(x^{(t+1)})', 'g_q(x^{(t+1)}, \eta^{(t+1)}) - g_q(x^{(t+1)}, \eta^{(t)})');
        title('Cost Function Elements Diffs vs Iteration Number'); grid minor;
        xlabel('t');
        ylabel('Element Diff Value');
        %% Highlight cases where diff > 0
        positive_diff_iters = find(diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t_1st_element > 0);
        if ~isempty(positive_diff_iters)
            plot(positive_diff_iters-1, diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t_1st_element(positive_diff_iters), 'k*');
        end
        positive_diff_iters = find(diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t_2nd_element > 0);
        if ~isempty(positive_diff_iters)
            plot(positive_diff_iters-1, diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t_2nd_element(positive_diff_iters), 'k*');
        end
        positive_diff_iters = find(diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t_3rd_element > 0);
        if ~isempty(positive_diff_iters)
            plot(positive_diff_iters-1, diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t_3rd_element(positive_diff_iters), 'k*');
        end
        positive_diff_iters = find(diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t > 0);
        if ~isempty(positive_diff_iters)
            plot(positive_diff_iters-1, diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t(positive_diff_iters), 'k*');
            fprintf([kernel_type, ' SLIM', ', q = ', num2str(q), ...
                ', x_and_p_init_type = ', x_and_p_init_type, ', eta_init_type = ', eta_init_type, ': Positive diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t exists!\n']);
        end
        concat_cost_function_elements_diffs_except_from_init_guess = [diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t_1st_element; diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t_2nd_element; ...
            diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t_3rd_element; diff_gq_x_tPlus1_eta_tPlus1_and_gq_x_tPlus1_eta_t];
        ylim([ylim_min_value_func_handle(concat_cost_function_elements_diffs_except_from_init_guess), ...
            ylim_max_value_func_handle(concat_cost_function_elements_diffs_except_from_init_guess)]);
        
        subplot(2, 2, 4);
        hold off;
        plot(0:n_iter-1, norm_diff_xt_divided_by_norm_xt);
        title('|x^{(t+1)}-x^{(t)}|/|x^{(t)}|'); grid minor;
        xlabel('t');
        ylabel('Normalized Diff(x)');
        
        suptitle({[kernel_type, ' SLIM', ', q = ', num2str(q)], ...
            ['x\_and\_p\_init\_type = ', x_and_p_init_type, ', eta\_init\_type = ', eta_init_type]});
        
        %% Signal update elements
        if 0
            figure;
            hold off;
            plot(0:n_iter, eta_divided_by_deriv_val_t);
            hold on;
            plot(0:n_iter, cellfun(@(x) max(max(abs(x))), APAh_t_cell));
            grid minor;
            legend('1st element - eta / k''(squared res)', '2nd element - max(abs(matrix))');
            title(['Signal Update Elements vs Iteration Number - ', kernel_type, ' SLIM']);
            xlabel('Iteration Number');
            ylabel('Element Value');
            
            %% Delta(signal) and delta(noise)
            delta_sig = zeros(n_iter, 1);
            delta_eta = zeros(n_iter, 1);
            for idx = 1:n_iter
                delta_sig(idx) = sum(abs(x_t_cell{idx+1} - x_t_cell{idx}));
                delta_eta(idx) = eta_t(idx+1) - eta_t(idx);
            end
            figure;
            hold off;
            plot(1:n_iter, delta_sig);
            grid minor;
            title(['Sum(abs(sig(iter\_idx+1)-sig(iter\_idx))) vs Iteration Index - ', kernel_type, ' SLIM']);
            xlabel('Iteration Index');
            ylabel('Sum(Delta(sig))');
            
            figure;
            hold off;
            plot(1:n_iter, delta_eta);
            grid minor;
            title(['eta(iter\_idx+1)-eta(iter\_idx) vs Iteration Index - ', kernel_type, ' SLIM']);
            xlabel('Iteration Index');
            ylabel('Delta(eta)');
        end
    end
end

%% Thresholding
lower_th_dB = params.truncate_thresholds.lower_th_dB;
upper_th_dB = params.truncate_thresholds.upper_th_dB;
x_dB = mag2db(x);
p_dB = pow2db(p);

x(x_dB < lower_th_dB | x_dB > upper_th_dB) = 0;
p(p_dB < lower_th_dB | p_dB > upper_th_dB) = 0;

%% Pack results
res.eta     = eta;
res.x       = x;
res.p       = p;
if exist('f_grid_Hz', 'var')
    res.f_grid_Hz = f_grid_Hz;
    [~, est_peak_freqs_idx] = findpeaks(res.p);
    res.peak_est_freqs = f_grid_Hz(est_peak_freqs_idx);
    nonzero_freq_th_dB = params.truncate_thresholds.nonzero_freq_th_dB;
    nonzero_freqs_idx = p_dB >= nonzero_freq_th_dB;
    res.nonzero_est_freqs = f_grid_Hz(nonzero_freqs_idx);
end
res.x_init  = x_init;
res.p_init  = p_init;
res.eta_init = eta_init;
if save_variables_debug_mode
    res.debug_variables.P_per_iter_cell_debug = p_t_cell;
    res.debug_variables.res_squared_per_iter_debug = res_squared_t;
    res.debug_variables.eta_per_iter_debug = eta_t;
    res.debug_variables.eta_divided_by_deriv_val_per_iter_debug = eta_divided_by_deriv_val_t;
    res.debug_variables.PAh_per_iter_cell_debug = PAh_t_cell;
    res.debug_variables.APAh_per_iter_cell_debug = APAh_t_cell;
    res.debug_variables.R_per_iter_cell_debug = R_t_cell;
    res.debug_variables.x_per_iter_cell_debug = x_t_cell;
end

end

%% initial_noise_est function
function eta = initial_noise_est( y )

Y           = fft( y ) / sqrt(length( y )); % possible: sqrt(length(y)) instead of length(y)
p           = abs( Y ).^2;
% We take median in order to avoid the signal
% Divide by log(2) in order to get unbiased estimation

% Take F percentile
F           = 0.5;
prt_power   = prctile( p, F*100 );
% Factor for Exponential_distribution
% See here: https://en.wikipedia.org/wiki/Exponential_distribution
% eta         = median( p ) / log(2);
eta         = prt_power / -log( 1 - F );

end

function eta = initial_noise_est_MF_like( y, A )

AAh = A * A';

x_by_MF = A' * y;
p           = abs( x_by_MF ).^2;

% Take F percentile
F           = 0.5;
prt_power   = prctile( p, F*100 );

x_by_MF_noise_part = x_by_MF(p < prt_power);
x_by_MF_noise_part_vecnorm = real(x_by_MF_noise_part' * x_by_MF_noise_part); % real is just for numeric errors

eta = x_by_MF_noise_part_vecnorm / trace(AAh);

end

function eta = initial_noise_est_generalized_noise_floor_estimation(y, params)

diagAhA = params.diagAhA;
Ah = params.Ah;
A = params.A;
absA_squared_sum_per_col = sum(abs(A).^2, 1).';

Ahy = Ah * y; % = AhAx + Ahn

zeta = Ahy ./ diagAhA;
p = abs(zeta).^2; % equivalent to p_i = var(zeta_i) because of one measurement only

% take F percentile
F = 0.5;
prctile_power = prctile(p, F * 100);

noisy_part_indices = p < prctile_power;
noisy_part_length = sum(noisy_part_indices);

delta_i_squared = abs(diagAhA(noisy_part_indices)).^2;
var_zeta_i = p(noisy_part_indices);
absA_squared_sum_per_col_in_relevant_indices = absA_squared_sum_per_col(noisy_part_indices);

eta = 1 / noisy_part_length * delta_i_squared.' * (var_zeta_i ./ absA_squared_sum_per_col_in_relevant_indices);

end
