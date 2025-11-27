function res = OMP_ver2(A, b, k, params)

if isfield(params, 'f_grid_Hz')
    f_grid_Hz   = params.f_grid_Hz;
else
    f_grid_Hz = 1:length(params.alpha_rad(:)); % just for the plot option, the name is misused
end

if isfield(params.omp, 'stopping_condition_type')
    stopping_condition_type = params.omp.stopping_condition_type;
else % default
    stopping_condition_type = 'By L0-norm';
end

if isfield(params.omp, 'stopping_condition_residual')
    stopping_condition_residual = params.omp.stopping_condition_residual;
else % default
    stopping_condition_residual = 1e-6;
end

M = size(A, 1);
N = size(A, 2);
r = b;
chosen_indices = [];

for iter_idx = 1 : N
    [~, max_idx] = max(abs(A' * r));
    chosen_indices = [chosen_indices; max_idx];
    A_chosen_indices = A(:, chosen_indices);
    P = A_chosen_indices * inv(A_chosen_indices' * A_chosen_indices) * A_chosen_indices';
    r = b - P * b;
    if strcmp(stopping_condition_type, 'By L0-norm') % stopping after k iterations (because x's l0-norm is known)
        if iter_idx == k
            break;
        end
    elseif strcmp(stopping_condition_type, 'By Residual') % stopping only if the residual is small enough
        if sqrt(sum(abs(r).^2)) < stopping_condition_residual
            break;
        end
    end
end

x = zeros(N, 1);
x(chosen_indices) = A_chosen_indices \ b;
res.x = x;
res.p = abs(res.x).^2;
res.r = r;

p_dB = pow2db(res.p);

res.f_grid_Hz = f_grid_Hz;
[~, est_peak_freqs_idx] = findpeaks(res.p);
res.peak_est_freqs = f_grid_Hz(est_peak_freqs_idx);
nonzero_freq_th_dB = params.truncate_thresholds.nonzero_freq_th_dB;
nonzero_freqs_idx = p_dB >= nonzero_freq_th_dB;
res.nonzero_est_freqs = f_grid_Hz(nonzero_freqs_idx);

end % end of main function

