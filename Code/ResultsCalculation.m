function [CPd, CPfa, EPd, EPfa, CEF, CBPfa, sum_diff_complex_amps, d_bias, a_bias, r_bias] = ResultsCalculation(res, ...
    params, freq_res, tol_bin_res, CPd, CPfa, EPd, EPfa, CEF, CBPfa, sum_diff_complex_amps, d_bias, a_bias, r_bias)

% if nargout == 8 then d_bias is actually freq_bias
% if nargout == 10 then Radar sim_type is called
global EST_FREQ_DETERMINATION_APPROACH; % 0 for simple thresholding in estimation's amplitude, 1 for using findpeaks (hence if there are neighboring freqs, the stronger amplitude wins)


sim_type = params.sim_type;

num_true_freqs = length(params.true_freqs);
true_complex_amplitudes = params.g;

if EST_FREQ_DETERMINATION_APPROACH == 0
    estimated_freqs = res.nonzero_est_freqs;
elseif EST_FREQ_DETERMINATION_APPROACH == 1
    estimated_freqs = res.peak_est_freqs;
end
complex_amplitudes_of_estimated_freqs = res.x(ismember(res.f_grid_Hz, estimated_freqs));

if strcmp(sim_type, 'Radar')
    permuted_alpha_rad = permute(params.alpha_rad, [3 2 1]);
    true_complex_amplitudes = permuted_alpha_rad(permuted_alpha_rad ~= 0); % override regular amplitudes if necessary
    true_complex_amplitudes = true_complex_amplitudes(:).';
    [est_d_dim, est_a_dim, est_r_dim] = ind2sub(size(permuted_alpha_rad), estimated_freqs);
end
threshold_freq_dist = tol_bin_res * freq_res;
for i=1:num_true_freqs
    curr_true_freq = params.true_freqs(i);
    curr_true_complex_amplitude = true_complex_amplitudes(i);
    if strcmp(sim_type, 'Radar')
        [curr_true_d_dim, curr_true_a_dim, curr_true_r_dim] = ind2sub(size(permuted_alpha_rad), curr_true_freq);
        dists = abs(est_r_dim - curr_true_r_dim) + abs(est_a_dim - curr_true_a_dim) + abs(est_d_dim - curr_true_d_dim); % L1 dist
    else
        dists = abs(curr_true_freq - estimated_freqs);
    end
    min_freq_dist_to_estimated_freqs = min(dists);
    if min_freq_dist_to_estimated_freqs <= threshold_freq_dist
        CPd = CPd + 1;
        min_idx = find(dists == min_freq_dist_to_estimated_freqs, 1);
        sum_diff_complex_amps = sum_diff_complex_amps + complex_amplitudes_of_estimated_freqs(min_idx) - curr_true_complex_amplitude;
        if strcmp(sim_type, 'Radar')
            CEF = CEF + abs(curr_true_r_dim - est_r_dim(min_idx)) + abs(curr_true_a_dim - est_a_dim(min_idx)) + abs(curr_true_d_dim - est_d_dim(min_idx));
            if nargout == 10
                r_bias = r_bias + est_r_dim(min_idx) - curr_true_r_dim;
                a_bias = a_bias + est_a_dim(min_idx) - curr_true_a_dim;
                d_bias = d_bias + est_d_dim(min_idx) - curr_true_d_dim;
            end
            estimated_freqs(min_idx) = [];
            est_d_dim(min_idx) = [];
            est_a_dim(min_idx) = [];
            est_r_dim(min_idx) = [];
        else
            CEF = CEF + abs(curr_true_freq - estimated_freqs(min_idx));
            if nargout == 8
                d_bias = d_bias + estimated_freqs(min_idx) - curr_true_freq;
            end
            estimated_freqs(min_idx) = [];
        end
        
    end
end

if ~isempty(estimated_freqs)
    CPfa = CPfa + length(estimated_freqs);
    CBPfa = CBPfa + 1;
end

end

