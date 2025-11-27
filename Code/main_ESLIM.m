% Main ESLIM Tests Script
clc; clearvars; close all;
rng(555);
% The full set of simulation types: 'sine_sum', 'Radar', 'MU_MIMO', 'exp_decay_sine_sum'.
% For ESLIM's submitted paper, the attached code contains only the Radar application.
sim_type = 'Radar';

SINGLE_SNR_OR_SNR_SWEEP = 0; % 0 for single SNR, 1 for SNR sweep. For MU-MIMO this is always the sweep at the moment
if SINGLE_SNR_OR_SNR_SWEEP
    SNRs_dB_to_sweep = -3 : 3 : 30; % MU-MIMO wide runs
    num_SNRs_to_sweep = length(SNRs_dB_to_sweep);
else
    SNRs_dB_to_sweep = 20; % set single SNR
    num_SNRs_to_sweep = 1;
end
num_checks_per_comb = 1; % change to a bigger number for SNR sweep. 

plot_last_run_comparison_flag = true;
plot_approach_of_last_run_comparison = 1;
% plot_approach_of_last_run_comparison options:
% 0 for the following plot manner: subplots where the first subplot is ESLIM + initial est. + GT and the other subplots are comparable_algorithms + GT
% 1 for the following plot manner (recommended): different figures with the same units and zooms, where each figure is ESLIM+some comparable_algorithm+GT on the same graph.
%   The 1st figure includes the initial guess with ESLIM, to show the potential in SR algorithms

plot_performance_vs_SNR_flag = false;

params.sim_type = sim_type;
params.iterate_over_q_flag = 0;
COSAMP_K_MULTIPLICATIVE_FACTOR = 2;
OMP_K_MULTIPLICATIVE_FACTOR = COSAMP_K_MULTIPLICATIVE_FACTOR;

if strcmp(sim_type, 'Radar')
    fs = 1; % abuse of notation, just to keep in backward compatible
    bin_Hz = 1;
    freq_res = 1;
    L = 1;
    tol_bin_res = 1.5;
else
    fprintf('This script supports only the Radar type of application.\n');
end
doppler_idx_for_angle_range_image = 7; % -1 to not plot
angle_idx_for_range_doppler_image = 34; % -1 to not plot
range_idx_for_angle_doppler_image = -1; % -1 to not plot

q_values_to_check = 0; % use this option for the radar example from the paper
num_q_values_to_check = length(q_values_to_check);

pNorm_values_to_check = 2;
num_pNorm_values_to_check = length(pNorm_values_to_check);

kernels_to_check = {'Sqrt'}; % The recommended kernel for the Radar application
% kernels_to_check = {'Reg', 'Sqrt'}; % For FFT ESLIM's to other SR algorithms comparisons
% kernels_to_check = {'Sqrt', 'CubeRoot'}; % For ESLIM's versions comparisons
num_kernels_to_check = numel(kernels_to_check);

x_and_p_init_types_to_check = {'MF x 1st, p 2nd'}; % The recommended init for the Radar application
% x_and_p_init_types_to_check = {'MF x 1st, p 2nd', 'MF p 1st, x 2nd', 'pinv'};
% x_and_p_init_types_to_check = {'MF x 1st, p 2nd', 'MF p 1st, x 2nd'};

num_x_and_p_init_types_to_check = numel(x_and_p_init_types_to_check);

eta_init_types_to_check = {'Percentile & Exp. Dist.'}; % The best option for LFM radar
% eta_init_types_to_check = {'Percentile & Exp. Dist.', 'Kernel(Variance Est.)', 'Generalized Noise Floor Est.'}; % full set of options except from SmallConstant - for ESLIM's versions comparisons
num_eta_init_types_to_check = numel(eta_init_types_to_check);

noise_pdf = 'Gaussian';

% comparable_algorithms = {'MMSE', 'OMP', 'CoSaMP', 'FOCUSS', 'IAA', 'SLIM'}; % full list
comparable_algorithms = {'CoSaMP', 'FOCUSS', 'IAA', 'SLIM'}; % full list except from MMSE and OMP, the option to run for LFM radar

num_comparable_algorithms = numel(comparable_algorithms);

total_runtime_per_comb = zeros(num_q_values_to_check, num_pNorm_values_to_check, num_kernels_to_check, num_x_and_p_init_types_to_check, num_eta_init_types_to_check, num_SNRs_to_sweep);
res_struct_arr(num_q_values_to_check, num_pNorm_values_to_check, num_kernels_to_check, num_x_and_p_init_types_to_check, num_eta_init_types_to_check, num_SNRs_to_sweep) ...
    = struct('res', [], 'q', [], 'pNorm', [], 'kernel_type', [], 'x_and_p_init_type', [], 'eta_init_type', [], 'SNR_dB', []);

if num_comparable_algorithms > 0
    total_runtime_comparable_algorithms = zeros(num_comparable_algorithms, num_SNRs_to_sweep);
    res_struct_arr_comparable_algorithms(num_comparable_algorithms, num_SNRs_to_sweep) = struct('algo_name', '', 'res', []);
end

CPd_arr = zeros(num_q_values_to_check, num_pNorm_values_to_check, num_kernels_to_check, num_x_and_p_init_types_to_check, num_eta_init_types_to_check, num_SNRs_to_sweep);
CPfa_arr = zeros(num_q_values_to_check, num_pNorm_values_to_check, num_kernels_to_check, num_x_and_p_init_types_to_check, num_eta_init_types_to_check, num_SNRs_to_sweep);
EPd_arr = zeros(num_q_values_to_check, num_pNorm_values_to_check, num_kernels_to_check, num_x_and_p_init_types_to_check, num_eta_init_types_to_check, num_SNRs_to_sweep);
EPfa_arr = zeros(num_q_values_to_check, num_pNorm_values_to_check, num_kernels_to_check, num_x_and_p_init_types_to_check, num_eta_init_types_to_check, num_SNRs_to_sweep);
CEF_arr = zeros(num_q_values_to_check, num_pNorm_values_to_check, num_kernels_to_check, num_x_and_p_init_types_to_check, num_eta_init_types_to_check, num_SNRs_to_sweep);
CBPfa_arr = zeros(num_q_values_to_check, num_pNorm_values_to_check, num_kernels_to_check, num_x_and_p_init_types_to_check, num_eta_init_types_to_check, num_SNRs_to_sweep);
sum_diff_complex_amps_arr = zeros(num_q_values_to_check, num_pNorm_values_to_check, num_kernels_to_check, num_x_and_p_init_types_to_check, num_eta_init_types_to_check, num_SNRs_to_sweep);

global EST_FREQ_DETERMINATION_APPROACH; % 0 for simple thresholding in estimation's amplitude, 1 for using findpeaks (hence if there are neighboring freqs, the stronger amplitude wins)
EST_FREQ_DETERMINATION_APPROACH = 1;

if num_comparable_algorithms > 0
    CPd_arr_comparable_algorithms = zeros(num_comparable_algorithms, num_SNRs_to_sweep);
    CPfa_arr_comparable_algorithms = zeros(num_comparable_algorithms, num_SNRs_to_sweep);
    EPd_arr_comparable_algorithms = zeros(num_comparable_algorithms, num_SNRs_to_sweep);
    EPfa_arr_comparable_algorithms = zeros(num_comparable_algorithms, num_SNRs_to_sweep);
    CEF_arr_comparable_algorithms = zeros(num_comparable_algorithms, num_SNRs_to_sweep);
    CBPfa_arr_comparable_algorithms = zeros(num_comparable_algorithms, num_SNRs_to_sweep);
    sum_diff_complex_amps_arr_comparable_algorithms = zeros(num_comparable_algorithms, num_SNRs_to_sweep);
end

if strcmp(sim_type, 'Radar')
    d_bias_arr = zeros(num_q_values_to_check, num_pNorm_values_to_check, num_kernels_to_check, num_x_and_p_init_types_to_check, num_eta_init_types_to_check, num_SNRs_to_sweep);
    a_bias_arr = zeros(num_q_values_to_check, num_pNorm_values_to_check, num_kernels_to_check, num_x_and_p_init_types_to_check, num_eta_init_types_to_check, num_SNRs_to_sweep);
    r_bias_arr = zeros(num_q_values_to_check, num_pNorm_values_to_check, num_kernels_to_check, num_x_and_p_init_types_to_check, num_eta_init_types_to_check, num_SNRs_to_sweep);
    
    if num_comparable_algorithms > 0
        d_bias_arr_comparable_algorithms = zeros(num_comparable_algorithms, num_SNRs_to_sweep);
        a_bias_arr_comparable_algorithms = zeros(num_comparable_algorithms, num_SNRs_to_sweep);
        r_bias_arr_comparable_algorithms = zeros(num_comparable_algorithms, num_SNRs_to_sweep);
    end
else
    fprintf('This script supports only the Radar type of application.\n');
end

%% Prepare parameters for SLIM and other comparable algorithms
params.n_iter       = 15;
params.alpha        = 1;
params.plot_on      = 0;
params.debug_plot_flag = 0;
params.save_variables_for_debug_mode = 0;
params.plot_convergence_process = 0;
params.truncate_thresholds.upper_th_dB = Inf; % was 10
params.truncate_thresholds.lower_th_dB = -100;
params.truncate_thresholds.nonzero_freq_th_dB = -30;
params.omp.stopping_condition_type = 'By Residual'; % options: 'By L0-norm', 'By Residual'
params.omp.stopping_condition_residual = 1e-4; % relevant only for params.omp.stopping_condition_type = 'By Residual' in OMP_ver2
params.cosamp.tol = 1e-10;
params.cosamp.maxiterations = 15;
params.IAA.reg          = 1; % 0: No reg, 1: Add regularization
params.IAA.reg_factor   = 1e-3; % Relative to mean abs of the diagonal
params.focuss.max_iter = params.n_iter;
params.focuss.p = 0.5;  % equivalent to FOCUSS's paper 0.75 (due to difference in the exponent term)
params.focuss.lambda = 1e-3;

for SNR_idx = 1 : num_SNRs_to_sweep
    fprintf('Starting SNR Number %d out of %d\n', SNR_idx, num_SNRs_to_sweep);
    for check_idx = 1:num_checks_per_comb
        if mod(check_idx, 10) == 0
            h = waitbar(((SNR_idx - 1) * num_checks_per_comb + check_idx) / (num_SNRs_to_sweep * num_checks_per_comb));
            fprintf('Starting Check Number %d for SNR Number %d\n', check_idx, SNR_idx);
        end
        %% Build signal for current check
        if strcmp(sim_type, 'Radar')
            if SNR_idx == 1 && check_idx == 1 % as long as alpha_rad and A are constants, it's enough to call the script once.
                SLIM_Radar;
                noiseless_y = y;
            end
            % Add noise
            SNR_dB = SNRs_dB_to_sweep(SNR_idx);
            SNR_lin = db2pow(SNR_dB);
            sig_energy = real(trace(S'* S)); % real is for numeric errors fix, it should be real anyway
            normalized_sig_energy = sig_energy / L;
            noise_std = sqrt(normalized_sig_energy / SNR_lin);
            M = length(y);
            cn  = noise_std * ( randn(M,1) + 1i*randn(M,1) ) / sqrt(2);
            y   = noiseless_y + cn;
            params.cosamp.K = floor(COSAMP_K_MULTIPLICATIVE_FACTOR * length(find(alpha_rad(:))));
            params.omp.k = floor(OMP_K_MULTIPLICATIVE_FACTOR * length(find(alpha_rad(:)))); % relevant only for OMP_ver1 or for params.omp.stopping_condition_type = 'By L0-norm' in OMP_ver2
            params.MMSE.sigma = noise_std; % set noise_std for MMSE (if x is treated as R.V.), 0 for ZF (PINV) (kind of MMSE for x if it's treated as a parameter)
        else
            fprintf('This script supports only the Radar type of application.\n');
        end
        for q_idx = 1:num_q_values_to_check
            params.q = q_values_to_check(q_idx);
            for pNorm_idx = 1:num_pNorm_values_to_check
                params.pNorm = pNorm_values_to_check(pNorm_idx);
                %% Check ESLIM for different kernels
                for kernel_idx = 1:num_kernels_to_check
                    params.kernel_type = kernels_to_check{kernel_idx};
                    if strcmp(params.kernel_type, 'Sqrt')
                        params.alpha        = 2;
                    elseif strcmp(params.kernel_type, 'CubeRoot')
                        params.alpha        = 3;
                    else
                        params.alpha        = 1;
                    end
                    for x_and_p_init_type_idx = 1:num_x_and_p_init_types_to_check
                        params.x_and_p_init_type = x_and_p_init_types_to_check{x_and_p_init_type_idx};
                        for eta_init_type_idx = 1:num_eta_init_types_to_check
                            params.eta_init_type = eta_init_types_to_check{eta_init_type_idx};
                            res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx).q = params.q;
                            res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx).pNorm = params.pNorm;
                            res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx).kernel_type = params.kernel_type;
                            res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx).x_and_p_init_type = params.x_and_p_init_type;
                            res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx).eta_init_type = params.eta_init_type;
                            res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx).SNR_dB = SNR_dB;
                            tic;
                            res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx).res = ESLIM(y, params);
                            total_runtime_per_comb(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx) = total_runtime_per_comb(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx) + toc;
                            if strcmp(sim_type, 'Radar')
                                [CPd_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    CPfa_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    EPd_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    EPfa_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    CEF_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    CBPfa_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    sum_diff_complex_amps_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    d_bias_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    a_bias_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    r_bias_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx)] = ...
                                    ResultsCalculation(res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx).res, ...
                                    params, freq_res, tol_bin_res, ...
                                    CPd_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    CPfa_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    EPd_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    EPfa_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    CEF_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    CBPfa_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    sum_diff_complex_amps_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    d_bias_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx),...
                                    a_bias_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx), ...
                                    r_bias_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, SNR_idx));
                            else
                                fprintf('This script supports only the Radar type of application.\n');
                            end
                        end
                    end
                end
            end
        end
        for comparable_algorithm_idx = 1 : num_comparable_algorithms
            curr_algo_name = comparable_algorithms{comparable_algorithm_idx};
            tic;
            switch curr_algo_name
                case 'MMSE'
                    res_struct_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx).res = MMSE_ver1(y, params);
                case 'OMP'
                    res_struct_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx).res = OMP_ver2(params.A, y, params.omp.k, params);
                case 'CoSaMP'
                    res_struct_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx).res = cosamp_ver1(y, params);
                case 'CoSaMP_NormalizedColumns'
                    res_struct_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx).res = cosamp_ver2_pre_normalizing_A(y, params);
                case 'FOCUSS'
                    res_struct_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx).res = FOCUSS_ver1(y, params);
                case 'IAA'
                    res_struct_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx).res = IAA(params.A, y, params);
                case 'SLIM'
                    original_SLIM_params = params;
                    original_SLIM_params.alpha = 1;
                    original_SLIM_params.pNorm = 2;
                    original_SLIM_params.kernel_type = 'Reg';
                    original_SLIM_params.x_and_p_init_type = 'MF p 1st, x 2nd'; % make sure of it
                    original_SLIM_params.eta_init_type = 'Kernel(Variance Est.)';
                    res_struct_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx).res = ESLIM(y, original_SLIM_params);
                otherwise
                    fprintf('Illegal comparable algorithm\n')
            end
            total_runtime_comparable_algorithms(comparable_algorithm_idx, SNR_idx) = total_runtime_comparable_algorithms(comparable_algorithm_idx, SNR_idx) + toc;
            if strcmp(sim_type, 'Radar')
                [CPd_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    CPfa_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    EPd_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    EPfa_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    CEF_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    CBPfa_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    sum_diff_complex_amps_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    d_bias_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    a_bias_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    r_bias_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx)] = ...
                    ResultsCalculation(res_struct_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx).res, ...
                    params, freq_res, tol_bin_res, ...
                    CPd_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    CPfa_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    EPd_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    EPfa_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    CEF_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    CBPfa_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    sum_diff_complex_amps_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    d_bias_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx),...
                    a_bias_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx), ...
                    r_bias_arr_comparable_algorithms(comparable_algorithm_idx, SNR_idx));
            else
                fprintf('This script supports only the Radar type of application.\n');
            end
        end
    end
end
%% Normalize by number of detections
more_than_zero_detections_indices = CPd_arr > 0;
CEF_arr(more_than_zero_detections_indices) = CEF_arr(more_than_zero_detections_indices) ./ CPd_arr(more_than_zero_detections_indices);
sum_diff_complex_amps_arr(more_than_zero_detections_indices) = sum_diff_complex_amps_arr(more_than_zero_detections_indices) ./ CPd_arr(more_than_zero_detections_indices);

if num_comparable_algorithms > 0
    more_than_zero_detections_indices_comparable_algorithms = CPd_arr_comparable_algorithms > 0;
    CEF_arr_comparable_algorithms(more_than_zero_detections_indices_comparable_algorithms) = ...
        CEF_arr_comparable_algorithms(more_than_zero_detections_indices_comparable_algorithms) ./ CPd_arr_comparable_algorithms(more_than_zero_detections_indices_comparable_algorithms);
    sum_diff_complex_amps_arr_comparable_algorithms(more_than_zero_detections_indices_comparable_algorithms) = ...
        sum_diff_complex_amps_arr_comparable_algorithms(more_than_zero_detections_indices_comparable_algorithms) ./ CPd_arr_comparable_algorithms(more_than_zero_detections_indices_comparable_algorithms);
end
if strcmp(sim_type, 'Radar')
    d_bias_arr(more_than_zero_detections_indices) = d_bias_arr(more_than_zero_detections_indices) ./ CPd_arr(more_than_zero_detections_indices);
    a_bias_arr(more_than_zero_detections_indices) = a_bias_arr(more_than_zero_detections_indices) ./ CPd_arr(more_than_zero_detections_indices);
    r_bias_arr(more_than_zero_detections_indices) = r_bias_arr(more_than_zero_detections_indices) ./ CPd_arr(more_than_zero_detections_indices);
    
    if num_comparable_algorithms > 0
        d_bias_arr_comparable_algorithms(more_than_zero_detections_indices_comparable_algorithms) = ...
            d_bias_arr_comparable_algorithms(more_than_zero_detections_indices_comparable_algorithms) ./ CPd_arr_comparable_algorithms(more_than_zero_detections_indices_comparable_algorithms);
        a_bias_arr_comparable_algorithms(more_than_zero_detections_indices_comparable_algorithms) = ...
            a_bias_arr_comparable_algorithms(more_than_zero_detections_indices_comparable_algorithms) ./ CPd_arr_comparable_algorithms(more_than_zero_detections_indices_comparable_algorithms);
        r_bias_arr_comparable_algorithms(more_than_zero_detections_indices_comparable_algorithms) = ...
            r_bias_arr_comparable_algorithms(more_than_zero_detections_indices_comparable_algorithms) ./ CPd_arr_comparable_algorithms(more_than_zero_detections_indices_comparable_algorithms);
    end
else
    fprintf('This script supports only the Radar type of application.\n');
end
%% Plot performance vs SNRs_dB_to_sweep
if plot_performance_vs_SNR_flag
    CPd_per_GT_peak_arr_NUM_FIG = 111;
    CPfa_per_GT_peak_arr_NUM_FIG = 222;
    CBPfa_per_run_arr_NUM_FIG = 333;
    CEF_arr_NUM_FIG = 444;
    sum_diff_complex_amps_arr_NUM_FIG = 555;
    
    CPd_per_GT_peak_arr = CPd_arr / num_checks_per_comb / length(params.true_freqs); % range: from 0 (zero detections) to 1 (all peaks had been detected)
    CPfa_per_GT_peak_arr = CPfa_arr / num_checks_per_comb / length(params.true_freqs); % same normalization as CPd, but this time it's unbounded (we don't know how many FAs there'll be)
    CBPfa_per_run_arr = CBPfa_arr / num_checks_per_comb; % range: from 0 (zero false alarms for each run) to 1 (at least 1 FA per run, for each run)
    if num_comparable_algorithms > 0
        CPd_per_GT_peak_arr_comparable_algorithms = CPd_arr_comparable_algorithms / num_checks_per_comb / length(params.true_freqs); % range: from 0 (zero detections) to 1 (all peaks had been detected)
        CPfa_per_GT_peak_arr_comparable_algorithms = CPfa_arr_comparable_algorithms / num_checks_per_comb / length(params.true_freqs); % same normalization as CPd, but this time it's unbounded (we don't know how many FAs there'll be)
        CBPfa_per_run_arr_comparable_algorithms = CBPfa_arr_comparable_algorithms / num_checks_per_comb; % range: from 0 (zero false alarms for each run) to 1 (at least 1 FA per run, for each run)
    end
    % CEF_arr is already normalized as desired (relative to the actual number of detections)
    % sum_diff_complex_amps_arr is already normalized as desired (relative to the actual number of detections)
    legend_str_cell = {};
    figure(CPd_per_GT_peak_arr_NUM_FIG);
    figure(CPfa_per_GT_peak_arr_NUM_FIG);
    figure(CBPfa_per_run_arr_NUM_FIG);
    figure(CEF_arr_NUM_FIG);
    figure(sum_diff_complex_amps_arr_NUM_FIG);
    for x_and_p_init_type_idx = 1:num_x_and_p_init_types_to_check
        for eta_init_type_idx = 1:num_eta_init_types_to_check
            for q_idx = 1:num_q_values_to_check
                for pNorm_idx = 1:num_pNorm_values_to_check
                    for kernel_idx = 1:num_kernels_to_check
                        legend_str_cell{end+1} = [x_and_p_init_types_to_check{x_and_p_init_type_idx}, ', ', ...
                            eta_init_types_to_check{eta_init_type_idx}, ', ', ...
                            kernels_to_check{kernel_idx}, ', q = ', sprintf('%.2f', q_values_to_check(q_idx)), ...
                            ', pNorm = ', sprintf('%.2f', pNorm_values_to_check(pNorm_idx))];
                        figure(CPd_per_GT_peak_arr_NUM_FIG);
                        plot(SNRs_dB_to_sweep, squeeze(CPd_per_GT_peak_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, :))); hold on;
                        figure(CPfa_per_GT_peak_arr_NUM_FIG);
                        plot(SNRs_dB_to_sweep, squeeze(CPfa_per_GT_peak_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, :))); hold on;
                        figure(CBPfa_per_run_arr_NUM_FIG);
                        plot(SNRs_dB_to_sweep, squeeze(CBPfa_per_run_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, :))); hold on;
                        figure(CEF_arr_NUM_FIG);
                        plot(SNRs_dB_to_sweep, squeeze(CEF_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, :))); hold on;
                        figure(sum_diff_complex_amps_arr_NUM_FIG);
                        plot(SNRs_dB_to_sweep, squeeze(abs(sum_diff_complex_amps_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, :)))); hold on;
                    end
                end
            end
        end
    end
    for comparable_algorithm_idx = 1 : num_comparable_algorithms
        curr_algo_name = comparable_algorithms{comparable_algorithm_idx};
        figure(CPd_per_GT_peak_arr_NUM_FIG);
        plot(SNRs_dB_to_sweep, squeeze(CPd_per_GT_peak_arr_comparable_algorithms(comparable_algorithm_idx, :))); hold on;
        figure(CPfa_per_GT_peak_arr_NUM_FIG);
        plot(SNRs_dB_to_sweep, squeeze(CPfa_per_GT_peak_arr_comparable_algorithms(comparable_algorithm_idx, :))); hold on;
        figure(CBPfa_per_run_arr_NUM_FIG);
        plot(SNRs_dB_to_sweep, squeeze(CBPfa_per_run_arr_comparable_algorithms(comparable_algorithm_idx, :))); hold on;
        figure(CEF_arr_NUM_FIG);
        plot(SNRs_dB_to_sweep, squeeze(CEF_arr_comparable_algorithms(comparable_algorithm_idx, :))); hold on;
        figure(sum_diff_complex_amps_arr_NUM_FIG);
        plot(SNRs_dB_to_sweep, squeeze(abs(sum_diff_complex_amps_arr_comparable_algorithms(comparable_algorithm_idx, :)))); hold on;
        legend_str_cell{end+1} = curr_algo_name;
    end
    figure(CPd_per_GT_peak_arr_NUM_FIG);
    title('Detections per Ground-Truth Peak vs SNR');
    xlabel('SNR [dB]');
    ylabel('Detections Fraction');
    grid on; grid minor;
    ClickableLegend(legend_str_cell);
    figure(CPfa_per_GT_peak_arr_NUM_FIG);
    title('False Alarms per Ground-Truth Peak vs SNR');
    xlabel('SNR [dB]');
    ylabel('#Normalized FA');
    grid on; grid minor;
    ClickableLegend(legend_str_cell);
    figure(CBPfa_per_run_arr_NUM_FIG);
    title('Binary False Alarms per Ground-Truth Peak vs SNR');
    xlabel('SNR [dB]');
    ylabel('Binary FA Fraction');
    grid on; grid minor;
    ClickableLegend(legend_str_cell);
    figure(CEF_arr_NUM_FIG);
    title('Mean Absolute Deviation from Ground-Truth Peaks'' Locations vs SNR');
    xlabel('SNR [dB]');
    ylabel('Locations'' MAD');
    grid on; grid minor;
    ClickableLegend(legend_str_cell);
    figure(sum_diff_complex_amps_arr_NUM_FIG);
    title('Mean Absolute Deviation from Ground-Truth Peaks'' Amplitudes vs SNR');
    xlabel('SNR [dB]');
    ylabel('Amplitudes'' MAD');
    grid on; grid minor;
    ClickableLegend(legend_str_cell);
end
%% Plot if wanted
if plot_last_run_comparison_flag
    for q_idx = 1:num_q_values_to_check
        for pNorm_idx = 1:num_pNorm_values_to_check
            for x_and_p_init_type_idx = 1:num_x_and_p_init_types_to_check
                for eta_init_type_idx = 1:num_eta_init_types_to_check
                    if ~strcmp(sim_type, 'Radar')
                        if plot_approach_of_last_run_comparison == 0
                            figure;
                            for kernel_idx = 1:num_kernels_to_check
                                axes_arr(kernel_idx) = subplot(num_kernels_to_check + num_comparable_algorithms, 1, kernel_idx); %#ok<SAGROW>
                                stem(res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.f_grid_Hz, res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.p_init, 'b', 'LineWidth', 2, 'Marker', 'o');
                                hold on;
                                stem(res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.f_grid_Hz, res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.p, 'r', 'LineWidth', 2, 'Marker', '+');
                                if isfield(params, 'true_freqs')
                                    true_freqs_to_plot = params.true_freqs;
                                    n_sins_to_plot = length(true_freqs_to_plot);
                                    g_to_plot = params.g;
                                    for sin_idx = 1:n_sins_to_plot
                                        stem(true_freqs_to_plot(sin_idx), abs(g_to_plot(sin_idx))^2, 'm', 'LineWidth', 2, 'Marker', 'd');
                                    end
                                    legend('Init. Est.', [kernels_to_check{kernel_idx},' SLIM'], 'GT', 'Location', 'best');
                                else
                                    legend('Init. Est.', [kernels_to_check{kernel_idx},' SLIM'], 'Location', 'best');
                                end
                                title({[kernels_to_check{kernel_idx},' SLIM, q = ', sprintf('%.2f', q_values_to_check(q_idx)), ...
                                    ', pNorm = ', sprintf('%.2f', pNorm_values_to_check(pNorm_idx))], ['x\_and\_p\_init\_type = ', x_and_p_init_types_to_check{x_and_p_init_type_idx}], ...
                                    ['eta\_init\_type = ', eta_init_types_to_check{eta_init_type_idx}]});
                                grid minor;
                                if strcmp(sim_type, 'sine_sum') || strcmp(sim_type, 'exp_decay_sine_sum')
                                    xlabel('Frequency [Hz]');
                                    ylabel('Power');
                                elseif strcmp(sim_type, 'Radar')
                                    xlabel('CS Index');
                                    ylabel('Power');
                                end
                            end
                            for comparable_algorithm_idx = 1:num_comparable_algorithms
                                curr_algo_name = comparable_algorithms{comparable_algorithm_idx};
                                axes_arr(num_kernels_to_check + comparable_algorithm_idx) = subplot(num_kernels_to_check + num_comparable_algorithms, 1, num_kernels_to_check + comparable_algorithm_idx);
                                if isfield(res_struct_arr_comparable_algorithms(comparable_algorithm_idx, num_SNRs_to_sweep).res, 'p_init')
                                    stem(res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.f_grid_Hz, res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.p_init, 'b', 'LineWidth', 2, 'Marker', 'o');
                                    hold on;
                                end
                                stem(res_struct_arr_comparable_algorithms(comparable_algorithm_idx, num_SNRs_to_sweep).res.f_grid_Hz, res_struct_arr_comparable_algorithms(comparable_algorithm_idx, num_SNRs_to_sweep).res.p, 'r', 'LineWidth', 2, 'Marker', '+');
                                hold on;
                                if isfield(params, 'true_freqs')
                                    true_freqs_to_plot = params.true_freqs;
                                    n_sins_to_plot = length(true_freqs_to_plot);
                                    g_to_plot = params.g;
                                    for sin_idx = 1:n_sins_to_plot
                                        stem(true_freqs_to_plot(sin_idx), abs(g_to_plot(sin_idx))^2, 'm', 'LineWidth', 2, 'Marker', 'd');
                                    end
                                    if isfield(res_struct_arr_comparable_algorithms(comparable_algorithm_idx).res, 'p_init')
                                        legend('Init. Est.', curr_algo_name, 'GT', 'Location', 'best');
                                    else
                                        legend(curr_algo_name, 'GT', 'Location', 'best');
                                    end
                                else
                                    if isfield(res_struct_arr_comparable_algorithms(comparable_algorithm_idx).res, 'p_init')
                                        legend('Init. Est.', curr_algo_name);
                                    else
                                        legend(curr_algo_name, 'Location', 'best');
                                    end
                                end
                                title(['Comparable Algorithm: ', curr_algo_name]);
                                grid minor;
                                if strcmp(sim_type, 'sine_sum') || strcmp(sim_type, 'exp_decay_sine_sum')
                                    xlabel('Frequency [Hz]');
                                    ylabel('Power');
                                elseif strcmp(sim_type, 'Radar')
                                    xlabel('CS Index');
                                    ylabel('Power');
                                end
                            end
                            linkaxes(axes_arr);
                        elseif plot_approach_of_last_run_comparison == 1
                            one_sided_xlim_extra_per_peak_Hz = 7.5;
                            one_sided_ylim_extra_per_peak_fractions = 1.1;
                            for kernel_idx = 1:num_kernels_to_check
                                % full zoom-out
                                figure;
                                stem(res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.f_grid_Hz, res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.p_init, 'b', 'LineWidth', 2, 'Marker', 'o');
                                hold on;
                                stem(res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.f_grid_Hz, res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.p, 'r', 'LineWidth', 2, 'Marker', '+');
                                if isfield(params, 'true_freqs')
                                    true_freqs_to_plot = params.true_freqs;
                                    n_sins_to_plot = length(true_freqs_to_plot);
                                    g_to_plot = params.g;
                                    for sin_idx = 1:n_sins_to_plot
                                        stem(true_freqs_to_plot(sin_idx), abs(g_to_plot(sin_idx))^2, 'm', 'LineWidth', 2, 'Marker', 'd');
                                    end
                                    legend('Init. Est.', [kernels_to_check{kernel_idx},' SLIM'], 'GT', 'Location', 'best');
                                else
                                    legend('Init. Est.', [kernels_to_check{kernel_idx},' SLIM'], 'Location', 'best');
                                end
                                title({[kernels_to_check{kernel_idx},' SLIM, q = ', sprintf('%.2f', q_values_to_check(q_idx)), ...
                                    ', pNorm = ', sprintf('%.2f', pNorm_values_to_check(pNorm_idx))], ['x\_and\_p\_init\_type = ', x_and_p_init_types_to_check{x_and_p_init_type_idx}], ...
                                    ['eta\_init\_type = ', eta_init_types_to_check{eta_init_type_idx}], ...
                                    'Compared to Classical Estimator'});
                                grid minor;
                                if strcmp(sim_type, 'sine_sum') || strcmp(sim_type, 'exp_decay_sine_sum')
                                    xlabel('Frequency [Hz]');
                                    ylabel('Power');
                                elseif strcmp(sim_type, 'Radar')
                                    xlabel('CS Index');
                                    ylabel('Power');
                                end
                                for comparable_algorithm_idx = 1:num_comparable_algorithms
                                    figure;
                                    curr_algo_name = comparable_algorithms{comparable_algorithm_idx};
                                    stem(res_struct_arr_comparable_algorithms(comparable_algorithm_idx, num_SNRs_to_sweep).res.f_grid_Hz, res_struct_arr_comparable_algorithms(comparable_algorithm_idx, num_SNRs_to_sweep).res.p, 'b', 'LineWidth', 2, 'Marker', 'o');
                                    hold on;
                                    stem(res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.f_grid_Hz, res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.p, 'r', 'LineWidth', 2, 'Marker', '+');
                                    if isfield(params, 'true_freqs')
                                        true_freqs_to_plot = params.true_freqs;
                                        n_sins_to_plot = length(true_freqs_to_plot);
                                        g_to_plot = params.g;
                                        for sin_idx = 1:n_sins_to_plot
                                            stem(true_freqs_to_plot(sin_idx), abs(g_to_plot(sin_idx))^2, 'm', 'LineWidth', 2, 'Marker', 'd');
                                        end
                                        legend(curr_algo_name, [kernels_to_check{kernel_idx},' SLIM'], 'GT', 'Location', 'best');
                                    else
                                        legend(curr_algo_name, [kernels_to_check{kernel_idx},' SLIM'], 'Location', 'best');
                                    end
                                    title({[kernels_to_check{kernel_idx},' SLIM, q = ', sprintf('%.2f', q_values_to_check(q_idx)), ...
                                        ', pNorm = ', sprintf('%.2f', pNorm_values_to_check(pNorm_idx))], ['x\_and\_p\_init\_type = ', x_and_p_init_types_to_check{x_and_p_init_type_idx}], ...
                                        ['eta\_init\_type = ', eta_init_types_to_check{eta_init_type_idx}], ...
                                        ['Compared to ', curr_algo_name]});
                                    grid minor;
                                    if strcmp(sim_type, 'sine_sum') || strcmp(sim_type, 'exp_decay_sine_sum')
                                        xlabel('Frequency [Hz]');
                                        ylabel('Power');
                                    elseif strcmp(sim_type, 'Radar')
                                        xlabel('CS Index');
                                        ylabel('Power');
                                    end
                                end
                                % automatic zoom per peak
                                if isfield(params, 'true_freqs')
                                    true_freqs_to_plot = params.true_freqs;
                                    n_sins_to_plot = length(true_freqs_to_plot);
                                    for zoom_idx = 1 : n_sins_to_plot
                                        figure;
                                        stem(res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.f_grid_Hz, res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.p_init, 'b', 'LineWidth', 2, 'Marker', 'o');
                                        hold on;
                                        stem(res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.f_grid_Hz, res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.p, 'r', 'LineWidth', 2, 'Marker', '+');
                                        g_to_plot = params.g;
                                        for sin_idx = 1:n_sins_to_plot
                                            stem(true_freqs_to_plot(sin_idx), abs(g_to_plot(sin_idx))^2, 'm', 'LineWidth', 2, 'Marker', 'd');
                                        end
                                        legend('Init. Est.', [kernels_to_check{kernel_idx},' SLIM'], 'GT', 'Location', 'best');
                                        title({[kernels_to_check{kernel_idx},' SLIM, q = ', sprintf('%.2f', q_values_to_check(q_idx)), ...
                                            ', pNorm = ', sprintf('%.2f', pNorm_values_to_check(pNorm_idx))], ['x\_and\_p\_init\_type = ', x_and_p_init_types_to_check{x_and_p_init_type_idx}], ...
                                            ['eta\_init\_type = ', eta_init_types_to_check{eta_init_type_idx}], ...
                                            'Compared to Classical Estimator'});
                                        grid minor;
                                        if strcmp(sim_type, 'sine_sum') || strcmp(sim_type, 'exp_decay_sine_sum')
                                            xlabel('Frequency [Hz]');
                                            ylabel('Power');
                                        elseif strcmp(sim_type, 'Radar')
                                            xlabel('CS Index');
                                            ylabel('Power');
                                        end
                                        xlim([true_freqs_to_plot(zoom_idx) - one_sided_xlim_extra_per_peak_Hz, true_freqs_to_plot(zoom_idx) + one_sided_xlim_extra_per_peak_Hz]);
                                        ylim([0, one_sided_ylim_extra_per_peak_fractions * abs(g_to_plot(zoom_idx))^2]);
                                        for comparable_algorithm_idx = 1:num_comparable_algorithms
                                            figure;
                                            curr_algo_name = comparable_algorithms{comparable_algorithm_idx};
                                            stem(res_struct_arr_comparable_algorithms(comparable_algorithm_idx, num_SNRs_to_sweep).res.f_grid_Hz, res_struct_arr_comparable_algorithms(comparable_algorithm_idx, num_SNRs_to_sweep).res.p, 'b', 'LineWidth', 2, 'Marker', 'o');
                                            hold on;
                                            stem(res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.f_grid_Hz, res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.p, 'r', 'LineWidth', 2, 'Marker', '+');
                                            g_to_plot = params.g;
                                            for sin_idx = 1:n_sins_to_plot
                                                stem(true_freqs_to_plot(sin_idx), abs(g_to_plot(sin_idx))^2, 'm', 'LineWidth', 2, 'Marker', 'd');
                                            end
                                            legend(curr_algo_name, [kernels_to_check{kernel_idx},' SLIM'], 'GT', 'Location', 'best');
                                            title({[kernels_to_check{kernel_idx},' SLIM, q = ', sprintf('%.2f', q_values_to_check(q_idx)), ...
                                                ', pNorm = ', sprintf('%.2f', pNorm_values_to_check(pNorm_idx))], ['x\_and\_p\_init\_type = ', x_and_p_init_types_to_check{x_and_p_init_type_idx}], ...
                                                ['eta\_init\_type = ', eta_init_types_to_check{eta_init_type_idx}], ...
                                                ['Compared to ', curr_algo_name]});
                                            grid minor;
                                            if strcmp(sim_type, 'sine_sum') || strcmp(sim_type, 'exp_decay_sine_sum')
                                                xlabel('Frequency [Hz]');
                                                ylabel('Power');
                                            elseif strcmp(sim_type, 'Radar')
                                                xlabel('CS Index');
                                                ylabel('Power');
                                            end
                                            xlim([true_freqs_to_plot(zoom_idx) - one_sided_xlim_extra_per_peak_Hz, true_freqs_to_plot(zoom_idx) + one_sided_xlim_extra_per_peak_Hz]);
                                            ylim([0, one_sided_ylim_extra_per_peak_fractions * abs(g_to_plot(zoom_idx))^2]);
                                        end
                                    end
                                end
                            end
                        end
                    end
                    %% Plot different all possible 2D images for Radar case
                    if strcmp(sim_type, 'Radar')
                        for kernel_idx = 1:num_kernels_to_check
                            estimated_x_vec = res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.x;
                            estimated_rad_image = permute(reshape(estimated_x_vec, [Nd, Na, Nr]), [3, 2, 1]);
                            estimated_x_init_vec = res_struct_arr(q_idx, pNorm_idx, kernel_idx, x_and_p_init_type_idx, eta_init_type_idx, num_SNRs_to_sweep).res.x_init;
                            estimated_rad_init_image = permute(reshape(estimated_x_init_vec, [Nd, Na, Nr]), [3, 2, 1]);
                            if doppler_idx_for_angle_range_image ~= -1
                                true_angle_range_image = squeeze(alpha_rad(:, :, doppler_idx_for_angle_range_image));
                                [true_range_nonzero_idxs, true_angle_nonzero_idxs] = find(true_angle_range_image);
                                estimated_angle_range_image = squeeze(estimated_rad_image(:, :, doppler_idx_for_angle_range_image));
                                estimated_angle_range_init_image = squeeze(estimated_rad_init_image(:, :, doppler_idx_for_angle_range_image));
                                angle_grid = rad2deg(theta_a);
                                range_grid = 1:Nr;
                                if 1 % plot init image as well
                                    figure;
                                    imagesc(angle_grid, range_grid, abs(estimated_angle_range_init_image));
                                    xlabel('Angle (deg)'); ylabel('Range Bin');
                                    colorbar;
                                    hold on;
                                    set(gca, 'Units', 'Points');
                                    axes_pos = get(gca, 'Position');
                                    plot_width = axes_pos(3);
                                    plot_height = axes_pos(4);
                                    marker_size = max(plot_width / length(angle_grid), plot_height / length(range_grid));
                                    plot(angle_grid(true_angle_nonzero_idxs), range_grid(true_range_nonzero_idxs), 'ro', 'MarkerSize', marker_size);
                                    title({['Angle-Range Init. Image, ', kernels_to_check{kernel_idx}, ' SLIM'], ...
                                        ['q = ', sprintf('%.2f', q_values_to_check(q_idx)), ', pNorm = ', sprintf('%.2f', pNorm_values_to_check(pNorm_idx))], ...
                                        ['x\_and\_p\_init\_type = ', x_and_p_init_types_to_check{x_and_p_init_type_idx}], ...
                                        ['eta\_init\_type = ', eta_init_types_to_check{eta_init_type_idx}]});
                                end
                                figure;
                                imagesc(angle_grid, range_grid, abs(estimated_angle_range_image));
                                xlabel('Angle (deg)'); ylabel('Range Bin');
                                colorbar;
                                hold on;
                                set(gca, 'Units', 'Points');
                                axes_pos = get(gca, 'Position');
                                plot_width = axes_pos(3);
                                plot_height = axes_pos(4);
                                marker_size = max(plot_width / length(angle_grid), plot_height / length(range_grid));
                                plot(angle_grid(true_angle_nonzero_idxs), range_grid(true_range_nonzero_idxs), 'ro', 'MarkerSize', marker_size);
                                title({['Angle-Range Image, ', kernels_to_check{kernel_idx}, ' SLIM'], ...
                                    ['q = ', sprintf('%.2f', q_values_to_check(q_idx)), ', pNorm = ', sprintf('%.2f', pNorm_values_to_check(pNorm_idx))], ...
                                    ['x\_and\_p\_init\_type = ', x_and_p_init_types_to_check{x_and_p_init_type_idx}], ...
                                    ['eta\_init\_type = ', eta_init_types_to_check{eta_init_type_idx}]});
                                %                                 colormap jet;
                            end
                            if angle_idx_for_range_doppler_image ~= -1
                                true_range_doppler_image = squeeze(alpha_rad(:, angle_idx_for_range_doppler_image, :));
                                [true_range_nonzero_idxs, true_doppler_nonzero_idxs] = find(true_range_doppler_image);
                                estimated_range_doppler_image = squeeze(estimated_rad_image(:, angle_idx_for_range_doppler_image, :));
                                estimated_range_doppler_init_image = squeeze(estimated_rad_init_image(:, angle_idx_for_range_doppler_image, :));
                                doppler_grid = phi_d;
                                range_grid = 1:Nr;
                                if 1 % plot init image as well
                                    figure;
                                    imagesc(doppler_grid, range_grid, abs(estimated_range_doppler_init_image));
                                    xlabel('Doppler (deg)'); ylabel('Range Bin');
                                    colorbar;
                                    hold on;
                                    set(gca, 'Units', 'Points');
                                    axes_pos = get(gca, 'Position');
                                    plot_width = axes_pos(3);
                                    plot_height = axes_pos(4);
                                    marker_size = max(plot_width / length(doppler_grid), plot_height / length(range_grid));
                                    plot(doppler_grid(true_doppler_nonzero_idxs), range_grid(true_range_nonzero_idxs), 'ro', 'MarkerSize', marker_size);
                                    title({['Doppler-Range Init. Image, ', kernels_to_check{kernel_idx},' SLIM'], ...
                                        ['q = ', sprintf('%.2f', q_values_to_check(q_idx)), ', pNorm = ', sprintf('%.2f', pNorm_values_to_check(pNorm_idx))],  ...
                                        ['x\_and\_p\_init\_type = ', x_and_p_init_types_to_check{x_and_p_init_type_idx}], ...
                                        ['eta\_init\_type = ', eta_init_types_to_check{eta_init_type_idx}]});
                                end
                                figure;
                                imagesc(doppler_grid, range_grid, abs(estimated_range_doppler_image));
                                xlabel('Doppler (deg)'); ylabel('Range Bin');
                                colorbar;
                                hold on;
                                set(gca, 'Units', 'Points');
                                axes_pos = get(gca, 'Position');
                                plot_width = axes_pos(3);
                                plot_height = axes_pos(4);
                                marker_size = max(plot_width / length(doppler_grid), plot_height / length(range_grid));
                                plot(doppler_grid(true_doppler_nonzero_idxs), range_grid(true_range_nonzero_idxs), 'ro', 'MarkerSize', marker_size);
                                title({['Doppler-Range Image, ', kernels_to_check{kernel_idx},' SLIM'], ...
                                    ['q = ', sprintf('%.2f', q_values_to_check(q_idx)), ', pNorm = ', sprintf('%.2f', pNorm_values_to_check(pNorm_idx))],  ...
                                    ['x\_and\_p\_init\_type = ', x_and_p_init_types_to_check{x_and_p_init_type_idx}], ...
                                    ['eta\_init\_type = ', eta_init_types_to_check{eta_init_type_idx}]});
                                %                                 colormap jet;
                            end
                            if range_idx_for_angle_doppler_image ~= -1
                                true_angle_doppler_image = squeeze(alpha_rad(range_idx_for_angle_doppler_image, :, :));
                                [true_angle_nonzero_idxs, true_doppler_nonzero_idxs] = find(true_angle_doppler_image);
                                estimated_angle_doppler_image = squeeze(estimated_rad_image(range_idx_for_angle_doppler_image, :, :));
                                estimated_angle_doppler_init_image = squeeze(estimated_rad_init_image(range_idx_for_angle_doppler_image, :, :));
                                doppler_grid = phi_d;
                                angle_grid = rad2deg(theta_a);
                                if 0 % plot init image as well
                                    figure;
                                    imagesc(doppler_grid, angle_grid, abs(estimated_angle_doppler_init_image));
                                    xlabel('Doppler (deg)'); ylabel('Angle(deg)');
                                    colorbar;
                                    hold on;
                                    set(gca, 'Units', 'Points');
                                    axes_pos = get(gca, 'Position');
                                    plot_width = axes_pos(3);
                                    plot_height = axes_pos(4);
                                    marker_size = max(plot_width / length(doppler_grid), plot_height / length(angle_grid));
                                    plot(doppler_grid(true_doppler_nonzero_idxs), angle_grid(true_angle_nonzero_idxs), 'ro', 'MarkerSize', marker_size);
                                    title({['Angle-Doppler Init. Image, ', kernels_to_check{kernel_idx}, ' SLIM'], ...
                                        ['q = ', sprintf('%.2f', q_values_to_check(q_idx)), ', pNorm = ', sprintf('%.2f', pNorm_values_to_check(pNorm_idx))], ...
                                        ['x\_and\_p\_init\_type = ', x_and_p_init_types_to_check{x_and_p_init_type_idx}], ...
                                        ['eta\_init\_type = ', eta_init_types_to_check{eta_init_type_idx}]});
                                    %                                 colormap jet;
                                end
                                figure;
                                imagesc(doppler_grid, angle_grid, abs(estimated_angle_doppler_image));
                                xlabel('Doppler (deg)'); ylabel('Angle(deg)');
                                colorbar;
                                hold on;
                                set(gca, 'Units', 'Points');
                                axes_pos = get(gca, 'Position');
                                plot_width = axes_pos(3);
                                plot_height = axes_pos(4);
                                marker_size = max(plot_width / length(doppler_grid), plot_height / length(angle_grid));
                                plot(doppler_grid(true_doppler_nonzero_idxs), angle_grid(true_angle_nonzero_idxs), 'ro', 'MarkerSize', marker_size);
                                title({['Angle-Doppler Image, ', kernels_to_check{kernel_idx}, ' SLIM'], ...
                                    ['q = ', sprintf('%.2f', q_values_to_check(q_idx)), ', pNorm = ', sprintf('%.2f', pNorm_values_to_check(pNorm_idx))], ...
                                    ['x\_and\_p\_init\_type = ', x_and_p_init_types_to_check{x_and_p_init_type_idx}], ...
                                    ['eta\_init\_type = ', eta_init_types_to_check{eta_init_type_idx}]});
                                %                                 colormap jet;
                            end
                        end
                    end
                end
            end
        end
    end
    % plot comparable algorithms in 2D views as well
    if strcmp(sim_type, 'Radar')
        for comparable_algorithm_idx = 1 : num_comparable_algorithms
            curr_algo_name = comparable_algorithms{comparable_algorithm_idx};
            estimated_x_vec = res_struct_arr_comparable_algorithms(comparable_algorithm_idx, num_SNRs_to_sweep).res.x;
            estimated_rad_image = permute(reshape(estimated_x_vec, [Nd, Na, Nr]), [3, 2, 1]);
            if doppler_idx_for_angle_range_image ~= -1
                true_angle_range_image = squeeze(alpha_rad(:, :, doppler_idx_for_angle_range_image));
                [true_range_nonzero_idxs, true_angle_nonzero_idxs] = find(true_angle_range_image);
                estimated_angle_range_image = squeeze(estimated_rad_image(:, :, doppler_idx_for_angle_range_image));
                angle_grid = rad2deg(theta_a);
                range_grid = 1:Nr;
                if 0 % plot init image as well
                    figure;
                    imagesc(angle_grid, range_grid, abs(estimated_angle_range_init_image));
                    xlabel('Angle (deg)'); ylabel('Range Bin');
                    colorbar;
                    hold on;
                    set(gca, 'Units', 'Points');
                    axes_pos = get(gca, 'Position');
                    plot_width = axes_pos(3);
                    plot_height = axes_pos(4);
                    marker_size = max(plot_width / length(angle_grid), plot_height / length(range_grid));
                    plot(angle_grid(true_angle_nonzero_idxs), range_grid(true_range_nonzero_idxs), 'ro', 'MarkerSize', marker_size);
                    title(['Angle-Range Init. Image, Using ', curr_algo_name]);
                end
                figure;
                imagesc(angle_grid, range_grid, abs(estimated_angle_range_image));
                xlabel('Angle (deg)'); ylabel('Range Bin');
                colorbar;
                hold on;
                set(gca, 'Units', 'Points');
                axes_pos = get(gca, 'Position');
                plot_width = axes_pos(3);
                plot_height = axes_pos(4);
                marker_size = max(plot_width / length(angle_grid), plot_height / length(range_grid));
                plot(angle_grid(true_angle_nonzero_idxs), range_grid(true_range_nonzero_idxs), 'ro', 'MarkerSize', marker_size);
                title(['Angle-Range Image, Using ', curr_algo_name]);
                %                                 colormap jet;
            end
            if angle_idx_for_range_doppler_image ~= -1
                true_range_doppler_image = squeeze(alpha_rad(:, angle_idx_for_range_doppler_image, :));
                [true_range_nonzero_idxs, true_doppler_nonzero_idxs] = find(true_range_doppler_image);
                estimated_range_doppler_image = squeeze(estimated_rad_image(:, angle_idx_for_range_doppler_image, :));
                %                 estimated_range_doppler_init_image = squeeze(estimated_rad_init_image(:, angle_idx_for_range_doppler_image, :));
                doppler_grid = phi_d;
                range_grid = 1:Nr;
                if 0 % plot init image as well
                    figure;
                    imagesc(doppler_grid, range_grid, abs(estimated_range_doppler_init_image));
                    xlabel('Doppler (deg)'); ylabel('Range Bin');
                    colorbar;
                    hold on;
                    set(gca, 'Units', 'Points');
                    axes_pos = get(gca, 'Position');
                    plot_width = axes_pos(3);
                    plot_height = axes_pos(4);
                    marker_size = max(plot_width / length(doppler_grid), plot_height / length(range_grid));
                    plot(doppler_grid(true_doppler_nonzero_idxs), range_grid(true_range_nonzero_idxs), 'ro', 'MarkerSize', marker_size);
                    title({['Doppler-Range Init. Image, ', kernels_to_check{kernel_idx},' SLIM'], ...
                        ['q = ', sprintf('%.2f', q_values_to_check(q_idx)), ', pNorm = ', sprintf('%.2f', pNorm_values_to_check(pNorm_idx))],  ...
                        ['x\_and\_p\_init\_type = ', x_and_p_init_types_to_check{x_and_p_init_type_idx}], ...
                        ['eta\_init\_type = ', eta_init_types_to_check{eta_init_type_idx}]});
                end
                figure;
                imagesc(doppler_grid, range_grid, abs(estimated_range_doppler_image));
                xlabel('Doppler (deg)'); ylabel('Range Bin');
                colorbar;
                hold on;
                set(gca, 'Units', 'Points');
                axes_pos = get(gca, 'Position');
                plot_width = axes_pos(3);
                plot_height = axes_pos(4);
                marker_size = max(plot_width / length(doppler_grid), plot_height / length(range_grid));
                plot(doppler_grid(true_doppler_nonzero_idxs), range_grid(true_range_nonzero_idxs), 'ro', 'MarkerSize', marker_size);
                title(['Doppler-Range Image, Using ', curr_algo_name]);
                %                                 colormap jet;
            end
            if range_idx_for_angle_doppler_image ~= -1
                true_angle_doppler_image = squeeze(alpha_rad(range_idx_for_angle_doppler_image, :, :));
                [true_angle_nonzero_idxs, true_doppler_nonzero_idxs] = find(true_angle_doppler_image);
                estimated_angle_doppler_image = squeeze(estimated_rad_image(range_idx_for_angle_doppler_image, :, :));
                %                 estimated_angle_doppler_init_image = squeeze(estimated_rad_init_image(range_idx_for_angle_doppler_image, :, :));
                doppler_grid = phi_d;
                angle_grid = rad2deg(theta_a);
                if 0 % plot init image as well
                    figure;
                    imagesc(doppler_grid, angle_grid, abs(estimated_angle_doppler_init_image));
                    xlabel('Doppler (deg)'); ylabel('Angle(deg)');
                    colorbar;
                    hold on;
                    set(gca, 'Units', 'Points');
                    axes_pos = get(gca, 'Position');
                    plot_width = axes_pos(3);
                    plot_height = axes_pos(4);
                    marker_size = max(plot_width / length(doppler_grid), plot_height / length(angle_grid));
                    plot(doppler_grid(true_doppler_nonzero_idxs), angle_grid(true_angle_nonzero_idxs), 'ro', 'MarkerSize', marker_size);
                    title({['Angle-Doppler Init. Image, ', kernels_to_check{kernel_idx}, ' SLIM'], ...
                        ['q = ', sprintf('%.2f', q_values_to_check(q_idx)), ', pNorm = ', sprintf('%.2f', pNorm_values_to_check(pNorm_idx))], ...
                        ['x\_and\_p\_init\_type = ', x_and_p_init_types_to_check{x_and_p_init_type_idx}], ...
                        ['eta\_init\_type = ', eta_init_types_to_check{eta_init_type_idx}]});
                    %                                 colormap jet;
                end
                figure;
                imagesc(doppler_grid, angle_grid, abs(estimated_angle_doppler_image));
                xlabel('Doppler (deg)'); ylabel('Angle(deg)');
                colorbar;
                hold on;
                set(gca, 'Units', 'Points');
                axes_pos = get(gca, 'Position');
                plot_width = axes_pos(3);
                plot_height = axes_pos(4);
                marker_size = max(plot_width / length(doppler_grid), plot_height / length(angle_grid));
                plot(doppler_grid(true_doppler_nonzero_idxs), angle_grid(true_angle_nonzero_idxs), 'ro', 'MarkerSize', marker_size);
                title(['Angle-Doppler Image, Using ', curr_algo_name]);
                %                                 colormap jet;
            end
        end
    end
end
if exist('h', 'var')
    close(h);
    clear h;
end