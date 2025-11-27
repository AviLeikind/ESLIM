function res = MMSE_ver1(y, params)

if isfield(params, 'f_grid_Hz')
    f_grid_Hz   = params.f_grid_Hz;
else
    f_grid_Hz = 1:length(params.alpha_rad(:)); % just for the plot option, the name is misused
end

if isfield(params, 'A')
    A = params.A;
    Ah = params.Ah; % for a better runtime, do it once
else % default is FFT
    A           = exp( 1i*2*pi*t*f_grid_Hz );
    Ah = A';
end

x = (Ah * A + params.MMSE.sigma^2 * eye(size(A, 2))) \ (Ah * y);

res.x       = x;
res.p       = abs(x).^2;

p_dB = pow2db(res.p);

res.f_grid_Hz = f_grid_Hz;
[~, est_peak_freqs_idx] = findpeaks(res.p);
res.peak_est_freqs = f_grid_Hz(est_peak_freqs_idx);
nonzero_freq_th_dB = params.truncate_thresholds.nonzero_freq_th_dB;
nonzero_freqs_idx = p_dB >= nonzero_freq_th_dB;
res.nonzero_est_freqs = f_grid_Hz(nonzero_freqs_idx);

end

