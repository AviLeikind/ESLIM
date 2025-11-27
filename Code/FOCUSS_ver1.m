function res = FOCUSS_ver1(y, params)

if isfield(params, 'f_grid_Hz')
    f_grid_Hz   = params.f_grid_Hz;
else
    f_grid_Hz = 1:length(params.alpha_rad(:)); % just for the plot option, the name is misused
end

if isfield(params, 'A')
    A = params.A;
    Ah = params.Ah; % for a better runtime, do it once
    AhA = params.AhA;
    if isfield(params, 'invMatrixForFOCUSSmultByAh')
        invMatrixForFOCUSSmultByAh = params.invMatrixForFOCUSSmultByAh;
    else
        invMatrixForFOCUSSmultByAh = (AhA + params.focuss.lambda * eye(size(Ah, 1))) \ Ah;
    end
else % default is FFT
    A           = exp( 1i*2*pi*t*f_grid_Hz );
    Ah = A';
    AhA = Ah * A;
    invMatrixForFOCUSSmultByAh = (AhA + params.focuss.lambda * eye(size(Ah, 1))) \ Ah;
end



H = A;
max_iter = params.focuss.max_iter;
p = params.focuss.p;
lambda = params.focuss.lambda;

x_init = invMatrixForFOCUSSmultByAh * y;

t = 0;
x = x_init;

while t < max_iter
    W_diag_vals = abs(x).^(1-p/2);
    
    updatingH = repmat(W_diag_vals.', size(H, 1), 1) .* H;
    
    x_right_term = updatingH' * ((updatingH * updatingH' + lambda * eye(size(updatingH, 1))) \ y);
    x = W_diag_vals .* x_right_term;
   
    t = t+1;
end

res.x = x;
res.p = abs(x).^2;
res.x_init  = x_init;
res.p_init  = abs(x_init).^2;

p_dB = pow2db(res.p);

res.f_grid_Hz = f_grid_Hz;
[~, est_peak_freqs_idx] = findpeaks(res.p);
res.peak_est_freqs = f_grid_Hz(est_peak_freqs_idx);
nonzero_freq_th_dB = params.truncate_thresholds.nonzero_freq_th_dB;
nonzero_freqs_idx = p_dB >= nonzero_freq_th_dB;
res.nonzero_est_freqs = f_grid_Hz(nonzero_freqs_idx);

end

