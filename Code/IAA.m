function res = IAA( A, y, params )
% Implementation of IAA (Iterative Adaptive Approach)

if isfield(params, 'f_grid_Hz')
    f_grid_Hz   = params.f_grid_Hz;
else
    f_grid_Hz = 1:length(params.alpha_rad(:)); % just for the plot option, the name is misused
end

% Normalize dictionary
% Init s by simple beamforming/FFT
[n,m]       = size( A );
A_norm_sq   = sum( abs(A).^2 ).';
s_init      = A'*y ./ A_norm_sq;
p_init      = abs( s_init ).^2;

% Set init values
p           = p_init;
s           = s_init;

for k = 1:params.n_iter
    % Define R
    % Very efficient  (better than P = diag( p );  R       = A*P*A'; )
    R       = ( A .* repmat( p.', n, 1 ) ) * A';
    
    %     Add regularization
    if params.IAA.reg
        R   = R + mean( abs(diag(R)) ) * params.IAA.reg_factor;
    end
    
    % Inversion (we reuse it)
    R_inv   = inv( R );
      
    AhRinv = A' * R_inv;
    num = AhRinv * y;
    denum = sum(AhRinv .* A.', 2);
    s = num ./ denum;    
  
    p       = abs( s ).^2;
    
end

res.x       = s;
res.p       = p;
res.x_init  = s_init;
res.p_init  = p_init;

p_dB = pow2db(res.p);

res.f_grid_Hz = f_grid_Hz;
[~, est_peak_freqs_idx] = findpeaks(res.p);
res.peak_est_freqs = f_grid_Hz(est_peak_freqs_idx);
nonzero_freq_th_dB = params.truncate_thresholds.nonzero_freq_th_dB;
nonzero_freqs_idx = p_dB >= nonzero_freq_th_dB;
res.nonzero_est_freqs = f_grid_Hz(nonzero_freqs_idx);

end

