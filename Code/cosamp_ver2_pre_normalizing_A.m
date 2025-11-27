function res = cosamp_ver2_pre_normalizing_A(y, params)
% Exactly the same as cosamp_ver1, but with normalizing A columns as a
% preliminary step
%------------------------------------------------------------------------------
%                          CoSaMP algorithm
% Algorithm as described in "CoSaMP: Iterative signal recovery from 
% incomplete and inaccurate samples" by Deanna Needell and Joel Tropp.
% Programmed by Chenhao
% version 1.0
% -  z: Solution found by the algorithm
% -  K : sparsity of z 
% -  Phi : measurement matrix
% -  u: measured vector
% -  tol : tolerance for approximation between successive solutions. 
% e.g. [A,y] = randmodu(x,20)
% e.g. z = cosamp(A,y,1,1e-5,20)
%------------------------------------------------------------------------------

% Unpack inputs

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

% Generate A
if isfield(params, 'A')
    A = params.A;
    Ah = params.Ah; % for a better runtime, do it once
    % AhA = params.AhA;
    pinvA = params.pinvA;
    diagAhA = params.diagAhA;
else % default is FFT
    A           = exp( 1i*2*pi*t*f_grid_Hz );
    Ah = A';
    pinvA = pinv(A);
    diagAhA = diag(Ah*A);
end

A = NormalizeMatrixColumns(A);
Ah = A';
pinvA = pinv(A);
diagAhA = diag(Ah * A);

Phi = A;
u = y;
K = params.cosamp.K;
tol = params.cosamp.tol;
maxiterations = params.cosamp.maxiterations;

% Initialization
z = zeros(size(Phi,2),1); %size(z) = N*1
v = u;
t = 1; 
numericalprecision = 1e-12;
T = [];
while (t <= maxiterations) && (norm(v)/norm(u) > tol) 
    y = abs(Phi'*v);
    [vals,z] = sort(y,'descend');
    Omega = find(y >= vals(min(2*K, length(vals))) & y > numericalprecision);
    T = union(Omega,T);
    b = pinv(Phi(:,T))*u;
    [vals,z] = sort(abs(b),'descend');
    K_indices = (abs(b) >= vals(K) & abs(b) > numericalprecision);
    T = T(K_indices);
    z = zeros(size(Phi,2),1);
    b = b(K_indices);
    z(T) = b;
    v = u - Phi(:,T)*b;
    t = t+1;
end

% Pack Results
%% Pack results
res.x       = z;
res.p       = abs(res.x).^2;

p_dB = pow2db(res.p);

res.f_grid_Hz = f_grid_Hz;
[~, est_peak_freqs_idx] = findpeaks(res.p);
res.peak_est_freqs = f_grid_Hz(est_peak_freqs_idx);
nonzero_freq_th_dB = params.truncate_thresholds.nonzero_freq_th_dB;
nonzero_freqs_idx = p_dB >= nonzero_freq_th_dB;
res.nonzero_est_freqs = f_grid_Hz(nonzero_freqs_idx);
