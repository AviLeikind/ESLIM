%% SLIM radar example
% close all; clearvars; clc;
Mt = 5; % number of transmitting antennas, configurable
Mr = 5; % number of receiving antennas, configurable
L = 32; % signal sequence length, configurable
Nd = 11; % number of doppler bins, configurable
Nr = 12; % number of range bins, configurable
Na = 61; % number of angle bins, configurable
lambda0 = 1; % wavelength [m], configurable
delta_t = 2.5 * lambda0; % Tx ULA spacing, configurable
delta_r = 0.5 * lambda0; % Rx ULA spacing, configurable

phi_d = linspace(-25, 25, Nd); % Doppler's grid, configurable
theta_a = linspace(-pi/6, pi/6, Na); % Angle's grid, configurable

%% % COMPLEX REFLECTION COEFFICIENTS (GT)
alpha_rad = zeros(Nr, Na, Nd); % 1st dim - range, 2nd dim - angle, 3rd dim - doppler
alpha_rad(2, 34, 7) = 1; 
alpha_rad(11, 34, 7) = 1; 

%% cont.
% S = GenerateSequenceSetWithCAN(L, Mt).'; % GOOD CORRELATION PROPERTIES WITH CAN ALGORITHM
S = repmat(CreateLFMSignal(0.01, 0.4, L), Mt, 1); % LFM signal from each antenna 
% loadedSig = load('..\Vars\RadarSig_CAN_N32_M5.mat');
% loadedSig = load('..\Vars\RadarSig_CAN_N64_M5.mat');
% loadedSig = load('..\Vars\RadarSig_WeCAN_N32_M5_P13.mat');
% loadedSig = load('..\Vars\RadarSig_WeCAN_N64_M5_P13.mat');
if ~exist('S', 'var') % if loaded signal
    loadedSig.X(:, Mt + 1 : end) = [];
    S = loadedSig.X.';
    L = size(S, 2);
end

wd = phi_d * pi / 180 / L;
theta_wd = exp(1i*bsxfun(@times, (0:(L-1)), wd.')); % each row is for different wd, each column is for different times

S_repmat = repmat(S, 1, 1, Nd); % 1st dim - Tx ant., 2nd dim - time, 3rd dim - doppler
theta_wd_repmat = repmat(theta_wd, 1, 1, Mt); % 1st dim - doppler, 2nd dim - time, 3rd dim - Tx ant.
theta_wd_repmat_permute = permute(theta_wd_repmat, [3 2 1]); % 1st dim - Tx ant., 2nd dim - time, 3rd dim - doppler

Sd = S_repmat .* theta_wd_repmat_permute; % 1st dim - Tx ant., 2nd dim - time, 3rd dim - doppler
zero_pad_for_range = zeros(Mt, Nr-1, Nd); % 1st dim - Tx ant., 2nd dim - time, 3rd dim - doppler

Sd_tilda = cat(2, Sd, zero_pad_for_range); % 1st dim - Tx ant., 2nd dim - time, 3rd dim - doppler

a_a = exp(-1i*2*pi*delta_t / lambda0 * bsxfun(@times, sin(theta_a), (0:(Mt-1)).')); % 1st dim - Tx ant., 2nd dim - angle.
b_a = exp(-1i*2*pi*delta_r / lambda0 * bsxfun(@times, sin(theta_a), (0:(Mr-1)).')); % 1st dim - Rx ant., 2nd dim - angle

Jr = zeros(L+Nr-1, L+Nr-1, Nr); % 1st dim - time, 2nd dim - time, 3rd dim - range
Jr(:,:,1) = eye(L+Nr-1);
for range_idx = 2:Nr
    Jr(:,:,range_idx) = circshift(Jr(:,:,range_idx-1), 1, 2);
    Jr(:, 1, range_idx) = 0;
end

%% Construct Y
Y = zeros(Mr, L+Nr-1);
v_rad = zeros(Nr, Na, Nd, Mr*(L+Nr-1));
for r = 1:Nr
    for a = 1:Na
        for d = 1:Nd
            temp = b_a(:, a) * a_a(:, a).' * Sd_tilda(:, :, d) * Jr(:,:,r);
            Y = Y + alpha_rad(r,a,d) * temp;
            v_rad(r,a,d,:) = temp(:);
        end
    end
end
y = Y(:);
%% Construct A
A = zeros(Mr*(L+Nr-1), Nr*Na*Nd);
r = 1; a = 1; d = 1;
for col_idx = 1:size(A,2)
    A(:, col_idx) = v_rad(r,a,d,:);
    if d == Nd
        d = 1;
        if a == Na 
            a = 1;
            r = r + 1;
        else
            a = a + 1;
        end
    else
        d = d + 1;
    end
end

%% Prepare parameters for the upcoming code in 'main_ESLIM'
params.A = A;
params.Ah = A'; % calculate it once, to make simulation faster
params.AhA = A'*A; % same as above
params.invMatrixForFOCUSSmultByAh = (params.AhA + params.focuss.lambda * eye(size(params.Ah, 1))) \ params.Ah;
params.pinvA = pinv(A); % same as above
params.diagAhA = diag(params.AhA); % same as above
params.true_freqs = find(permute(alpha_rad, [3 2 1])); % misuse of the name, just to know where are the 1's
params.alpha_rad = alpha_rad;
params.g = alpha_rad(find(alpha_rad));
