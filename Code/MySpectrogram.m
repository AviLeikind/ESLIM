function [] = MySpectrogram(x, fs, fres, title_string)

% Spectrogram estimator and plotter
%   x - samples for which we wish to estimate spectrogram
%   fs - sampling frequency
%   fres - frequency resolution for spectrogram estimation
%   title_string - a string for the graph's title
% Note: if the signal is real, only positive frequencies will be plotted
%       if the signal is complex, both positive and negative freqs will be plotted

if nargin < 3 || isempty(fres)
    nfft = 1024;
else
    nfft = 2^ceil(log2(fs/fres));
end
N = nfft;
M = N/4;

x = x(:).';

xbuff = buffer(x, N, N-M);
win = hamming(N);

xbuff_win = bsxfun(@times, xbuff, win(:));
xfft = fftshift(fft(xbuff_win, nfft), 1);
S = real(xfft.*conj(xfft));

f = (-nfft/2 : nfft/2-1).' * fs/nfft;
t = (0:(size(S,2)-1)) * M / fs;

one_sided = isreal(x);
if one_sided
    S(f<0, :) = [];
    f(f<0) = [];
end
figure;
imagesc(t, f, 10*log10(S));
axis xy
xlabel('Time [samples]');
ylabel('Normalized Frequency');
if exist('title_string', 'var')
    title(title_string);
else
    title('My Spectrogram Plot');
end
colorbar;

end