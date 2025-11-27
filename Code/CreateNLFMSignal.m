function [NLFM_sig] = CreateNLFMSignal(f0, f1, L)
% f0 and f1 are normalized to (-1/2, 1/2) range (assuming fs = 1Hz)
% L is signal length

DEBUG_PLOT = 1;

t = 0 : (L - 1);
k = (f1 / f0) ^ (1 / L);
phi_t = 2 * pi * f0 * (k.^t - 1) / log(k);
NLFM_sig = exp(1i * phi_t);

if DEBUG_PLOT
    UPSAMPLE_FOR_PLOT = 4;
    t_for_plot = (0 : (L * UPSAMPLE_FOR_PLOT - 1)) / UPSAMPLE_FOR_PLOT;
    NLFM_sig_for_plot = resample(NLFM_sig, UPSAMPLE_FOR_PLOT, 1);
    figure;
    ax1 = subplot(2, 1, 1);
    plot(t_for_plot, real(NLFM_sig_for_plot));
    xlabel('Time [samples]'); ylabel('Re(NLFM)');
    grid minor;
    title('Real Part of NLFM (Exponential Chirp) Signal');
    ax2 = subplot(2, 1, 2);
    plot(t_for_plot, imag(NLFM_sig_for_plot));
    xlabel('Time [samples]'); ylabel('Im(NLFM)');
    grid minor;
    title('Imaginary Part of NLFM (Exponential Chirp) Signal');
    linkaxes([ax1, ax2]);
    MySpectrogram(NLFM_sig, 1, 1 / 1024, 'Spectrogram of NLFM Signal');
end

end

