function [LFM_sig] = CreateLFMSignal(f0, f1, L)
% f0 and f1 are normalized to (-1/2, 1/2) range (assuming fs = 1Hz)
% L is signal length

DEBUG_PLOT = true;

t = 0 : (L - 1);
phi_t = 2 * pi * f0 * t + pi / L * (f1 - f0) * t.^2;
LFM_sig = exp(1i * phi_t);

if DEBUG_PLOT
    UPSAMPLE_FOR_PLOT = 4;
    t_for_plot = (0 : (L * UPSAMPLE_FOR_PLOT - 1)) / UPSAMPLE_FOR_PLOT;
    LFM_sig_for_plot = resample(LFM_sig, UPSAMPLE_FOR_PLOT, 1);
    figure;
    ax1 = subplot(2, 1, 1);
    plot(t_for_plot, real(LFM_sig_for_plot));
    xlabel('Time [samples]'); ylabel('Re(LFM)');
    grid minor;
    title('Real Part of LFM Signal');
    ax2 = subplot(2, 1, 2);
    plot(t_for_plot, imag(LFM_sig_for_plot));
    xlabel('Time [samples]'); ylabel('Im(LFM)');
    grid minor;
    title('Imaginary Part of LFM Signal');
    linkaxes([ax1, ax2]);
    MySpectrogram(LFM_sig, 1, 1 / 1024, 'Spectrogram of LFM Signal');
end

end

