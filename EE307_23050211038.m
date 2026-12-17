%% EE307 MATLAB DSP Project: Filter Design
% Student ID          : 23050211038 (Assignment #60)
% Assigned Filter Type: Chebyshev Type I
% Assigned Model      : Mini-Circuits SIF-40+
%
% NOTE: All frequencies are expressed in MHz (scaled unit) throughout this
% script to avoid numerical problems. Consequently:
%   - Frequency f is in MHz
%   - Angular frequency w = 2*pi*f is in rad/us
%   - Time t is in microseconds (us), and group delay is converted to ns.

clear; close all; clc;

%% ========================================================================
%  STEP 0: Specification from the Datasheet
%  Source: Mini-Circuits SIF-40+ Coaxial Bandpass Filter Datasheet
%          (REV. C, M151107), Page 1, Table:
%          "Bandpass Filter Electrical Specifications"
%          - Passband (loss < 1 dB)        : 35 - 49 MHz
%          - Stopbands (loss > 10 dB)      : 10 & 168 MHz (closest to passband)
%          - Stopbands (loss > 20 dB)      : 2.6 & 300 MHz
%  ========================================================================

fp1 = 35;       % Lower passband edge (MHz)
fp2 = 49;       % Upper passband edge (MHz)
Ap  = 1;        % Maximum passband attenuation / insertion loss (dB)

fs1 = 10;       % Lower stopband edge closest to passband (MHz)
fs2 = 168;      % Upper stopband edge closest to passband (MHz)
As  = 10;       % Minimum stopband attenuation at fs1 & fs2 (dB)

Fs  = fs2;      % Reference frequency Fs = fs2 (MHz)

fprintf('====================================================================\n');
fprintf('  EE307 DSP Project - Filter Design (Assignment #60)\n');
fprintf('  Student ID : 23050211038\n');
fprintf('  Model      : Mini-Circuits SIF-40+ | Filter Type: Chebyshev I\n');
fprintf('====================================================================\n\n');

fprintf('--- STEP 0: Extracted Datasheet Specifications ---\n');
fprintf('  Passband edges (fp1, fp2)      : %.2f MHz, %.2f MHz\n', fp1, fp2);
fprintf('  Max passband attenuation (Ap)  : %.2f dB\n', Ap);
fprintf('  Stopband edges (fs1, fs2)      : %.2f MHz, %.2f MHz\n', fs1, fs2);
fprintf('  Min stopband attenuation (As)  : %.2f dB\n', As);
fprintf('  Reference frequency (Fs = fs2) : %.2f MHz\n\n', Fs);

%% ========================================================================
%  PART 1: Analog Filter Design
%  ========================================================================

% --- (a) Compute and print the minimum filter order ---
Wp = 2 * pi * [fp1, fp2];   % Passband edges in rad/us
Ws = 2 * pi * [fs1, fs2];   % Stopband edges in rad/us

[N_proto, Wn] = cheb1ord(Wp, Ws, Ap, As, 's');
N_bp = 2 * N_proto;         % Bandpass transformation doubles prototype order

fprintf('--- PART 1(a): Minimum Analog Filter Order (Chebyshev I) ---\n');
fprintf('  Lowpass prototype order N (from cheb1ord) : %d\n', N_proto);
fprintf('  Total analog bandpass filter order (2*N)  : %d\n', N_bp);
fprintf('  Natural passband edges Wn / (2*pi)        : [%.2f, %.2f] MHz\n\n', ...
        Wn(1)/(2*pi), Wn(2)/(2*pi));

% Design the analog Chebyshev Type I bandpass filter in both ZPK and TF forms
[z, p, k] = cheby1(N_proto, Ap, Wn, 'bandpass', 's');
[b, a]    = cheby1(N_proto, Ap, Wn, 'bandpass', 's');

% --- (b) Compute magnitude response in dB for 0 < f < 2*Fs ---
N_f = 8000;
f   = linspace(0.05, 2 * Fs, N_f);   % Strictly inside 0 < f < 2*Fs (MHz)

% Use f_freqs for order < 10; use ZPK form if total order >= 10
if N_bp < 10
    H_analog = f_freqs(b, a, f);
else
    H_analog = f_freqs_zpk(z, p, k, f);
end
mag_analog_dB = 20 * log10(abs(H_analog));

% --- (c) Plot magnitude response with shaded design specification regions ---
y_min = -60;
y_max = 5;

fig1 = figure('Name', 'Part 1(b)-(c): Analog Filter Magnitude Response', ...
              'Color', 'w', 'Position', [100, 100, 860, 520]);
hold on;

% Shaded forbidden regions using fill:
% 1) Lower stopband forbidden region: 0 <= f <= fs1, |H|_dB > -As
fill([0, fs1, fs1, 0], [-As, -As, y_max, y_max], [1.0, 0.75, 0.75], ...
     'FaceAlpha', 0.45, 'EdgeColor', [0.85, 0.3, 0.3], 'LineStyle', '--', ...
     'DisplayName', 'Forbidden Specification Regions');

% 2) Passband forbidden region: fp1 <= f <= fp2, |H|_dB < -Ap
fill([fp1, fp2, fp2, fp1], [y_min, y_min, -Ap, -Ap], [1.0, 0.75, 0.75], ...
     'FaceAlpha', 0.45, 'EdgeColor', [0.85, 0.3, 0.3], 'LineStyle', '--', ...
     'HandleVisibility', 'off');

% 3) Upper stopband forbidden region: fs2 <= f <= 2*Fs, |H|_dB > -As
fill([fs2, 2*Fs, 2*Fs, fs2], [-As, -As, y_max, y_max], [1.0, 0.75, 0.75], ...
     'FaceAlpha', 0.45, 'EdgeColor', [0.85, 0.3, 0.3], 'LineStyle', '--', ...
     'HandleVisibility', 'off');

% Plot analog magnitude response
plot(f, mag_analog_dB, 'b-', 'LineWidth', 2.0, ...
     'DisplayName', sprintf('Analog Chebyshev I (2N = %d)', N_bp));

% Mark key specification corner points
plot([fs1, fp1, fp2, fs2], [-As, -Ap, -Ap, -As], 'ko', ...
     'MarkerFaceColor', 'y', 'MarkerSize', 6, ...
     'DisplayName', 'Spec Corner Points');

xlim([0, 2 * Fs]);
ylim([y_min, y_max]);
grid on; box on;
xlabel('Frequency, f (MHz)', 'FontWeight', 'bold');
ylabel('Magnitude, |H(j2\pif)| (dB)', 'FontWeight', 'bold');
title(sprintf('Part 1(b)-(c): Analog Chebyshev I Bandpass Filter (SIF-40+, Order 2N = %d)', N_bp));
legend('Location', 'southwest');
hold off;
save_fig_png(fig1, 'fig1.png');

%% ========================================================================
%  PART 2: Analysis
%  ========================================================================

% --- (d) Unwrapped phase response and group delay over the passband ---
f_pb = linspace(fp1, fp2, 2000);       % Passband frequency grid (MHz)
w_pb = 2 * pi * f_pb;                  % Angular frequency (rad/us)

if N_bp < 10
    H_pb = f_freqs(b, a, f_pb);
else
    H_pb = f_freqs_zpk(z, p, k, f_pb);
end

phase_pb_rad = unwrap(angle(H_pb));    % Unwrapped phase (radians)
dw           = w_pb(2) - w_pb(1);      % Uniform angular step (rad/us)
tau_g_us     = -gradient(phase_pb_rad, dw); % Group delay in us
tau_g_ns     = tau_g_us * 1000;        % Group delay in ns

gd_min_ns = min(tau_g_ns);
gd_max_ns = max(tau_g_ns);
gd_var_ns = gd_max_ns - gd_min_ns;

fprintf('--- PART 2(d): Passband Group Delay Analysis ---\n');
fprintf('  Minimum passband group delay        : %.4f ns (%.6f us)\n', gd_min_ns, gd_min_ns/1000);
fprintf('  Maximum passband group delay        : %.4f ns (%.6f us)\n', gd_max_ns, gd_max_ns/1000);
fprintf('  Max group-delay variation (passband): %.4f ns (%.6f us)\n\n', gd_var_ns, gd_var_ns/1000);

fig2 = figure('Name', 'Part 2(d): Passband Phase & Group Delay', ...
              'Color', 'w', 'Position', [130, 130, 860, 580]);

subplot(2, 1, 1);
plot(f_pb, phase_pb_rad, 'b-', 'LineWidth', 1.8);
grid on; box on;
xlim([fp1, fp2]);
xlabel('Frequency, f (MHz)', 'FontWeight', 'bold');
ylabel('Unwrapped Phase (rad)', 'FontWeight', 'bold');
title('Part 2(d): Analog Chebyshev I Unwrapped Phase Response over Passband');

subplot(2, 1, 2);
plot(f_pb, tau_g_ns, 'r-', 'LineWidth', 1.8, 'DisplayName', '\tau_g(f)');
hold on;
plot([fp1, fp2], [gd_max_ns, gd_max_ns], 'k--', 'HandleVisibility', 'off');
plot([fp1, fp2], [gd_min_ns, gd_min_ns], 'k--', 'HandleVisibility', 'off');
hold off;
grid on; box on;
xlim([fp1, fp2]);
xlabel('Frequency, f (MHz)', 'FontWeight', 'bold');
ylabel('Group Delay, \tau_g (ns)', 'FontWeight', 'bold');
title(sprintf('Passband Group Delay (Max Variation = %.4f ns)', gd_var_ns));
legend('Location', 'northeast');
save_fig_png(fig2, 'fig2.png');

% --- (e) Pole-zero plot and filter-type commentary ---
fig3 = figure('Name', 'Part 2(e): Analog S-Plane Pole-Zero Plot', ...
              'Color', 'w', 'Position', [160, 160, 720, 540]);
hold on;

% Coordinate axes (sigma = 0 and jw = 0)
max_re = max(abs([real(p); real(z); 10])) * 1.35;
max_im = max(abs([imag(p); imag(z); 10])) * 1.25;
plot([-max_re, max_re], [0, 0], 'k-', 'LineWidth', 0.8, 'HandleVisibility', 'off');
plot([0, 0], [-max_im, max_im], 'k-', 'LineWidth', 0.8, 'HandleVisibility', 'off');

% Plot zeros and poles
plot(real(z), imag(z), 'bo', 'MarkerSize', 10, 'LineWidth', 2.0, ...
     'DisplayName', sprintf('Zeros (%d finite at s = 0)', length(z)));
plot(real(p), imag(p), 'rx', 'MarkerSize', 11, 'LineWidth', 2.2, ...
     'DisplayName', sprintf('Poles (%d in LHP)', length(p)));

xlim([-max_re, max_re * 0.45]);
ylim([-max_im, max_im]);
grid on; box on;
xlabel('Real Part, \sigma (rad/\mus)', 'FontWeight', 'bold');
ylabel('Imaginary Part, j\Omega (rad/\mus)', 'FontWeight', 'bold');
title('Part 2(e): Analog Filter Pole-Zero Plot in the s-Plane');
legend('Location', 'northeast');
hold off;
save_fig_png(fig3, 'fig3.png');

fprintf('--- PART 2(e): Analog Poles, Zeros, and Filter-Type Commentary ---\n');
fprintf('  Finite s-plane zeros (rad/us):\n');
for idx = 1:length(z)
    fprintf('    z(%d) = %+10.4f %+10.4fj\n', idx, real(z(idx)), imag(z(idx)));
end
fprintf('  s-plane poles (rad/us):\n');
for idx = 1:length(p)
    fprintf('    p(%d) = %+10.4f %+10.4fj  (|Im|/(2*pi) = %.2f MHz)\n', ...
            idx, real(p(idx)), imag(p(idx)), abs(imag(p(idx)))/(2*pi));
end
fprintf(['  Commentary:\n', ...
         '    1) All poles lie strictly in the open left-half s-plane (Re(p) < 0),\n', ...
         '       confirming a causal and stable analog filter, placed near +/-j*2*pi*f0.\n', ...
         '    2) A Chebyshev Type I lowpass prototype is an all-pole filter (all N zeros\n', ...
         '       at s = inf). Under the lowpass-to-bandpass transformation, each zero at\n', ...
         '       s_LP = inf maps to one zero at s = 0 (DC rejection) and one at s = inf.\n', ...
         '    3) Unlike Chebyshev II or Elliptic filters, there are NO finite nonzero\n', ...
         '       transmission zeros on the jw-axis, producing a monotonic stopband and\n', ...
         '       equiripple passband characteristic of Chebyshev Type I filters.\n\n']);

% --- (f) Actual passband & stopband attenuations and margins table ---
% Evaluate accurately at band edges and across dense grids in each band
f_sb1_grid = linspace(0.05, fs1, 2000);
f_sb2_grid = linspace(fs2, 2*Fs, 2000);

if N_bp < 10
    atten_pb_grid  = -20 * log10(abs(f_freqs(b, a, f_pb)));
    atten_sb1_grid = -20 * log10(abs(f_freqs(b, a, f_sb1_grid)));
    atten_sb2_grid = -20 * log10(abs(f_freqs(b, a, f_sb2_grid)));
else
    atten_pb_grid  = -20 * log10(abs(f_freqs_zpk(z, p, k, f_pb)));
    atten_sb1_grid = -20 * log10(abs(f_freqs_zpk(z, p, k, f_sb1_grid)));
    atten_sb2_grid = -20 * log10(abs(f_freqs_zpk(z, p, k, f_sb2_grid)));
end

Ap_actual      = max(atten_pb_grid);
As_low_actual  = min(atten_sb1_grid);
As_high_actual = min(atten_sb2_grid);
As_actual      = min(As_low_actual, As_high_actual);

margin_pb      = Ap - Ap_actual;          % Positive/zero => meets Ap
if abs(margin_pb) < 1e-12, margin_pb = 0; end
margin_sb_low  = As_low_actual - As;      % Positive/zero => meets As
margin_sb_high = As_high_actual - As;     % Positive/zero => meets As
margin_sb_all  = As_actual - As;

fprintf('--- PART 2(f): Analog Filter Specification Verification Table ---\n');
fprintf('  %-28s | %-12s | %-12s | %-12s\n', ...
        'Band / Metric', 'Spec (dB)', 'Actual (dB)', 'Margin (dB)');
fprintf('  %s\n', repmat('-', 1, 73));
fprintf('  %-28s | <= %-9.4f | %-12.4f | %+12.4f\n', ...
        'Passband Max Atten (35-49)', Ap, Ap_actual, margin_pb);
fprintf('  %-28s | >= %-9.4f | %-12.4f | %+12.4f\n', ...
        'Lower Stopband Min (<=10)', As, As_low_actual, margin_sb_low);
fprintf('  %-28s | >= %-9.4f | %-12.4f | %+12.4f\n', ...
        'Upper Stopband Min (>=168)', As, As_high_actual, margin_sb_high);
fprintf('  %-28s | >= %-9.4f | %-12.4f | %+12.4f\n\n', ...
        'Overall Stopband Min Atten', As, As_actual, margin_sb_all);

%% ========================================================================
%  PART 3: Digital Implementation
%  ========================================================================

% --- (g) Bilinear transformation with prewarping at f0 = sqrt(fp1*fp2) ---
fsamp = 4 * Fs;               % Sampling frequency = 4*Fs = 672 MHz
f0    = sqrt(fp1 * fp2);      % Geometric center frequency (MHz)

% Note: In MATLAB bilinear(z,p,k,fs,fp), z and p are in rad/unit-time (rad/us)
% while fs (fsamp) and prewarp frequency fp (f0) are in cycles/unit-time (MHz).
[zd, pd, kd] = bilinear(z, p, k, fsamp, f0);

% Single-output zp2sos embeds overall gain kd into the first SOS section
sos = zp2sos(zd, pd, kd);

fprintf('--- PART 3(g): Digital Filter via Bilinear Transform (Prewarped at f0) ---\n');
fprintf('  Sampling frequency (fsamp = 4*Fs) : %.2f MHz\n', fsamp);
fprintf('  Prewarping center frequency (f0)  : %.4f MHz\n', f0);
fprintf('  Digital Zeros (zd)                : [%.4f; %.4f]\n', zd(1), zd(2));
fprintf('  Second-Order Sections (SOS) Matrix [b0 b1 b2 a0 a1 a2]:\n');
disp(sos);

% --- (h) Plot analog & digital magnitude responses and check specs ---
% Note: Because N_bp = 2 gives a 1x6 SOS matrix (a single row vector),
% calling freqz(sos, f, fsamp) directly would trigger MATLAB's freqz(b,a,n)
% vector overload. Using sos_freq_resp evaluates any Lx6 SOS matrix cleanly.
Hd_plot = sos_freq_resp(sos, f, fsamp);
mag_digital_dB = 20 * log10(abs(Hd_plot));

fig4 = figure('Name', 'Part 3(h): Analog vs Digital Magnitude Response', ...
              'Color', 'w', 'Position', [190, 190, 860, 520]);
hold on;

% Shaded specification regions as in (c)
fill([0, fs1, fs1, 0], [-As, -As, y_max, y_max], [1.0, 0.75, 0.75], ...
     'FaceAlpha', 0.45, 'EdgeColor', [0.85, 0.3, 0.3], 'LineStyle', '--', ...
     'DisplayName', 'Forbidden Specification Regions');
fill([fp1, fp2, fp2, fp1], [y_min, y_min, -Ap, -Ap], [1.0, 0.75, 0.75], ...
     'FaceAlpha', 0.45, 'EdgeColor', [0.85, 0.3, 0.3], 'LineStyle', '--', ...
     'HandleVisibility', 'off');
fill([fs2, 2*Fs, 2*Fs, fs2], [-As, -As, y_max, y_max], [1.0, 0.75, 0.75], ...
     'FaceAlpha', 0.45, 'EdgeColor', [0.85, 0.3, 0.3], 'LineStyle', '--', ...
     'HandleVisibility', 'off');

plot(f, mag_analog_dB, 'b-', 'LineWidth', 2.0, ...
     'DisplayName', 'Analog Chebyshev I');
plot(f, mag_digital_dB, 'r--', 'LineWidth', 2.0, ...
     'DisplayName', 'Digital IIR (Bilinear, Prewarped at f_0)');

xlim([0, 2 * Fs]);
ylim([y_min, y_max]);
grid on; box on;
xlabel('Frequency, f (MHz)', 'FontWeight', 'bold');
ylabel('Magnitude (dB)', 'FontWeight', 'bold');
title('Part 3(h): Analog vs. Digital Magnitude Response (0 to f_{samp}/2 = 2F_s)');
legend('Location', 'southwest');
hold off;
save_fig_png(fig4, 'fig4.png');

% Evaluate digital filter exactly at critical frequencies and bands
Hd_pb    = sos_freq_resp(sos, f_pb, fsamp);
Hd_sb1   = sos_freq_resp(sos, f_sb1_grid, fsamp);
Hd_sb2   = sos_freq_resp(sos, linspace(fs2, fsamp/2 - 0.05, 2000), fsamp);
Hd_edges = sos_freq_resp(sos, [fs1, fp1, f0, fp2, fs2], fsamp);
atten_dig_edges = -20 * log10(abs(Hd_edges));

Ap_dig_actual = max(-20 * log10(abs(Hd_pb)));
As_dig_low    = min(-20 * log10(abs(Hd_sb1)));
As_dig_high   = min(-20 * log10(abs(Hd_sb2)));
As_dig_actual = min(As_dig_low, As_dig_high);

meets_pb = (Ap_dig_actual <= Ap + 1e-6);
meets_sb = (As_dig_actual >= As - 1e-6);

fprintf('--- PART 3(h): Digital Filter Specification Check & Warping Analysis ---\n');
fprintf('  Digital attenuation at f0  (%.2f MHz) : %.4f dB (exact match via prewarping)\n', f0, atten_dig_edges(3));
fprintf('  Digital attenuation at fp1 (%.2f MHz) : %.4f dB (Spec <= %.2f dB)\n', fp1, atten_dig_edges(2), Ap);
fprintf('  Digital attenuation at fp2 (%.2f MHz) : %.4f dB (Spec <= %.2f dB)\n', fp2, atten_dig_edges(4), Ap);
fprintf('  Digital attenuation at fs1 (%.2f MHz) : %.4f dB (Spec >= %.2f dB)\n', fs1, atten_dig_edges(1), As);
fprintf('  Digital attenuation at fs2 (%.2f MHz) : %.4f dB (Spec >= %.2f dB)\n', fs2, atten_dig_edges(5), As);
if meets_pb && meets_sb
    fprintf('  Result: Digital filter MEETS all passband and stopband specifications.\n');
else
    fprintf(['  Result: Stopband specification is easily MET (min %.4f dB >= %.2f dB),\n', ...
             '          but maximum passband attenuation reaches %.4f dB (> %.2f dB by %.4f dB)\n', ...
             '          at the passband edges because prewarping was applied ONLY at f0.\n'], ...
            As_dig_actual, As, Ap_dig_actual, Ap, Ap_dig_actual - Ap);
end
fprintf(['  Explanation of differences near Fs (= 168 MHz) and fsamp/2 (= 336 MHz):\n', ...
         '    Bilinear transform maps analog frequency Omega = k*tan(pi*f/fsamp).\n', ...
         '    As f approaches Fs (fsamp/4) and Nyquist (fsamp/2 = 2*Fs), tan(pi*f/fsamp)\n', ...
         '    grows nonlinearly toward infinity (frequency compression / warping).\n', ...
         '    This compresses the entire infinite analog stopband [Omega -> inf] into\n', ...
         '    [0, fsamp/2] and maps the analog zero at s = inf to z = -1 (f = 2*Fs),\n', ...
         '    giving %.2f dB attenuation at Fs (vs. %.2f dB analog) and -> -inf dB at 2*Fs.\n\n'], ...
        atten_dig_edges(5), As_high_actual);

% --- (i) Multi-tone test signal filtering and FFT spectral analysis ---
N_samp = 8192;                          % >= 4096 samples as required
n_idx  = (0:N_samp-1).';                % Column vector of sample indices
t_us   = n_idx / fsamp;                 % Sample times (us)

% Generate three equal-amplitude (unit-amplitude) sinusoids at f0, fs1, fs2
A_tone = 1.0;
x = A_tone * cos(2*pi*f0*t_us) + ...
    A_tone * cos(2*pi*fs1*t_us) + ...
    A_tone * cos(2*pi*fs2*t_us);

% Filter the test signal using second-order sections
y = sosfilt(sos, x);

% Compute single-sided amplitude spectra in dB using FFT
% A Hann window (normalized by its coherent gain) + zero-padded FFT avoids
% scalloping loss for off-bin frequencies (f0 and fs1) while placing 1.0-amp
% sinusoids at 0 dB.
win     = 0.5 * (1 - cos(2*pi*n_idx / (N_samp - 1)));
cg      = sum(win) / 2;                 % Single-sided coherent gain
N_fft   = 65536;                        % High-resolution FFT length
X_fft   = fft(x .* win, N_fft);
Y_fft   = fft(y .* win, N_fft);

half_idx = 1:(N_fft/2 + 1);
f_fft    = ((half_idx - 1) * fsamp / N_fft).';

X_mag_dB = 20 * log10(max(abs(X_fft(half_idx)) / cg, 1e-12));
Y_mag_dB = 20 * log10(max(abs(Y_fft(half_idx)) / cg, 1e-12));

% Measure peak input/output levels (dB) around each tone frequency
tone_freqs = [fs1, f0, fs2];
tone_names = {'fs1 (Lower Stopband)', 'f0  (Passband Center)', 'fs2 (Upper Stopband)'};
in_peak_dB  = zeros(1, 3);
out_peak_dB = zeros(1, 3);

for idx = 1:3
    mask_tone = abs(f_fft - tone_freqs(idx)) <= 1.0; % +/- 1 MHz search window
    in_peak_dB(idx)  = max(X_mag_dB(mask_tone));
    out_peak_dB(idx) = max(Y_mag_dB(mask_tone));
end

meas_atten_dB  = in_peak_dB - out_peak_dB;
theo_Hd_tones  = sos_freq_resp(sos, tone_freqs, fsamp);
theo_atten_dB  = -20 * log10(abs(theo_Hd_tones));

fprintf('--- PART 3(i): Three-Tone SOS Filtering & FFT Attenuation Comparison ---\n');
fprintf('  Signal length: %d samples at fsamp = %.2f MHz (FFT size = %d)\n', ...
        N_samp, fsamp, N_fft);
fprintf('  %-22s | %-9s | %-11s | %-11s | %-10s\n', ...
        'Tone', 'Freq(MHz)', 'FFT Att(dB)', '|Hd| Att(dB)', 'Diff (dB)');
fprintf('  %s\n', repmat('-', 1, 75));
for idx = 1:3
    fprintf('  %-22s | %9.4f | %11.4f | %11.4f | %10.5f\n', ...
            tone_names{idx}, tone_freqs(idx), meas_atten_dB(idx), ...
            theo_atten_dB(idx), abs(meas_atten_dB(idx) - theo_atten_dB(idx)));
end
fprintf('\n');

% Plot input and output FFT spectra in dB
fig5 = figure('Name', 'Part 3(i): Input and Output Signal Spectra (FFT)', ...
              'Color', 'w', 'Position', [220, 220, 860, 580]);

subplot(2, 1, 1);
plot(f_fft, X_mag_dB, 'b-', 'LineWidth', 1.3, 'DisplayName', 'Input Spectrum |X(f)|');
hold on;
plot(tone_freqs, in_peak_dB, 'ko', 'MarkerFaceColor', 'c', 'MarkerSize', 6, ...
     'DisplayName', 'Input Tone Peaks (0 dB)');
hold off;
xlim([0, fsamp/2]);
ylim([-100, 10]);
grid on; box on;
xlabel('Frequency, f (MHz)', 'FontWeight', 'bold');
ylabel('Magnitude (dB)', 'FontWeight', 'bold');
title(sprintf('Part 3(i): Input Signal FFT Spectrum (Tones at f_{s1}=%.0f, f_0=%.2f, f_{s2}=%.0f MHz)', ...
      fs1, f0, fs2));
legend('Location', 'northeast');

subplot(2, 1, 2);
plot(f_fft, Y_mag_dB, 'r-', 'LineWidth', 1.3, 'DisplayName', 'Output Spectrum |Y(f)|');
hold on;
plot(f, mag_digital_dB, 'k--', 'LineWidth', 1.1, ...
     'DisplayName', 'Digital Filter |H_d(e^{j\omega})|');
plot(tone_freqs, out_peak_dB, 'ko', 'MarkerFaceColor', 'y', 'MarkerSize', 6, ...
     'DisplayName', 'Filtered Tone Peaks');
hold off;
xlim([0, fsamp/2]);
ylim([-100, 10]);
grid on; box on;
xlabel('Frequency, f (MHz)', 'FontWeight', 'bold');
ylabel('Magnitude (dB)', 'FontWeight', 'bold');
title('Filtered Output Signal FFT Spectrum via sosfilt vs. Digital Filter Response');
legend('Location', 'northeast');
save_fig_png(fig5, 'fig5.png');

%% ========================================================================
%  LOCAL HELPER FUNCTIONS
%  ========================================================================

function H = f_freqs(b, a, f)
% Analog frequency response at frequencies f (in MHz)
% b, a : numerator and denominator polynomials; f : frequency vector
    H = freqs(b, a, 2 * pi * f);
end

function H = f_freqs_zpk(z, p, k, f)
% Zero-pole-gain analog frequency response evaluation for high-order filters
% (order >= 10) to avoid polynomial coefficient numerical issues.
    s = 1j * 2 * pi * f;
    H = k * ones(size(s));
    for iz = 1:length(z)
        H = H .* (s - z(iz));
    end
    for ip = 1:length(p)
        H = H ./ (s - p(ip));
    end
end

function Hd = sos_freq_resp(sos, f, fsamp)
% Evaluate exact complex frequency response of an Lx6 SOS matrix at
% frequencies f (works for both 1x6 single-section and multi-section SOS)
    z_inv = exp(-1j * 2 * pi * f / fsamp);
    Hd = ones(size(f));
    for m = 1:size(sos, 1)
        bm  = sos(m, 1:3);
        am  = sos(m, 4:6);
        num = bm(1) + bm(2) * z_inv + bm(3) * (z_inv .^ 2);
        den = am(1) + am(2) * z_inv + am(3) * (z_inv .^ 2);
        Hd  = Hd .* (num ./ den);
    end
end

function save_fig_png(fig_handle, filename)
% Enforce clean light-theme styling (even if MATLAB runs in Dark Mode)
% and automatically save figure as a 300-DPI PNG across all MATLAB versions
    if exist('theme', 'file') == 2
        try
            theme(fig_handle, 'light');
        catch
        end
    end
    set(fig_handle, 'Color', 'w');
    ax_list = findall(fig_handle, 'Type', 'axes');
    for k = 1:length(ax_list)
        set(ax_list(k), 'Color', 'w', 'XColor', 'k', 'YColor', 'k', ...
            'GridColor', [0.75, 0.75, 0.75], 'GridAlpha', 0.6);
        set(get(ax_list(k), 'Title'),  'Color', 'k');
        set(get(ax_list(k), 'XLabel'), 'Color', 'k');
        set(get(ax_list(k), 'YLabel'), 'Color', 'k');
    end
    leg_list = findall(fig_handle, 'Type', 'Legend');
    for k = 1:length(leg_list)
        set(leg_list(k), 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.3, 0.3, 0.3]);
    end
    drawnow;

    if exist('exportgraphics', 'file') == 2
        exportgraphics(fig_handle, filename, 'Resolution', 300, 'BackgroundColor', 'white');
    else
        set(fig_handle, 'PaperPositionMode', 'auto');
        print(fig_handle, filename, '-dpng', '-r300');
    end
    fprintf('  [Saved figure: %s]\n', filename);
end
