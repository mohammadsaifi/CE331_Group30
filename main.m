%% CE 331 Project: Cleaning a Corrupted Voice Recording
% Group 01 - Members: Mohammad Alsaifi, ...
clear; close all; clc;

IDs = [20241502101 20241502037 20249504013]; % replace with your members' IDs
G = mod(sum(IDs), 99) + 1
fs = 16000;     % sampling rate (Hz) [standard]
T = 6;          % recording length (s) [standard]
r = 0.98;       % notch pole radius [standard]
M = 100;        % low-pass filter order [standard]
fc = 4000;      % low-pass cutoff (Hz) [standard]

if ~isfolder('figures')
    mkdir('figures');
end

tag = sprintf('group%02d', G);
cleanFile = fullfile('audio', [tag '_clean.wav']);

%% Step 1 - Record (only if the file does not exist yet)
if ~isfile(cleanFile)
    rec = audiorecorder(fs, 16, 1);
    disp('Recording... speak now');
    recordblocking(rec, T);
    disp('Done.');
    audiowrite(cleanFile, getaudiodata(rec), fs);
end
[s0, fsr] = audioread(cleanFile);
N0 = length(s0);
dur0 = N0 / fsr;
peak0 = max(abs(s0));
t0 = (0:N0-1) / fsr;

figure(1);
plot(t0, s0);
title('Clean Recording vs Time');
xlabel('Time (s)'); ylabel('Amplitude');
grid on;
exportgraphics(gcf, 'figures/fig1.png');

fprintf('\n--- TABLE 1: Recording Info ---\n');
fprintf('fs = %d Hz | Duration = %.2f s | N = %d | Peak = %.4f\n', fsr, dur0, N0, peak0);



%% Step 2 - Corrupt
makeCorrupted(cleanFile, G);
pause(1);
s = audioread(fullfile('audio', [tag '_reference.wav']));
x = audioread(fullfile('audio', [tag '_corrupted.wav']));
t = (0:length(s)-1) / fs;

% 50 ms zoom around the middle of the recording
midIdx = round(length(s)/2);
zoomSamples = round(0.05 * fs);
zIdx = midIdx : min(midIdx + zoomSamples - 1, length(s));

figure(2);
subplot(2,2,1); plot(t, s); title('Reference (Full)'); xlabel('Time (s)'); ylabel('Amplitude'); ylim([-0.8 0.8]); grid on;
subplot(2,2,2); plot(t, x); title('Corrupted (Full)'); xlabel('Time (s)'); ylabel('Amplitude'); ylim([-0.8 0.8]); grid on;
subplot(2,2,3); plot(t(zIdx), s(zIdx)); title('Reference (50 ms Zoom)'); xlabel('Time (s)'); ylabel('Amplitude'); ylim([-0.8 0.8]); grid on;
subplot(2,2,4); plot(t(zIdx), x(zIdx)); title('Corrupted (50 ms Zoom)'); xlabel('Time (s)'); ylabel('Amplitude'); ylim([-0.8 0.8]); grid on;
exportgraphics(gcf, 'figures/fig2.png');

%% Step 3 - Spectrum analysis
[f, S] = mySpectrum(s, fs);
[~, X] = mySpectrum(x, fs);

Xb = X;
Xb(f < 300 | f > 4000) = 0;
[pk1, k1] = max(Xb); f1 = f(k1);
Xb(abs(f - f1) < 20) = 0;
[pk2, k2] = max(Xb); f2 = f(k2);
if f1 > f2
    [f1, f2] = deal(f2, f1);
    [pk1, pk2] = deal(pk2, pk1);
end

E = cumsum(S.^2);
f95 = f(find(E >= 0.95 * E(end), 1));
df = fs / length(s);

figure(3);
subplot(2,1,1);
plot(f, 20*log10(S + eps), 'b', f, 20*log10(X + eps), 'r');
xline(f1, '--k', sprintf('f1 = %.1f Hz', f1));
xline(f2, '--k', sprintf('f2 = %.1f Hz', f2));
xlim([0 8000]);
title('Magnitude Spectra: Reference vs Corrupted');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
legend('Reference', 'Corrupted'); grid on;

subplot(2,2,3);
plot(f, 20*log10(X + eps), 'r');
xlim([f1-50 f1+50]);
title(sprintf('Zoom around f1 = %.1f Hz', f1));
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)'); grid on;

subplot(2,2,4);
plot(f, 20*log10(X + eps), 'r');
xlim([f2-50 f2+50]);
title(sprintf('Zoom around f2 = %.1f Hz', f2));
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)'); grid on;
exportgraphics(gcf, 'figures/fig3.png');

fprintf('\n--- TABLE 2: Spectrum Analysis ---\n');
fprintf('f1 = %.1f Hz (A1 ~ %.3f) | f2 = %.1f Hz (A2 ~ %.3f) | df = %.4f Hz | f95 = %.1f Hz\n', ...
    f1, 2*pk1, f2, 2*pk2, df, f95);

%% Step 4 - Notch filters
[b1, a1] = notchDesign(f1, fs, r);
[b2, a2] = notchDesign(f2, fs, r);
b = conv(b1, b2);
a = conv(a1, a2);
y1 = myIIR(b, a, x);

errIIR = max(abs(y1 - filter(b, a, x)));
fprintf('\n--- TABLE 3 (Part 1): Notch Filter ---\n');
fprintf('Max diff vs filter(): %.2e\n', errIIR);
fprintf('w1 = %.4f rad/sample | w2 = %.4f rad/sample\n', 2*pi*f1/fs, 2*pi*f2/fs);
fprintf('b = [%s]\n', num2str(b, ' %.5f'));
fprintf('a = [%s]\n', num2str(a, ' %.5f'));

H_notch = freqResp(b, a, f, fs);
H_check = abs(freqResp(b, a, [f1, f2, 100], fs));
fprintf('|H| at f1 = %.1f dB | at f2 = %.1f dB | at 100 Hz = %.2f dB\n', 20*log10(H_check + eps));

figure(4);
subplot(1,2,1);
plot(f, 20*log10(abs(H_notch) + eps));
xlim([0 8000]); ylim([-80 5]);
title('Cascaded Notch Frequency Response');
xlabel('Frequency (Hz)'); ylabel('|H| (dB)'); grid on;

subplot(1,2,2);
theta = linspace(0, 2*pi, 300);
plot(cos(theta), sin(theta), '--k'); hold on;
z_zeros = roots(b); z_poles = roots(a);
plot(real(z_zeros), imag(z_zeros), 'bo', 'MarkerSize', 8, 'LineWidth', 1.5);
plot(real(z_poles), imag(z_poles), 'rx', 'MarkerSize', 8, 'LineWidth', 1.5);
axis equal; grid on;
title('Pole-Zero Diagram');
xlabel('Real'); ylabel('Imaginary');
legend('Unit Circle', 'Zeros', 'Poles');
exportgraphics(gcf, 'figures/fig4.png');

%% Step 5 - Low-pass filter
h = lowpassDesign(fc, fs, M);
y2 = conv(y1, h);
y2 = y2(M/2 + 1 : M/2 + length(x)); % remove the M/2-sample delay

H_lp = freqResp(h, 1, f, fs);
H_lp_check = abs(freqResp(h, 1, [1000, fc, 6000], fs));

figure(5);
subplot(1,2,1);
stem(0:M, h, 'filled', 'MarkerSize', 3);
title('Low-Pass Impulse Response h[n]');
xlabel('Sample n'); ylabel('Amplitude'); grid on;

subplot(1,2,2);
plot(f, 20*log10(abs(H_lp) + eps));
xline(fc, '--k', 'fc = 4000 Hz');
xlim([0 8000]); ylim([-80 5]);
title('Low-Pass Frequency Response');
xlabel('Frequency (Hz)'); ylabel('|H| (dB)'); grid on;
exportgraphics(gcf, 'figures/fig5.png');

[~, Y1] = mySpectrum(y1, fs);
[~, Y2] = mySpectrum(y2, fs);

figure(6);
plot(f, 20*log10(X + eps), 'r', f, 20*log10(Y1 + eps), 'g', f, 20*log10(Y2 + eps), 'b');
xlim([0 8000]);
title('Spectra Comparison: Corrupted vs Notch vs Cleaned');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
legend('Corrupted (x)', 'After Notch (y1)', 'After Low-Pass (y2)');
grid on;
exportgraphics(gcf, 'figures/fig6.png');

fprintf('\n--- TABLE 3 (Part 2): Low-Pass Filter ---\n');
fprintf('M = %d | fc = %d Hz | Delay = %d samples (%.2f ms)\n', M, fc, M/2, (M/2)/fs*1000);
fprintf('|H| at 1000 Hz = %.2f dB | at fc = %.2f dB | at 6000 Hz = %.2f dB\n', 20*log10(H_lp_check + eps));

%% Step 6 - Evaluation
snr_x  = snrDB(s, x);
snr_y1 = snrDB(s, y1);
snr_y2 = snrDB(s, y2);

figure(7);
plot(t(zIdx), s(zIdx), 'k', 'LineWidth', 1.2); hold on;
plot(t(zIdx), x(zIdx), 'r');
plot(t(zIdx), y2(zIdx), 'b', 'LineWidth', 1.1);
title('50 ms Zoom: Reference vs Corrupted vs Cleaned');
xlabel('Time (s)'); ylabel('Amplitude');
legend('Reference (s)', 'Corrupted (x)', 'Cleaned (y2)');
grid on;
exportgraphics(gcf, 'figures/fig7.png');

audiowrite(fullfile('audio', [tag '_cleaned.wav']), y2, fs);

fprintf('\n--- TABLE 4: SNR Results ---\n');
fprintf('SNR Corrupted (x)  = %.2f dB\n', snr_x);
fprintf('SNR After Notch    = %.2f dB\n', snr_y1);
fprintf('SNR Cleaned (y2)   = %.2f dB\n', snr_y2);

%% Step 7 - Parameter study
rList = [0.90 0.95 0.98 0.99];
fcList = [2500 3500 4500 5500];
SNR = zeros(length(rList), length(fcList));

for i = 1:length(rList)
    for j = 1:length(fcList)
        [bt1, at1] = notchDesign(f1, fs, rList(i));
        [bt2, at2] = notchDesign(f2, fs, rList(i));
        yt1 = myIIR(conv(bt1, bt2), conv(at1, at2), x);
        
        ht = lowpassDesign(fcList(j), fs, M);
        yt2 = conv(yt1, ht);
        yt2 = yt2(M/2 + 1 : M/2 + length(x));
        
        SNR(i, j) = snrDB(s, yt2);
    end
end

figure(8);
plot(fcList, SNR', '-o', 'LineWidth', 1.5);
title('SNR vs Cutoff Frequency fc for Different Pole Radii r');
xlabel('Cutoff Frequency fc (Hz)'); ylabel('SNR (dB)');
legend('r = 0.90', 'r = 0.95', 'r = 0.98', 'r = 0.99', 'Location', 'best');
grid on;
exportgraphics(gcf, 'figures/fig8.png');

fprintf('\n--- TABLE 5: 4x4 SNR Matrix (Rows: r, Cols: fc) ---\n');
disp(array2table(SNR, 'RowNames', {'r=0.90','r=0.95','r=0.98','r=0.99'}, ...
    'VariableNames', {'fc_2500','fc_3500','fc_4500','fc_5500'}));