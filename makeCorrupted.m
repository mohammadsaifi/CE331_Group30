function makeCorrupted(cleanFile, G)
%MAKECORRUPTED Create the corrupted recording for group G.
% Writes, in the same folder as cleanFile:
%   groupGG_reference.wav   normalized clean speech (reference for SNR)
%   groupGG_corrupted.wav   speech + two hidden tones + high-frequency hiss

[s, fs] = audioread(cleanFile);
if fs ~= 16000
    error('The recording must use fs = 16000 Hz (see Step 1).');
end

s = s(:,1);                     % mono
s = s - mean(s);                % remove DC offset
s = 0.4 * s / max(abs(s));      % normalize: peak = 0.4
L = length(s);
n = (0:L-1)';

rng(331 * G);                   % reproducible, unique per group
f = [0 0];
while abs(f(2) - f(1)) < 300    % tones at least 300 Hz apart
    f = sort(400 + 2600 * rand(1, 2)); % hidden frequencies in [400, 3000] Hz
end
tones = 0.15 * cos(2*pi*f(1)/fs * n) + 0.10 * cos(2*pi*f(2)/fs * n + pi/3);

% hiss: white noise kept only in the 5000-7500 Hz band
Wn = fft(randn(L, 1));
fk = (0:L-1)' * fs / L;
band = (fk >= 5000 & fk <= 7500) | (fk >= fs - 7500 & fk <= fs - 5000);
hiss = real(ifft(Wn .* band));
hiss = 0.04 * hiss / std(hiss);

x = s + tones + hiss;

folder = fileparts(cleanFile);
audiowrite(fullfile(folder, sprintf('group%02d_reference.wav', G)), s, fs);
audiowrite(fullfile(folder, sprintf('group%02d_corrupted.wav', G)), x, fs);
fprintf('Created group%02d_corrupted.wav (%.1f s)\n', G, L / fs);
end