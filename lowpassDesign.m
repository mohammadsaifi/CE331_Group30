function h = lowpassDesign(fc, fs, M)
%LOWPASSDESIGN Windowed-sinc low-pass FIR filter, M+1 coefficients
n = 0:M;
alpha = M / 2;
v = (2 * fc / fs) * (n - alpha);

% Compute sinc(v) = sin(pi*v)/(pi*v) with sinc(0) = 1
s = ones(size(v));
idx = (v ~= 0);
s(idx) = sin(pi * v(idx)) ./ (pi * v(idx));

% Ideal impulse response shifted to be causal
hd = (2 * fc / fs) * s;

% Hamming window
w = 0.54 - 0.46 * cos(2 * pi * n / M);

% Windowed-sinc and DC gain normalization
h = hd .* w;
h = h / sum(h);
end