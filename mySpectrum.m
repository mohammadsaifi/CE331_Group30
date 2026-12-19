function [f, X] = mySpectrum(x, fs)
%MYSPECTRUM One-sided magnitude spectrum: X = |FFT(x)|/N for bins 0...N/2
x = x(:);                       % Ensure input is a column vector
N = length(x);
X_full = abs(fft(x)) / N;
halfN = floor(N/2);

X = X_full(1:halfN + 1);        % Keep bins 0...N/2 (column vector)
f = ((0:halfN)' * fs) / N;      % Frequency in Hz (column vector)
end