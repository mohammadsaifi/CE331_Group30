function [b, a] = notchDesign(f0, fs, r)
%NOTCHDESIGN Coefficients of a second-order IIR notch filter at f0 Hz
w0 = 2 * pi * f0 / fs;
b = [1, -2 * cos(w0), 1];
a = [1, -2 * r * cos(w0), r^2];
end