function H = freqResp(b, a, f, fs)
%FREQRESP Frequency response H(e^{jw}) = B(e^{jw})/A(e^{jw}) at frequencies f (Hz)
w = 2 * pi * f / fs;
z_inv = exp(-1j * w);

B = polyval(fliplr(b), z_inv);
A = polyval(fliplr(a), z_inv);

H = B ./ A;
end