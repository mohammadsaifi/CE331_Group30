function s = snrDB(ref, y)
%SNRDB SNR of y compared with the clean reference, in dB
ref = ref(:);
y = y(:);
signal_power = sum(ref.^2);
noise_power = sum((y - ref).^2);
s = 10 * log10(signal_power / noise_power);
end