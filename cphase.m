function [weights, fixed_rawData, cal_angs] = cphase(rawData, reference_ant)
% Align four channels to the phase of the reference antenna.
% Each column of rawData holds one channel. Use the largest FFT bin
% in each channel to estimate its phase, in radians.
max_val = zeros(4,1);
max_idx = zeros(4,1);
for i=1:4
    rawFt = fftshift(fft(rawData(:,i)));
    [max_val(i), max_idx(i)] = max(rawFt);
end

angs = angle(max_val);
cal_angs = angs(reference_ant)-angs;

fixed_rawData(:,1) = rawData(:,1).*exp(1j*cal_angs(1));
fixed_rawData(:,2) = rawData(:,2).*exp(1j*cal_angs(2));
fixed_rawData(:,3) = rawData(:,3).*exp(1j*cal_angs(3));
fixed_rawData(:,4) = rawData(:,4).*exp(1j*cal_angs(4));
weights = exp(1j*cal_angs);
end
