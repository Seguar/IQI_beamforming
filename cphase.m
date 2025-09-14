function [weights, fixed_rawData, cal_angs] = cphase(rawData, reference_ant)
% Align the strongest FFT component of each column to a reference channel.
% rawData is samples by channels. The phase offsets are in radians.
spectrum = fftshift(fft(rawData, [], 1), 1);
[~, bins] = max(abs(spectrum), [], 1);
indices = sub2ind(size(spectrum), bins, 1:size(rawData,2));
angs = angle(spectrum(indices)).';
cal_angs = angs(reference_ant) - angs;
weights = exp(1j * cal_angs);
if nargout > 1
    fixed_rawData = rawData .* weights.';
end
end
