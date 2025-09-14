function result = run_beamforming(options)
% Calibrate a four-channel receiver and optionally beamform a saved capture.
% run_beamforming() plots the included CW sweep. See README for capture input.
arguments
    options.DataDir (1,1) string = fullfile(fileparts(mfilename('fullpath')), 'example')
    options.GridStep (1,1) double {mustBeInteger, mustBePositive} = 10
    options.Capture (1,1) string = ""
    options.Record (1,1) double {mustBeInteger, mustBePositive} = 20
    options.LookAngle (1,1) double {mustBeInteger} = 2
    options.Components (1,1) double {mustBeMember(options.Components,1:3)} = 3
    options.PeakRank (1,1) double {mustBeInteger, mustBeNonnegative} = 0
    options.IQ (1,1) logical = true
    options.SignalSteps (1,:) double {mustBeFinite, mustBePositive, mustBeNonempty} = 1e-10
    options.Plot (1,1) logical = true
end

%% Array and calibration grid
fc = 28e9;
fs = 250e6;
lambda = 299792458 / fc;
d = lambda/2;
num_elements = 4;
max_angle = 60;
scan_step = 1;
L = 6;
mu = 1e-10;
assert(mod(max_angle, options.GridStep) == 0, 'GridStep must divide 60 degrees.');
calAngles = -max_angle:options.GridStep:max_angle;
scan = -max_angle:scan_step:max_angle;
for k = 1:numel(calAngles)
    file = fullfile(options.DataDir, 'phase_cal', sprintf('%d.mat', calAngles(k)));
    data = load(file, 'rawData');
    sig = bandLimit(data.rawData, fs, 35e6);
    if k == 1
        meas_mat = zeros(size(sig,1), num_elements, numel(calAngles));
    end
    assert(size(sig,1) == size(meas_mat,1), 'Calibration records must have equal length.');
    meas_mat(:,:,k) = sig;
end

%% Use the same captures for phase and gain
if options.IQ
    [meas_mat, steering_correction, ~, phase_interp] = phase_pattern_generator_IQ_comp( ...
        meas_mat, max_angle, options.GridStep, scan_step, num_elements, lambda, d, L, mu);
else
    meas_mat = meas_mat - mean(meas_mat, 1);
    [steering_correction, ~, phase_interp] = phase_pattern_generator( ...
        meas_mat, max_angle, options.GridStep, scan_step, num_elements, lambda, d);
end
% Interpolate RMS amplitude, referenced to channel 1 at broadside.
amplitude = squeeze(sqrt(mean(abs(meas_mat).^2, 1)));
gain = spline(calAngles, amplitude, scan).' / amplitude(1,calAngles == 0);
assert(all(isfinite(gain) & gain > 0, 'all'), ...
    'Invalid interpolated gain. Check the calibration sweep and IQ step size.');
result.scan = scan;
result.phaseDeg = -phase_interp;
result.steering = steering_correction;
result.gain = gain;
if options.Plot
    figure;
    tiledlayout(2,1);
    nexttile;
    plot(scan, result.phaseDeg, 'LineWidth', 1.5);
    ylabel('Relative phase (deg)');
    legend('Ant 1','Ant 2','Ant 3','Ant 4', 'Location', 'best');
    grid on
    nexttile;
    plot(scan, 20*log10(gain), 'LineWidth', 1.5);
    ylabel('Relative gain (dB)');
    xlabel('Arrival angle (deg)');
    grid on
end
if options.Capture == ""
    return
end

%% IQ compensation of the signal and interferers
data = load(fullfile(options.DataDir, options.Capture), 'saveFile');
assert(isfield(data, 'saveFile') && isfield(data.saveFile, 'raw') && ...
    numel(data.saveFile) >= options.Record, 'Expected saveFile(Record).raw in the capture.');
raw = bandLimit(data.saveFile(options.Record).raw, fs, 100e6);
sig = raw;
if options.IQ
    for ch = 1:num_elements
        w_opt = zeros(L,1);
        for step = options.SignalSteps
            [sig(:,ch), w_opt] = adaptiveIQCompensation(raw(:,ch), step*eye(L), w_opt);
        end
    end
end
sig = sig - mean(sig, 1);
assert(all(isfinite(sig), 'all'), 'IQ adaptation diverged. Check input scale and SignalSteps.');

%% MVDR with and without gain and phase calibration
% For R = X' * X / (N-1), the steering vectors use the negative phase.
% Moving the gain from X to the steering vector allows one solve for the scan.
R = cov(sig);
assert(rcond(R) > eps, 'The capture covariance is singular.');
A = exp(-1j*pi*(0:num_elements-1)' * sind(scan));
A_fixed = A .* steering_correction' .* gain.';
result.mvdrRaw = mvdrSpectrum(R, A);
result.mvdr = mvdrSpectrum(R, A_fixed);
[~, peaks] = findpeaks(result.mvdr, 'SortStr', 'descend', 'NPeaks', options.Components);
result.angles = scan(peaks);
if options.PeakRank > 0
    assert(options.PeakRank <= numel(peaks), 'Requested MVDR peak was not detected.');
    look = peaks(options.PeakRank);
else
    look = find(scan == options.LookAngle, 1);
    assert(~isempty(look), 'LookAngle must be in the range -60 to 60 degrees.');
end
result.lookAngle = scan(look);

%% Correct the data at the selected direction before rank reduction
corrected = sig .* conj(steering_correction(look,:)) ./ gain(look,:);
[w, result.R_r] = pc_beamformer_dev(cov(corrected), options.Components, num_elements, result.lookAngle);
assert(all(isfinite(w)) && norm(w) > 0, 'The selected direction has no usable response.');
result.weights = w / norm(w) * sqrt(num_elements);
result.beamformed = corrected * result.weights';

if options.Plot
    figure;
    tiledlayout(3,1);
    nexttile;
    plot(scan, [result.mvdrRaw; result.mvdr].', 'LineWidth', 1.5);
    legend('Uncalibrated', 'Calibrated', 'Location', 'best');
    ylabel('MVDR (dB)');
    xlabel('Arrival angle (deg)');
    grid on
    nexttile;
    ula = phased.ULA('NumElements',num_elements,'ElementSpacing',d);
    p = pattern(ula, fc, scan, 0, 'Weights', result.weights.', ...
        'CoordinateSystem','rectangular', 'Type','directivity');
    plot(scan, p-max(p), 'LineWidth', 1.5);
    xline(result.lookAngle, '--');
    ylabel('Relative response (dB)');
    xlabel('Arrival angle (deg)');
    grid on
    nexttile;
    N = size(raw,1);
    freq = (-floor(N/2):ceil(N/2)-1)*fs/N;
    S = abs(fftshift(fft([raw, corrected, result.beamformed], [], 1), 1));
    S = [mean(S(:,1:4),2), mean(S(:,5:8),2), S(:,9)];
    S = movmedian(S, min(200, N), 1);
    plot(freq/1e6, 20*log10(max(S,realmin)/max(S(:,1))));
    legend('Input', 'Corrected', 'Beamformed', 'Location', 'best');
    xlabel('Frequency (MHz)');
    ylabel('Relative magnitude (dB)');
    xlim([-100 100]);
    grid on
end
end

function sig = bandLimit(raw, fs, limit)
validateattributes(raw, {'numeric'}, {'2d','ncols',4,'nonempty','finite'});
N = size(raw,1);
assert(N >= 6, 'Each channel needs at least six samples.');
freq = (-floor(N/2):ceil(N/2)-1)*fs/N;
F = fftshift(fft(double(raw), [], 1), 1);
F(abs(freq) > limit,:) = 0;
sig = ifft(ifftshift(F, 1), [], 1);
end

function spectrum = mvdrSpectrum(R, A)
power = 1 ./ real(sum(conj(A) .* (R \ A), 1));
spectrum = 10*log10(power / max(power));
end
