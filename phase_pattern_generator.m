function [steering_correction, phase_deg, phase_interp_deg] = phase_pattern_generator( ...
    meas_mat, max_angle, grid_step, scan_step, num_elements, lambda, d)
% Estimate relative phases from CW captures, one per calibration angle.
% meas_mat is samples by elements by angles, ordered from -max_angle to max_angle.
grid = -max_angle:grid_step:max_angle;
scan = -max_angle:scan_step:max_angle;
assert(size(meas_mat,2) == num_elements && size(meas_mat,3) == numel(grid), ...
    'Capture dimensions do not match the array and calibration grid.');

calibration_w = zeros(num_elements, numel(grid));
for k = 1:numel(grid)
    direction_w = exp(1j*2*pi*d/lambda * (0:num_elements-1)' * sind(grid(k)));
    aligned = normalize(meas_mat(:,:,k)) .* direction_w';
    calibration_w(:,k) = cphase(aligned, 1);
end

% Unwrap each element along the angle grid before fitting its spline.
phase_deg = rad2deg(unwrap(angle(calibration_w), [], 2));
phase_interp_deg = spline(grid, phase_deg, scan).';
% cphase returns aligning weights. The driver conjugates this table on receive.
steering_correction = exp(-1j * deg2rad(phase_interp_deg));
end
