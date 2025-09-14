function [meas_mat_iqcomp, steering_correction, phase_deg, phase_interp_deg] = ...
    phase_pattern_generator_IQ_comp(meas_mat, max_angle, grid_step, scan_step, ...
    num_elements, lambda, d, L, mu)
% Apply adaptive IQ compensation before estimating both gain and phase.
% Each channel and calibration angle starts with its own zeroed filter.
meas_mat_iqcomp = zeros(size(meas_mat));
M = mu * eye(L);
for k = 1:size(meas_mat,3)
    for ch = 1:num_elements
        meas_mat_iqcomp(:,ch,k) = adaptiveIQCompensation( ...
            meas_mat(:,ch,k), M, zeros(L,1));
    end
end
meas_mat_iqcomp = meas_mat_iqcomp - mean(meas_mat_iqcomp, 1);
[steering_correction, phase_deg, phase_interp_deg] = phase_pattern_generator( ...
    meas_mat_iqcomp, max_angle, grid_step, scan_step, num_elements, lambda, d);
end
