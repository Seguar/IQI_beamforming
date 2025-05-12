function [meas_mat_iqcomp, steering_correction, angle_claibration_src, angle_claibration_intrp, ACD_params_out_mat, IQ_delay_mat, phase_mat, alpha_mat] = phase_pattern_generator_IQ_comp(meas_mat,max_aperature,scanning_resolution,interpulation_resolution,num_elements,lambda,d, ...
    sample_range, time_res, fs, IF, BW, ACD_params, IQ_delay)
% PHASE_PATTERN_GENERATOR Generates phase pattern corrections for phased array.
% This function computes the steering phase corrections required for beamforming
% by applying phase calibration to the measured matrix. It interpolates the phase
% calibration over a specified resolution to generate the necessary corrections
%
% Inputs:
%   meas_mat - Measured matrix of size [num_samples, num_elements, num_scans]
%   max_aperature - Maximum aperture for angle scanning
%   scanning_resolution - Resolution for angle scanning
%   interpulation_resolution - Resolution for angle interpolation
%   num_elements - Number of elements in the array
%   lambda - Wavelength of the signal
%   d - Element spacing in the array
%
% Outputs:
%   steering_correction - Steering complex weights phase correction matrix
%   angle_claibration_src - Source angle calibration matrix (in degrees)
%   angle_claibration_intrp - Interpolated angle calibration matrix (in degrees)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % This variant requires the separate IQ_compensation function.
    scan_axis = -max_aperature:scanning_resolution:max_aperature;
    calibration_w = zeros(num_elements,length(scan_axis));
    meas_mat_iqcomp = zeros(size(meas_mat));
    IQ_delay_mat = zeros([num_elements ,length(scan_axis)]);
    alpha_mat = zeros([num_elements ,length(scan_axis)]);
    phase_mat = zeros([num_elements ,length(scan_axis)]);
    ACD_params_out_mat = zeros([3, num_elements ,length(scan_axis)]);
    for k=1:length(scan_axis)
        % IQ comp signal
        for ch=1:num_elements
            if ~isempty(IQ_delay)
                [meas_mat_iqcomp(:,ch,k), ACD_params_out_mat(:,ch,k), IQ_delay_mat(ch,k), phase_mat(ch,k), alpha_mat(ch,k)] = IQ_compensation(meas_mat(:,ch,k).',sample_range, time_res, fs, IF, BW, ACD_params, IQ_delay(ch,k));
            else
                [meas_mat_iqcomp(:,ch,k), ACD_params_out_mat(:,ch,k), IQ_delay_mat(ch,k), phase_mat(ch,k), alpha_mat(ch,k)] = IQ_compensation(meas_mat(:,ch,k).',sample_range, time_res, fs, IF, BW, ACD_params, []);
            end
        end
        direction_w = exp(1j*2*pi*d*(0:num_elements-1)'*sind(scan_axis(k))/lambda);
        meas_mat_iqcomp(:,:,k) = meas_mat_iqcomp(:,:,k).*direction_w';
        [calibration_w(:,k), ~] = cphase(meas_mat_iqcomp(:,:,k), 1);
    end
    iterpulation_axis = -max_aperature:interpulation_resolution:max_aperature;
    angle_claibration_src = (rad2deg(unwrap(angle(calibration_w))));
    angle_claibration_intrp(:,1) = spline(scan_axis,angle_claibration_src(1,:), iterpulation_axis);
    angle_claibration_intrp(:,2) = spline(scan_axis,angle_claibration_src(2,:), iterpulation_axis);
    angle_claibration_intrp(:,3) = spline(scan_axis,angle_claibration_src(3,:), iterpulation_axis);
    angle_claibration_intrp(:,4) = spline(scan_axis,angle_claibration_src(4,:), iterpulation_axis);
    steering_correction = exp(-1j*deg2rad(angle_claibration_intrp));
end
