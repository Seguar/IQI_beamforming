function [steering_correction, angle_claibration_src, angle_claibration_intrp] = phase_pattern_generator(meas_mat,max_aperature,scanning_resolution,interpulation_resolution,num_elements,lambda,d)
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
    scan_axis = -max_aperature:scanning_resolution:max_aperature;
    calibration_w = zeros(num_elements,length(scan_axis));
    for k=1:length(scan_axis)
        direction_w = exp(1j*2*pi*d/lambda*(0:num_elements-1)'*sind(scan_axis(k)));
        meas_mat(:,:,k) = normalize(meas_mat(:,:,k)).*direction_w';
        [calibration_w(:,k), s] = cphase(meas_mat(:,:,k), 1);
    end
    iterpulation_axis = -max_aperature:interpulation_resolution:max_aperature;
    angle_claibration_src = (rad2deg(unwrap(angle(calibration_w))));
    angle_claibration_intrp(:,1) = spline(scan_axis,angle_claibration_src(1,:), iterpulation_axis);
    angle_claibration_intrp(:,2) = spline(scan_axis,angle_claibration_src(2,:), iterpulation_axis);
    angle_claibration_intrp(:,3) = spline(scan_axis,angle_claibration_src(3,:), iterpulation_axis);
    angle_claibration_intrp(:,4) = spline(scan_axis,angle_claibration_src(4,:), iterpulation_axis);
    steering_correction = exp(-1j*deg2rad(angle_claibration_intrp));
end
