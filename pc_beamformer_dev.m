function [w, R_r] = pc_beamformer_dev(R, npc, numelements, angle)
% Principal-component beamformer for a half-wavelength linear array.
% Retain the npc dominant modes of the corrected covariance.
v_m = exp(1j*pi*(0:numelements-1)'*sind(angle));
[V, D] = eig(R, 'vector');
[D, ind] = sort(D, 'descend');
U_SI = V(:,ind(1:npc));
SSI = diag(D(1:npc));
R_r = U_SI * SSI * U_SI';

% Invert only the retained modes. The driver applies the row w as X*w'.
assert(D(npc) > numelements * eps(D(1)), ...
    'Too few independent components in the capture for the requested rank.');
R_inv = U_SI * (SSI \ U_SI');
w = (v_m.' * R_inv) / (v_m' * R_inv * v_m);
end
