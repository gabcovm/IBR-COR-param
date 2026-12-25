function Yrot = rotate_admittance(Y, theta)
%ROTATE_ADMITTANCE Transform an IBR admittance from its local dq
% reference frame to the global dq reference frame

% Y is a 2 x 2 x nfreq frequency-dependent admittance matrix
% theta is the steady-state reference frame angle in radians

% The transformation is applied independently at each frequency

% Define the rotation matrix
R = [cos(theta), sin(theta); -sin(theta), cos(theta)];
nfreq = size(Y, 3);

% Replicate rotation matrices across the frequency dimension
Rmat = repmat(R, 1, 1, nfreq);
Rinv = repmat(inv(R), 1, 1, nfreq);

% Transform the admittance into the global reference frame
Yrot = pagemtimes(pagemtimes(Rinv, Y), Rmat);

end