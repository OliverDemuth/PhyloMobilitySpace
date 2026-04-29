function [X_rot, R, flipped_axis, m] = align_curve_to_axis(X, axis_vec)
% ALIGN_CURVE_TO_AXIS
%   Alignment of curve with reference axis through its Frechet mean.
%
%   Input:
%     X: [nP x 3] array of curve points on S2
%     axis_vec: unit vector for alignment (e.g., [0 0 1])
%
%   Returns:
%     X_rot: [nP x 3] array of aligned curve points on S2
%     R: [3 x 3] rotation matrix of aligned curve
%     flipped_axis: (boolean) indicating if axis was flipped
%     m = [1 x 3] vector of curve's Frechet mean 
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% normalise vector (just in case)
axis_vec = axis_vec / norm(axis_vec);

% mean direction of curve
m = frechet_mean_s2(X);

% choose effective axis so angle <= 90 degrees
% if axis is <= 90° offset is good chance that inscribed area is bigger
% than half sphere
if dot(m, axis_vec) < 0
    axis_eff   = -axis_vec;
    flipped_axis = true;
else
    axis_eff   = axis_vec;
    flipped_axis = false;
end

% rotation from m to axis_eff
v = cross(m, axis_eff);
s = norm(v);
c = dot(m, axis_eff);

% get rotation matrix
if s < 1e-12
    R = eye(3); % already aligned
else
    vx = [   0   -v(3)  v(2);
           v(3)     0  -v(1);
          -v(2)   v(1)    0];
    R = eye(3) + vx + vx*vx*((1-c)/(s^2));
end

X_rot = (R * X')';

% ensure consistent intrinsic orientation (CCW)
s_or = spherical_orientation(X_rot);
if s_or < 0
    X_rot = flipud(X_rot);
end

if flipped_axis
    %reverse parameterization to keep direction consistent
    X_rot = flipud(X_rot);
end

end