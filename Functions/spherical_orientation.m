function s = spherical_orientation(X)
% SPHERICAL_ORIENTATION
%   Check orientation of spherical curve.
%
%   Input:
%     X: [nP x 3] array of curve points on S2
%
%   Returns:
%     s: summed dot product of curve points indicating orientation (s < 0
%        indiates clockwise orientation and s >= 0 counterclockwise)
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% build shifted versions
nP = size(X,1);
Xp = X([3:nP 1 2], :); % X(i+1)
Xm = X([nP-1 nP 1:nP-2], :); % X(i-1)

% compute dot(X(i,:), cross(X(i+1,:), X(i-1,:))) for all i
vals = dot(X, cross(Xp, Xm, 2), 2);

% sum only over i = 2 : nP-1
s = sum(vals(2:nP-1));
end