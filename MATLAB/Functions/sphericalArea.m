function A = sphericalArea(P)
% SPHERICALAREA
%   Returns area of a patch on the unit sphere. 
%   
%   It takes Nx3 boundary points P on the surface of a unit sphere and 
%   returns the area inscribed by the curve in steradians (0 .. 4*pi).
%
%   Written by Oliver Demuth 
%   Last updated 27.04.2026 - Oliver Demuth

% ensure unit vectors 
P = P ./ vecnorm(P,2,2);

% reference point inside region 
r = mean(P,1);
r = r / norm(r);

% build shifted version for c_i = X(i+1)
nP = size(P,1);
ip = [2:nP 1]; % cyclic shift indices
b = P;
c = P(ip,:);
a = repmat(r, nP, 1);

% compute solid angles
num = dot(a, cross(b, c, 2), 2);
den = 1 + dot(a,b,2) + dot(b,c,2) + dot(c,a,2);
omega = 2 * atan2(num, den);

% sum and normalise 
A = abs(sum(omega));
A = mod(A, 4*pi);
end