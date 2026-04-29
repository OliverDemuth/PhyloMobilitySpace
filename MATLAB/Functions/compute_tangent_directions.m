function T = compute_tangent_directions(X, nP)
% COMPUTE_TANGENT_DIRECTIONS
%   Calculate tangents of curve points on SW 
%
%   Input:
%     X: [nP x 3] array of curve points on S2
%     nP: number of points
%
%   Returns:
%     T: [nP x 3] array of normalised tangent directions
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% central differences for interior points
v = zeros(nP,3);
v(2:nP-1,:) = X(3:nP,:) - X(1:nP-2,:);

% forward/backward for endpoints
v(1,:)   = v(2,:);
v(end,:) = v(end-1,:);

% normalise central-difference vectors
nv = sqrt(sum(v.^2, 2));
nv_safe = max(nv, 1e-12); % avoid division by zero
T = v ./ nv_safe; % initial tangent directions

% project to tangent space of S2 (just in case)
dotTX = sum(T .* X, 2);
T = T - dotTX .* X; % remove normal component

% renormalise after projection
T = T ./ vecnorm(T, 2, 2);

end