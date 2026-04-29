function V = logmap_s2_vec(mu, pts)
% LOGMAP_S2_VEC
%   Vectorised Riemannian logarithmic map on S2
%
%   Input:
%     mu:  [1 x 3] base point on S2
%     pts: [n x 3] array of points on S2
%
%   Returns:
%     V: [n x 3] array of tangent vectors from base point
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% dot products
dotvals = pts * mu.';

% clamp for numerical stability
dotvals = max(min(dotvals, 1), -1);

% angles
theta = acos(dotvals); 
sin_theta = sin(theta);

% projection of pts onto tangent space at mu
proj = pts - dotvals .* mu;

% avoid division by zero
small = theta < 1e-12;
idx = ~small;

% get tangent vectors
V = zeros(size(pts)); % small angles are already zero
V(idx,:) = proj(idx,:) .* (theta(idx) ./ sin_theta(idx));

end
