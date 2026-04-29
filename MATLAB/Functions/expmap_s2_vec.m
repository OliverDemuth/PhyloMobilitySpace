function Y = expmap_s2_vec(X, V)
% EXPMAP_S2_VEC
%   Vectorised Riemannian exponential map on S2
%
%   Input:
%     X: [n x 3] array of base point(s) coordinates on S2
%     V: [n x 3] array of tangent vectors from base point(s)
%
%   Returns:
%     Y: [n x 3] array of points on S2
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% broadcast if needed
if size(X,1) == 1 && size(V,1) > 1
    X = repmat(X, size(V,1), 1);
elseif size(V,1) == 1 && size(X,1) > 1
    V = repmat(V, size(X,1), 1);
end

% compute norms
vnorm = sqrt(sum(V.^2, 2));
vnorm_safe = max(vnorm, 1e-12);

% exp map
Y = X .* cos(vnorm) + V .* (sin(vnorm) ./ vnorm_safe);

% renormalise (just to be safe)
Y = Y ./ vecnorm(Y, 2, 2);
end
