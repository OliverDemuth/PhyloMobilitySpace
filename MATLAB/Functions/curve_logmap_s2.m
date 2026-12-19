function V = curve_logmap_s2(gamma, X)
% CURVE_LOGMAP_S2
%   Calculates the (pointwise) tangent vectors at gamma
%
%   Input:
%     gamma: [nP x 3] array of curve points (mean curve) on S2
%     X: [nP x 3] array of curve points (specimen) on S2
%
%   Returns:
%     V: [nP x 3] array of tangent vectors at gamma
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth

% inner products (clamped)
c = sum(gamma .* X, 2);
c = max(min(c, 1), -1);

% angles
theta = acos(c);

% direction vectors (unnormalised)
U = X - gamma .* c;

% norms of U
Unorm = sqrt(sum(U.^2, 2));

% avoid division by zero
small = Unorm < 1e-12;

% normalised directions
U(~small, :) = U(~small, :) ./ Unorm(~small);

% log map: v = theta * u
V = U .* theta;

% zero where points coincide
V(small, :) = 0;

end