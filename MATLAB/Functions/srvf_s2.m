function q = srvf_s2(X, nP)
% SRVF_S2
%   Square-root velocity function representation of a curve on S2
%
%   Input:
%     X: [nP x 3] array of curve points on S2
%     nP: number of points
%
%   Returns:
%     q: [nP x 3] SRVF on tangent bundle of S2
%   
%   Written by Oliver Demuth
%   Last updated 29.04.2026 - Oliver Demuth

    
% discrete derivative (central differences)
dX = zeros(nP,3);

% central differences for interior points
dX(2:nP-1,:) = (X(3:nP,:) - X(1:nP-2,:)) / 2;

% forward/backward differences for endpoints
dX(1,:)   = X(2,:)   - X(1,:);
dX(end,:) = X(end,:) - X(end-1,:);

% project derivative to tangent space
% dot(dX, X) for each point
dot_dX_X = sum(dX .* X, 2);

% subtract normal component
dX = dX - dot_dX_X .* X;

% compute SRVF
vnorm = sqrt(sum(dX.^2, 2));
vnorm_safe = max(vnorm, 1e-12); % avoid division by zero
q = dX ./ sqrt(vnorm_safe); % SRVF definition

end
