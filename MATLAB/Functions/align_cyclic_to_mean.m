function [X_best, best_shift] = align_cyclic_to_mean(X, M, nP)
% ALIGN_CYCLIC_TO_MEAN
%   Cyclic shift alignment of curve X with mean curve M.
%
%   Input:
%     X: [nP x 3] array of curve points on S2
%     M: [nP x 3] array of curve points on S2
%
%   Returns:
%     X_best: [nP x 3] array of optimally shifted curve points on S2
%     best_shift: optimal offset parameter
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% preallocate variables
best_shift = 0;
best_D = inf;
X_best = X;

% cyclic shift of curve points and compute cumulative geodesic
% distances between points
for s = 0:nP-1 % set origin to each curve point
    Xs = circshift(X, -s, 1); % shift curve along
    dots = sum(M .* Xs, 2);
    dots = max(min(dots,1),-1); % clamp dot products
    d = acos(dots); % geodesic distances
    D = sum(d); % cumulative distances between points

    % update best shift
    if D < best_D
        best_D = D;
        best_shift = s;
        X_best = Xs;
    end
end

end