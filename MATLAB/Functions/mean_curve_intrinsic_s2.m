function mean_curve = mean_curve_intrinsic_s2(X_curves)
% MEAN_CURVE_INTRINSIC_S2
%   Calculates the Frechet mean curve (intrinsic on S2)
%
%   Input:
%     X_curves: [nP x 3 x nSpec] array of curves on S2
%
%   Returns:
%     mean_curve: [nP x 3] array of points along the Frechet mean curve
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


maxIter = 50;
tol = 1e-6;

% rough initial guess (extrinsic mean at each point)
mean_curve = mean(X_curves, 3);
mean_curve = mean_curve ./ vecnorm(mean_curve,2,2); % project back onto S2

for it = 1:maxIter

    % compute log maps for all points and all specimens
    MU  = mean_curve; % update MU with new mean curve 
    PTS = X_curves;

    % dot products for all curves and all specimens
    dotvals = sum(PTS .* MU, 2);
    dotvals = max(min(dotvals,1),-1);

    theta = acos(dotvals);
    sin_theta = sin(theta);

    % projection onto tangent space
    proj = PTS - dotvals .* MU;

    % avoid division by zero
    small = theta < 1e-12;
    
    V = zeros(size(PTS));
    idx = ~small;
    V(idx) = proj(idx) .* (theta(idx) ./ sin_theta(idx));

    % calculate average tangent vectors across specimens
    vbar = mean(V, 3);

    % convergence check
    if max(vecnorm(vbar,2,2)) < tol
        break
    end

    % update mean curve via exp map
    mean_curve = expmap_s2_vec(mean_curve, vbar);
end

% final renormalisation
mean_curve = mean_curve ./ vecnorm(mean_curve,2,2);
end