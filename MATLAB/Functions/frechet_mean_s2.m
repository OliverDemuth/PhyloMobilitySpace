function mu = frechet_mean_s2(pts)
% FRECHET_MEAN_S2
%   Calculates the mean point of a curve on S2 (Frechet mean)
%
%   Input:
%     pts: [n x 3] curve points on S2
%
%   Returns:
%     mu: [1 x 3] vector of curve's Frechet mean 
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


maxIter = 50;
tol = 1e-6;

% rough initial guess (extrinsic mean of all curve points)
mu = mean(pts,1);
mu = mu / norm(mu);

for it = 1:maxIter

    % vectorised log map
    V = logmap_s2_vec(mu, pts);

    % average tangent vector
    vbar = mean(V,1);

    if norm(vbar) < tol
        break
    end

    % update mean via vectorised exp map
    mu = expmap_s2_vec(mu, vbar);
end

% project any points that are no longer on S2 back to sphere surface
mu = mu / norm(mu);

end