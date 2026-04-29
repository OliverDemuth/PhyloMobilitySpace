function E = karcher_energy(mean_curve, X_cur)
% KARCHER_ENERGY
%   Calculate Karcher energy between mean curve and all specimens
%
%   Input:
%     mean_curve: [n x 3] array of curve points on S2
%     X_cur: [n x 3] array of curves on S2
%
%   Returns:
%     E: Karcher energy across all specimens
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% dot products for all specimens
dots = sum(X_cur .* mean_curve, 2);
dots = max(min(dots,1),-1);

% geodesic distances 
d = acos(dots);

% mean squared distance per specimen
E_k = mean(d.^2, 1);

% average over specimens
E = mean(E_k);

end
