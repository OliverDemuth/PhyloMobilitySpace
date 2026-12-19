function X_phi = reparam_curve(X, phi)
% REPARAM_CURVE
%   % Reparametrisation of closed curve on S2
%
%   Input:
%     X: [nP x 3] array of curve points on S2 (closed curve)
%     phi: [nP x 1] strictly increasing reparameterisation in [0,1]
%
%   Returns:
%     X_phi: [nP x 3] array of reparametrised curve on S2
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% get number of points
nP = size(X,1);

% extend curve periodically
X_ext = [X; X(1,:)];
t_ext = linspace(0,1,nP+1).';

% locate intervals for all phi at once
% For each phi(i), find j such that t_ext(j) <= phi(i) < t_ext(j+1)
[~, ~, j] = histcounts(phi, t_ext);

% Clamp j = nP+1 to nP
j(j == nP+1) = nP;

% compute normalised interpolation parameter u
t1 = t_ext(j);
t2 = t_ext(j+1);
u  = (phi - t1) ./ (t2 - t1);

% gather segment endpoints
x1 = X_ext(j,:);
x2 = X_ext(j+1,:);

% vectorised spherical linear interpolation (SLERP) on S2
dotval = sum(x1 .* x2, 2);
dotval = max(min(dotval, 1), -1); % clamp for numerical safety

theta = acos(dotval);
sin_theta = sin(theta);

% avoid division by zero
small = theta < 1e-12;

% preallocate output
X_phi = zeros(nP,3);

% identical points: copy x1
X_phi(small,:) = x1(small,:);

% general SLERP
idx = ~small;
theta_i = theta(idx);
u_i     = u(idx);
sin_t   = sin_theta(idx);

X_phi(idx,:) = ...
      (sin((1 - u_i).*theta_i) ./ sin_t) .* x1(idx,:) + ...
      (sin(u_i .* theta_i)     ./ sin_t) .* x2(idx,:);

% Normalise (just in case)
X_phi = X_phi ./ vecnorm(X_phi,2,2);

end
