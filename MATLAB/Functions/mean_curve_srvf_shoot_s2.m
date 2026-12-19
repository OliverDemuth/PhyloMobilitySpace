function mean_curve = mean_curve_srvf_shoot_s2(X_curves, a, b, nSteps)
% MEAN_CURVE_SRVF_SHOOT_S2
%   Computes the elastic (SRVF-based) mean curve on S2 using geodesic shooting.
%
%   Input:
%     X_curves: [nP x 3 x nSpec] array of curves on S2
%     a, b: elastic metric parameters
%     nSteps: number of shooting steps
%
%   Returns:
%     mean_curve: [nP x 3] mean curve on S2
%
%   Written by Oliver Demuth
%   Last updated 21.07.2026 - Oliver Demuth

[nP,~,nSpec] = size(X_curves);

% compute SRVFs
Q = zeros(nP,3,nSpec);
for i = 1:nSpec
    Q(:,:,i) = srvf_s2(X_curves(:,:,i), nP);
end

% get mean SRVF
qbar = mean(Q, 3);

% convert mean SRVF to velocity field
V = zeros(nP,3);
for k = 1:nP
    dq = qbar(k,:);
    speed = norm(dq)^2;
    V(k,:) = dq * speed;   % reconstructed derivative
end

% decompose velocity into tangential + normal components
X0 = mean_curve_intrinsic_s2(X_curves);  % starting curve
T0 = compute_tangent_directions(X0, nP);

pT = sum(V .* T0, 2);      % tangential momentum coefficients
pN = sum(V .* X0, 2);      % normal momentum coefficients

% build full momentum using your existing function
P0 = build_full_momentum(X0, pT, pN, nP);

% shoot the curve forward
[X_new, ~] = shoot_curve_s2(X0, P0, a, b, nSteps);

mean_curve = X_new;

end
