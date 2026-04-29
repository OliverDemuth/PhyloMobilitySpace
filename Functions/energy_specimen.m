% === ENERGY FUNCTION (SRVF + smoothness + area) ===

function E = energy_specimen(x, X_k, gamma_mean, B_u, ...
                             a, b, lambda_u, lambda_area, ...
                             nShootSteps, nP)
% ENERGY_SPECIMEN
%   Optimiser function to minimise a specimen's energy for alignment
%
%   Input:
%     x: params vector (initial guess)
%     X_k: [nP x 3] array of curve points on S2 (specimen)
%     gamma_mean: [nP x 3] array of curve points on S2 (mean curve)
%     B_u: cubic B-spline basis
%     a, b: elastic metric parameters
%     lambda_u: smoothness penalty on u(t)
%     lambda_area: area penalty
%     nShootSteps: number of steps in geodesic shooting
%     np: number of curve points
%
%   Returns:
%     E: total energy (cost)
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% split optimisation variable
pT = x(1:nP);
pN = x(nP+1:2*nP);
c  = x(2*nP+1:end-1);
theta_opt = x(end);

% build full 3D momentum
P = build_full_momentum(gamma_mean, pT, pN, nP);

% build reparameterisation
u  = B_u * c;
w  = exp(u); w = w / sum(w);
phi_base = cumsum(w); 
phi_base = phi_base / phi_base(end);
phi_shifted = mod(phi_base + theta_opt, 1);
X_k_phi = reparam_curve(X_k, phi_shifted);

% shoot geodesic
[X_shot, ~] = shoot_curve_s2(gamma_mean, P, a, b, nShootSteps);

% calculate SRVF mismatch
Q_phi  = srvf_s2(X_k_phi,nP);
Q_shot = srvf_s2(X_shot,nP);
E_match = sum(sum((Q_shot - Q_phi).^2, 2));

% smoothness penalty
Du = diff(u);
E_smooth = sum(Du.^2);

% area penalty
A_orig_raw = sphericalArea(X_k);
A_phi_raw  = sphericalArea(X_k_phi);

A_orig = min(A_orig_raw, 4*pi - A_orig_raw);
A_phi = min(A_phi_raw, 4*pi - A_phi_raw);

E_area = (A_orig - A_phi)^2;

% sum up cost function (total energy)
E = E_match + lambda_u * E_smooth + lambda_area * E_area;

end
