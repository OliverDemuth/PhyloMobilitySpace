function result = align_to_mean_one(X_k, gamma_mean, B_u, a, b, ...
                                    lambda_u, lambda_area, ...
                                    nShootSteps, nP)
% ALIGN_TO_MEAN_ONE
%   Per-specimen alignment (shooting + reparametrisation)
%
%   Input:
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
%     result: struct containing the optimisation outputs and
%             reparametrisation information for optimal alignment
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% get number of curves
nC = size(B_u,2);

% initial momentum + reparam coefficients
pT0 = zeros(nP,1);
pN0 = zeros(nP,1);
c0  = zeros(nC,1);
theta0 = 0;

% define initial guess
x0 = [pT0; pN0; c0; theta0];

% setup optimiser function
obj = @(x) energy_specimen(x, X_k, gamma_mean, B_u, ...
                           a, b, lambda_u, lambda_area, ...
                           nShootSteps, nP);

% set optimiser options
opts = optimoptions('fminunc','Algorithm','quasi-newton', ...
                    'Display','off','MaxIterations',200);

% run optimiser
x_opt = fminunc(obj, x0, opts);

% split optimisation variable
pT_opt = x_opt(1:nP);
pN_opt = x_opt(nP+1:2*nP);
c_opt  = x_opt(2*nP+1:end-1);
theta_opt = x_opt(end);

% build full 3D momentum
P_opt = build_full_momentum(gamma_mean, pT_opt, pN_opt, nP);

% build phi
u  = B_u * c_opt;
w  = exp(u); w = w / sum(w);

phi_base = cumsum(w); 
phi_base = phi_base / phi_base(end);
phi_shifted = mod(phi_base + theta_opt, 1);

% reparametrise curve based on optimal parameters and shift
X_k_phi = reparam_curve(X_k, phi_shifted);

% shoot geodesic
[X_shot, P_shot] = shoot_curve_s2(gamma_mean, P_opt, a, b, nShootSteps);

% collect results for 
result.pT = pT_opt;
result.pN = pN_opt;
result.c  = c_opt;
result.phi = phi_shifted;
result.X_reparam = X_k_phi;
result.X_shot = X_shot;
result.P_shot = P_shot;

end


