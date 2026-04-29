function [X_new, P_new] = shoot_curve_s2(X, P, a, b, nSteps)
% SHOOT_CURVE_S2
%   Geodesic shooting on S2
%
%   Input:
%     X: [nP x 3] array of (curve) points on S2
%     P: [nP x 3] array of momentum vectors
%     a, b: elastic metric parameters
%     nSteps: number of time steps
%
%   Returns:
%     X_new: [nP x 3] array of updated (curve) points on S2
%     P_new: [nP x 3] array of updated momentum vectors
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


dt = 1 / nSteps;

X_new = X;
P_new = P;

for k = 1:nSteps

    % velocity from momentum
    V = momentum_to_velocity(X_new, P_new, a, b);

    % update curve using vectorised exp map
    X_old = X_new;
    X_new = expmap_s2_vec(X_old, dt * V);

    % parallel transport momentum
    P_new = parallel_transport_s2_vec(P_new, X_old, X_new);

    % project momentum back to tangent space
    dotPX = sum(P_new .* X_new, 2);
    P_new = P_new - dotPX .* X_new;
end

end
