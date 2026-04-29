function P = build_full_momentum(X, pT, pN, nP)
% BUILD_FULL_MOMENTUM
%   Construct momentum from curve points and reparametrisation coefficients
%
%   Input:
%     X: [nP x 3] array of curve points on S2
%     pT: [nP x 1] tangential momentum coefficients
%     pN: [nP x 1] normal momentum coefficients
%     nP: number of points
%
%   Returns:
%     P: [nP x 3] array of momentum vectors
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% compute tangent directions 
T = compute_tangent_directions(X, nP);

% vectorized momentum construction
% P(i,:) = pT(i)*T(i,:) + pN(i)*X(i,:)
P = pT .* T + pN .* X;

end
