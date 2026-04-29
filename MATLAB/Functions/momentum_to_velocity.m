function V = momentum_to_velocity(X, P, a, b)
% MOMENTUM_TO_VELOCITY
%   % Calculate velocity from momentum using elastic metric
%
%   Input:
%     X: [nP x 3] array of (curve) points on S2
%     P: [nP x 3] array of momentum vectors
%     a, b: elastic metric parameters
%
%   Returns:
%     V: velocity
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% orthonormal component of momentum
% pN(i,:) = dot(P(i,:), X(i,:)) * X(i,:)
dotPX = sum(P .* X, 2); 
pN = dotPX .* X; 

% tangential component
pT = P - pN;

% elastic metric inversion 
vN = (1/a) * pN; % normal velocity
vT = (1/b) * pT; % tangential velocity

% total velocity
V = vN + vT;

end