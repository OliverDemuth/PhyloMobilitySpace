function Wnew = parallel_transport_s2_vec(W, X, Y)
% EXPMAP_S2_VEC
%   Vectorised parallel transport on S2
%
%   Input:
%     W: [nP x 3] array of momentum vectors
%     X: [nP x 3] array of old (curve) points on S2
%     Y: [nP x 3] array of new (curve) points on S2
%
%   Returns:
%     Wnew: [nP x 3] array of updated momentum vectors
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth

dotWY = sum(W .* Y, 2);
dotXY = sum(X .* Y, 2); 

coef = dotWY ./ max(1 + dotXY, 1e-12);

Wnew = W - coef .* (X + Y);
end