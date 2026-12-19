function [X_aligned, meta] = preprocess_curves(X_raw, dir_vecs, axis_vec)
% PREPROCESS_CURVES
%   Returns axis aligned curves and the alignment parameters. 
%
%   Input:
%     X_raw: [nP x 3 x nSpec] array of curves on S2
%     dir_vecs: [nSpec x 3] array of frechet mean coordinates
%     axis_vec: unit vector for alignment (e.g., [0 0 1])
%
%   Returns:
%     X_aligned: [nP x 3 x nSpec] array of aligned curves on S2
%     meta: struct containing alignment parameters
%   
%   Written by Oliver Demuth
%   Last updated 23.07.2026 - Oliver Demuth


% get number of curve points and number of specimens
[nP, ~, nSpec] = size(X_raw);

% preallocate variables
X_pre = zeros(size(X_raw));
X_aligned = zeros(size(X_raw));
meta = struct('R', [], 'shift', [], 'mu', [], 'flipped', []); 
meta = repmat(meta, nSpec, 1);

% cycle through specimens
for k = 1:nSpec
    Xk = squeeze(X_raw(:,:,k));

    % align mean direction to axis 
    [Xk_axis, Rk, flip] = align_curve_to_axis(Xk, dir_vecs(k,:), axis_vec);

    % store oriented curves
    X_pre(:,:,k) = Xk_axis;

    % store metadata
    meta(k).R = Rk; % rotation matrix
    meta(k).flipped = flip; % has curve direction been flipped
    meta(k).mu = dir_vecs(k,:); % mean direction of curve k (Frechet mean)
end

% get mean curve
M = mean_curve_intrinsic_s2(X_pre);

% cyclic shift alignment of curves with mean curve
for k = 1:nSpec
    Xk = squeeze(X_pre(:,:,k));
    [Xk_best, shift_k] = align_cyclic_to_mean(Xk, M, nP);
    X_aligned(:,:,k) = Xk_best;
    meta(k).shift = shift_k;
end

end