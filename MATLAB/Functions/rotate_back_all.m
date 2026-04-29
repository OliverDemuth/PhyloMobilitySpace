function X_final_orig = rotate_back_all(X_aligned_final, meta)
% ROTATE_BACK_ALL
%   Rotates all curves back to their original orientation
%
%   Input:
%     X_aligned_final: [nP x 3 x nSpec] array of curves on S2
%     meta: struct containing alignment parameters
%
%   Returns:
%     X_final_orig: [nP x 3 x nSpec] array of curves on S2
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% preallocate array
dims = size(X_aligned_final);
X_final_orig = zeros(dims);

% for each specimen rotate curve back based on inverse of stored rotation 
% matrix
for k = 1:dims(3)
    Rk = meta(k).R;
    Xk = squeeze(X_aligned_final(:,:,k));
    X_final_orig(:,:,k) = (Rk' * Xk')';
end

end
