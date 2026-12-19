function mean_orig = rotate_back_mean(mean_aligned, meta)
% ROTATE_BACK_MEAN
%   Rotates the mean curve based on the rotation matrices of the specimens
%
%   Input:
%     mean_aligned: [nP x 3] aligned mean curve
%     meta: struct containing alignment parameters
%
%   Returns:
%     mean_orig_orig: [nP x 3 ] mean curve in anatomical/original frame
%   
%   Written by Oliver Demuth
%   Last updated 25.06.2026 - Oliver Demuth


% number of specimens
nSpec = size(meta,1);

% extract rotation matrices and compute mean rotation
Rs = zeros(3,3,nSpec);
for k = 1:nSpec
    Rs(:,:,k) = meta(k).R;
end
Rbar = mean_rotation(Rs);

% rotate the mean curve back using the mean rotation
mean_orig = (Rbar' * mean_aligned')';

end
