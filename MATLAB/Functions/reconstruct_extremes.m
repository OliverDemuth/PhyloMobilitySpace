function ext = reconstruct_extremes(mean_curves, Phi, V_mean, scores, j, method, mode)
% RECONSTRUCT_EXTREMES
%   Get extreme shapes from Riemannian (spherical) functional principal 
%   component analysis
%
%   Input:
%     mean_curves: [nC x 3 x nP] array of mean curves for each axis on S2
%     Phi: principal axes in the tangent space
%     V_mean: centre (mean tangent space vector)
%     scores: RFPC scores of the specimens
%     j: principal component axis
%     method: min/max reconstruction method (1) lambda (variance) or (2) extreme points
%     mode: zeros (0) or mean scores (1) for the calculation of the remaining scores
%     
%
%   Returns:
%     ext: struct containing [nC x 3 x nP] arrays of the RFPC axis extremes 
%          (minimum and maximum curves)
%   
%   Written by Oliver Demuth
%   Last updated 25.06.2026 - Oliver Demuth


% number of PCs
nPC = size(Phi, 2);

% build score vectors from zeros
if mode == 0
    score_plus  = zeros(nPC,1); 
    score_minus = zeros(nPC,1); 

% build score vectors from mean scores
elseif mode == 1
    score_plus  = mean(scores,1)'; 
    score_minus = mean(scores,1)'; 
end

% reconstruct from variance
if method == 1
    % eigenvalue estimate for PC j
    lambda_j = var(scores(j,:));
    
    % amplitude for extremes
    c = 2 * sqrt(lambda_j);

    % set index j to amplitude
    score_plus(j)  = +c;
    score_minus(j) = -c;

% reconstruct from extreme values    
elseif method == 2
    % set index j to extreme values
    score_plus(j)  = max(scores(j,:));
    score_minus(j) = min(scores(j,:));
end

% reconstruct using the vectorised PCA representation
ext.max = reconstruct_curves_from_scores(score_plus,  ...
    struct('Phi',Phi,'V_mean',V_mean,'mean_curves',mean_curves), nPC);
ext.min = reconstruct_curves_from_scores(score_minus, ...
    struct('Phi',Phi,'V_mean',V_mean,'mean_curves',mean_curves), nPC);

end