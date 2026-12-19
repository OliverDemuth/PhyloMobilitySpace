function X_recon = reconstruct_curves_from_scores(scores, rfpca, K)
% RECONSTRUCT_CURVES_FROM_SCORES
%   Get spherical curves from RFPCA scores
%
%   Input:
%     scores: [nPC x 1] scores of specimen in question
%     rfpca: output struct of RFPCA
%     K: number of PCs to use for reconstruction
%
%   Returns:
%     X_recon: [nC x 3 x nP] array of reconstructed curves on S2
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% build tangent vector from scores
Phi = rfpca.Phi;
V_mean = rfpca.V_mean;

% clamp K to available PCs
K = min(K, size(Phi,2));

% get tangent vector in long form
v = V_mean + Phi(:,1:K) * scores(1:K);

% reshape vector into curve form
[nC, ~, nP] = size(rfpca.mean_curves);
V_full = reshape(v, [nC, 3, nP]);

% project each curve back onto S2 with exponential map
X_recon = zeros(nC, 3, nP);

for c = 1:nC
    mean_c = squeeze(rfpca.mean_curves(c,:,:)).';
    Vc     = squeeze(V_full(c,:,:)).';
    X_recon(c,:,:) = expmap_s2_vec(mean_c, Vc).';
end

% reorder dimensions
X_recon = permute(X_recon, [3,2,1]);

end
