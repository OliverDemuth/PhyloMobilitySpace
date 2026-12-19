function rfpca = RFPCA(mean_curves, X_all, nPC)
% RFPCA
%   Riemannian (spherical) functional principal component analysis 
%
%   Input:
%     mean_curves: [nC x 3 x nP] array of mean curves for each axis on S2
%     X_all: [nC x 3 x nP x nSpec] array of curves on S2
%     nPC: number of principal components to keep
%
%   Returns:
%     rfpca: output struct of RFPCA
%   
%   Written by Oliver Demuth
%   Last updated 25.06.2026 - Oliver Demuth


% get dimensions of X_all
[nC, ~, nP, nSpec] = size(X_all);

% ==== log-map all curves into tangent space ==== %

V_all = zeros(nC, 3, nP, nSpec);

% cycle through each boundary (e.g., X, Y and Z)
for c = 1:nC 
    mean_c = squeeze(mean_curves(c,:,:)).';
    for k = 1:nSpec
        X_ck = squeeze(X_all(c,:,:,k)).';
        V_all(c,:,:,k) = curve_logmap_s2(mean_c, X_ck).'; % calculate pointwise tangent vectors
    end
end

% ==== vectorise into matrix for FPCA ==== %

totalDim = nC * 3 * nP;
V_mat = reshape(V_all, [totalDim, nSpec]);
maxPC = min(totalDim, nSpec - 1);

% determine number of PCs to keep
if isinf(nPC)
    nPC = maxPC;
else
    nPC = min(nPC, maxPC);
end

% ==== centre data ==== %

V_mean = mean(V_mat, 2);
Vc = V_mat - V_mean;

% ==== SVD-based FPCA ==== %

[U, S, ~] = svd(Vc / sqrt(nSpec - 1), 'econ');
Lambda = diag(S).^2;
Phi = U(:,1:nPC);
Lambda = Lambda(1:nPC);
scores = Phi.' * Vc;

% ==== reshape eigenfunctions back into curve form ==== %

Phi_curves = reshape(Phi, [nC, 3, nP, nPC]);

% ==== reconstruction helper ==== %

rfpca.reconstruct = @(k, K) reconstruct_curves_from_scores(... 
    scores(:,k), struct('Phi',Phi,'V_mean',V_mean,'mean_curves',mean_curves), K);

% ==== reconstruction of extremes (min/max scores) ==== %

rfpca.extremes = @(j, m, n) reconstruct_extremes( ...
    mean_curves, Phi, V_mean, scores, j, m, n);

% ==== gather and return output ==== %

rfpca.mean_curves = mean_curves;
rfpca.Phi = Phi;
rfpca.Phi_curves = Phi_curves;
rfpca.Lambda = Lambda;
rfpca.scores = scores;
rfpca.V_mean = V_mean;

end
