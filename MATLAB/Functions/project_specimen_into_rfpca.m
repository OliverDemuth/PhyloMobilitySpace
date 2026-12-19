function scores_specimen = project_specimen_into_rfpca(specimen_curves, params, rfpca)
% PROJECT_SPECIMEN_INTO_RFPCA
%   Align new curves with mean curves and project into RFPCA and extract 
%   new scores
%
%   Input:
%     specimen_curves: [nC x 3 x nP] array of curves on S2
%     params: struct representing alignment and optimiser parameters with 
%             fields:
%               a, b         elastic metric parameters
%               lambda_u     smoothness penalty on u(t)
%               lambda_area  area penalty
%               nShootSteps  number of steps in geodesic shooting
%               maxiter      maximal number of Karcher iterations
%               patience     convergence iterations (look for best E after reaching basin)
%               tau          steepness of descent
%               nC           number of periodic B-spline basis functions
%     rfpca: output struct of RFPCA
%
%   Returns:
%     X_recon: [nC x 3 x nP] array of reconstructed curves on S2
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% get dimensions of curves
[nC, ~, nP] = size(specimen_curves);

% get mean curves from RFPCA
mean_curves = rfpca.mean_curves;

% define axis vectors
axis_vec = eye(3);

% align both (specimen and mean) curves with respective axis
spec_axis = zeros(nC, 3, nP);
mean_axis = zeros(nC, 3, nP);
R_all = zeros(3,3,nC);

% cycle through axes/curves
for c = 1:nC
    % Specimen
    Xc = squeeze(specimen_curves(c,:,:)).';
    [Xc_axis, Rk, ~] = align_curve_to_axis(Xc, axis_vec(c,:));
    spec_axis(c,:,:) = Xc_axis.';
    R_all(:,:,c) = Rk;

    % Mean curve (we ignore its rotation matrix)
    Mc = squeeze(mean_curves(c,:,:)).';
    [Mc_axis, ~, ~] = align_curve_to_axis(Mc, axis_vec(c,:));
    mean_axis(c,:,:) = Mc_axis.';
end

% align each specimen curve to each mean curve (in axis frame)
B_u = build_Bspline_basis(nP, params.nC);
spec_aligned_axis = zeros(nC, 3, nP);

% cycle through axes/curves
for c = 1:nC
    Xc_axis = squeeze(spec_axis(c,:,:)).';
    Mc_axis = squeeze(mean_axis(c,:,:)).';

    res = align_to_mean_one( ...
        Xc_axis, Mc_axis, B_u, ...
        params.a, params.b, ...
        params.lambda_u, params.lambda_area, ...
        params.nShootSteps, nP);

    spec_aligned_axis(c,:,:) = res.X_reparam.'; % transposed result curve
end

% rotate aligned specimen back into original frame using stored Rk
spec_aligned = zeros(nC, 3, nP);

% cycle through axes/curves
for c = 1:nC
    Xc_axis_aligned = squeeze(spec_aligned_axis(c,:,:));
    Rk = R_all(:,:,c);
    spec_aligned(c,:,:) = (Rk' * Xc_axis_aligned);
end

% logmap specimen to tangent space of original mean curves
V_spec = zeros(nC, 3, nP);

% cycle through axes/curves
for c = 1:nC
    mean_c = squeeze(mean_curves(c,:,:)).'; % original mean
    Xc     = squeeze(spec_aligned(c,:,:)).'; % aligned specimen
    V_spec(c,:,:) = curve_logmap_s2(mean_c, Xc).';
end

% vectorise, centre, and project onto RFPCA eigenfunctions
v = V_spec(:);
v_centered = v - rfpca.V_mean;
scores_specimen = rfpca.Phi' * v_centered; % final RFPC scores

end

