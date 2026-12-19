function [X_final, mean_curve_final, align_info] = ...
    karcher_alignment_axis(X_init, params)
% KARCHER_ALIGNMENT_AXIS
%   Optimally reparametrise and align spherical curve with mean curve
%
%   Input:
%     X_init: [nP x 3 x nSpec] array of curves on S2 after initial
%             alignment with axis vectors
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
%
%   Returns:
%     X_final: [nP x 3 x nSpec] array of optimally aligned curves on S2
%     mean_curve_final: [nP x 3] array of optimised mean curve points
%     align_info: struct containing information about each Karcher iteration 
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth


% extract temporary variables from params struct
a = params.a;
b = params.b;
lambda_u = params.lambda_u;
lambda_area = params.lambda_area;
nSteps = params.nShootSteps;
nC = params.nC;
tau      = params.tau;
maxiter  = params.maxiter;
patience = params.patience;

% preallocate variables
best_E   = Inf;
best_mean = [];
best_X    = [];
best_iter = NaN;
best_V    = NaN;

since_best = 0;

X_cur = X_init;
[nP,~,nSpec] = size(X_cur);

% build B-spline basis 
B_u = build_Bspline_basis(nP, nC);

% initialise struct for output
align_info = repmat(struct( ...
    'mean_curve', [], ...
    'per_specimen', [], ...
    'Vnorm', [], ...
    'E',[]), maxiter, 1);

fprintf('Karcher alignment in progress...\n');

% initialise mean curve
%mean_curve = mean_curve_intrinsic_s2(X_cur);
mean_curve = mean_curve_srvf_shoot_s2(X_cur, a, b, nSteps);

for it = 1:maxiter

    % ==== align each specimen to the current mean ==== % 

    X_aligned = zeros(size(X_cur));
    logmaps = zeros(size(X_cur));

    info_it = repmat(struct( ...
        'pT', [], ...
        'pN', [], ...
        'c', [], ...
        'phi', [], ...
        'X_reparam', [], ...
        'X_shot', [] ...
    ), nSpec, 1);
    
    % initialise and launch parallel workers
    parfor k = 1:nSpec
        X_k = squeeze(X_init(:,:,k)); % always start from initial curves, only use iterator to update mean/target curve
        res = align_to_mean_one( ...
            X_k, mean_curve, B_u, a, b, ...
            lambda_u, lambda_area, ...
            nSteps , nP);

        % carry forward the reparameterized curve
        X_aligned(:,:,k) = res.X_reparam;

        % logmap from mean to aligned curve
        logmaps(:,:,k) = curve_logmap_s2(mean_curve, res.X_reparam);

        % store results
        info_it(k).pT = res.pT;
        info_it(k).pN = res.pN;
        info_it(k).c  = res.c;
        info_it(k).phi = res.phi;
        info_it(k).X_reparam = res.X_reparam;
        info_it(k).X_shot = res.X_shot;
    end

    % ==== compute average tangent vector ==== % 

    V = mean(logmaps, 3);
    Vnorm = norm(V(:));

    % energy at current mean for current alignment
    E_old = karcher_energy(mean_curve, X_aligned);
    
    % start line search with initial values
    tau_try   = tau; 
    mean_best = mean_curve;
    E_best    = E_old;
    
    % find best tau to improve alignment
    while true
        mean_trial = expmap_s2_vec(mean_curve, tau_try * V); % slowly move into direction of V
        E_trial    = karcher_energy(mean_trial, X_aligned);
        
        % check if energy improved
        if E_trial < E_best
            mean_best = mean_trial; % accept this as best for this outer iteration
            E_best = E_trial;
        end

        % if we improved relative to E_old, stop
        if E_trial <= E_old
            break;
        end
        
        % otherwise half tau every step
        tau_try = tau_try * 0.5;
        if tau_try < 1e-4
            % step too small, give up further shrinking
            break;
        end
    end

    mean_curve = mean_best;
    E_current = E_best;

    % ==== print info and store optimisation parameters ==== % 

    fprintf('Karcher iteration %3.d: E = %9.4e, %cE =% 9.3e, ||V|| = %9.3e\n', ...
            it, E_current, 916, E_current - best_E, Vnorm);
    
    % ==== tracking of best-iterate purely on E (Karcher Energy) ==== % 

    if E_current < best_E
        best_E     = E_current;
        best_mean  = mean_curve;
        best_X     = X_aligned;   % aligned to that mean
        best_iter  = it;
        best_V     = Vnorm;
        since_best = 0;
    else
        since_best = since_best + 1;
    end

    align_info(it).mean_curve   = mean_curve;
    align_info(it).per_specimen = info_it;
    align_info(it).Vnorm = Vnorm;
    align_info(it).E = E_current;

    % update X_cur for next iteration
    X_cur = X_aligned;

    % stop if not improved after N number of iterations (drifting around
    % plateau)
    if since_best >= patience
        fprintf('Early stop: no improvement for %d iterations. ', patience);
        fprintf('Best iteration %d: E = %9.4e, ||V|| = %9.3e\n', ...
                best_iter, best_E, best_V);
        break;
    end
    
end

% ==== get final curves ==== % 

% fallback: use last iterate if nothing improved
if isempty(best_mean)
    best_mean = mean_curve;
    best_X    = X_aligned;
    best_E    = E_current;
    best_V    = Vnorm;
    best_iter = it;
end

% get aligned curves and mean
X_final = best_X;
mean_curve_final = best_mean;

if it == maxiter
    fprintf('Maximum iterations reached. Best iteration %d: E = %9.4e, ||V|| = %9.3e\n', ...
            best_iter, best_E, best_V);
end

end

