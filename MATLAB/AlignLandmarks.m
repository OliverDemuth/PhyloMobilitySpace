% AlignLandmarks.m
%   This script performs a pseudo-GPA and aligns (i.e., slides) 
%   landmarks along their curves on the surface of a unit sphere using 
%   Elastic Shape Analysis. It assumes that all curves have an equal 
%   number of points which are represented as sets of XYZ 3D coordinates 
%   (multiple curves can be represented in a single file). This script 
%   calculates the intrinsic mean curve (Fréchet mean) accross all 
%   specimens and iteratively aligns the individual curve points with 
%   the mean curve while minimising the Karcher energy, thus the curve 
%   points are homologised and optimally aligned along the curve path in
%   relation to the Fréchet mean. The curves are then statistically 
%   analysed through (Riemannian) Spherical Functional Principal Component
%   Analysis (SFPCA).
%
%   Written by Oliver Demuth
%
%   Last updated 24.07.2026 - Oliver Demuth

clc;
clear;
%close all;

% load data
DataDir = '/Users/itz/Documents/Cambridge/PhD/Data_Chapter_03/Submission/Dataset/Output/';

% get file paths
files = dir(append(DataDir,'LM/*.csv'));
fullpaths = string(fullfile({files.folder}, {files.name}));

% get specimen names from file names (Assuming Genus_species_Joint_[...].csv)
specimenNames = erase(string({files.name}),'.csv');
specimenNames = split(specimenNames,'_');
Joint = unique(specimenNames(1,:,2));
Specimens = specimenNames(1,:,1).';
nSpec = length(Specimens);

% load specimens into 3D array
specimens = [];
for i = 1:nSpec
    specimens(:,:,i) = readmatrix(fullpaths(i),'NumHeaderLines', 1);
end

dirFile = append(Joint,'_dir_axes.csv');

% load axes information from specimens
dirTable = readtable(append(DataDir,dirFile));
dirLabels = strrep(string(table2array(dirTable(:,1))),"_"," ");
dirVecs = table2array(dirTable(:,2:end));
[~, dirSort] = ismember(Specimens, dirLabels);
dirVecs = dirVecs(dirSort,:);

col = parula(nSpec);

% initial alignment of curves with respective axes through their intrinsic Frechet mean
dir = eye(3);
[X_curves, X_meta] = preprocess_curves(specimens(:,1:3,:),dirVecs(:,1:3),dir(1,:));
[Y_curves, Y_meta] = preprocess_curves(specimens(:,4:6,:),dirVecs(:,4:6),dir(2,:));
[Z_curves, Z_meta] = preprocess_curves(specimens(:,7:9,:),dirVecs(:,7:9),dir(3,:));

%% curve matching

% This step will take several minutes to run

% define parameters for curve matching
params = struct();
params.a = 1.0;              % elastic metric parameter
params.b = 0.5;              % elastic metric parameter
params.lambda_u = 1e-1;      % smoothness penalty on u(t) (1e-3)
params.lambda_area = 1e+1;   % area preservation penalty (1e-2)
params.nShootSteps = 10;     % number of steps in geodesic shooting
params.maxiter = 300;        % Karcher iterations
params.patience = 50;        % Convergence iterations, look for best E after reaching basin
params.tau = 0.1;            % steepness of descent; large tau can result in overshooting
params.nC = 20;              % number of periodic B-spline basis functions (excluding constant)

[X_final, X_mean, X_info] = karcher_alignment_axis(X_curves, params);
[Y_final, Y_mean, Y_info] = karcher_alignment_axis(Y_curves, params);
[Z_final, Z_mean, Z_info] = karcher_alignment_axis(Z_curves, params);

% rotate specimens back to original frame
X_rotated = rotate_back_all(X_final,X_meta);
Y_rotated = rotate_back_all(Y_final,Y_meta);
Z_rotated = rotate_back_all(Z_final,Z_meta);

% get final mean curve
X_mean_orig = rotate_back_mean(X_mean,X_meta);
Y_mean_orig = rotate_back_mean(Y_mean,Y_meta);
Z_mean_orig = rotate_back_mean(Z_mean,Z_meta);


%% plot optimised curves

figX = plotCurves(X_rotated,X_mean_orig,Specimens,col,true);
ax = gca;
hold(ax,"on");
plot3([0 1], [0 0], [0 0], 'r', 'LineWidth', 2);
plot3([0 0], [0 1], [0 0], 'g', 'LineWidth', 2);
plot3([0 0], [0 0], [0 1], 'b', 'LineWidth', 2);
hold off;
hLegend = findobj(gcf, 'Type', 'Legend');
hLegend.String((end-2):end) = []; % drop axes from legend
view(45,30)

figY = plotCurves(Y_rotated,Y_mean_orig,Specimens,col,true);
ax = gca;
hold(ax,"on");
plot3([0 1], [0 0], [0 0], 'r', 'LineWidth', 2);
plot3([0 0], [0 1], [0 0], 'g', 'LineWidth', 2);
plot3([0 0], [0 0], [0 1], 'b', 'LineWidth', 2);
hold off;
hLegend = findobj(gcf, 'Type', 'Legend');
hLegend.String((end-2):end) = []; % drop axes from legend

figZ = plotCurves(Z_rotated,Z_mean_orig,Specimens,col,true);
ax = gca;
hold(ax,"on");
plot3([0 1], [0 0], [0 0], 'r', 'LineWidth', 2);
plot3([0 0], [0 1], [0 0], 'g', 'LineWidth', 2);
plot3([0 0], [0 0], [0 1], 'b', 'LineWidth', 2);
hold off;
hLegend = findobj(gcf, 'Type', 'Legend');
hLegend.String((end-2):end) = []; % drop axes from legend
%%
exportgraphics(figX,append(DataDir,'Plots/X_aligned.pdf'),'ContentType','vector');
exportgraphics(figY,append(DataDir,'Plots/Y_aligned.pdf'),'ContentType','vector');
exportgraphics(figZ,append(DataDir,'Plots/Z_aligned.pdf'),'ContentType','vector');

%% prepare data for Riemannian Functional Principal Component Analysis (RFPCA)

% get all data and mean curves into correct arrays
data_curves = permute(cat(4,X_rotated,Y_rotated,Z_rotated), [4, 2, 1, 3]); % shape (curves,coords,nPoints,specimens)
mean_curves = permute(cat(3,X_mean_orig,Y_mean_orig,Z_mean_orig),[3,2,1]); % shape (curves,coords,nPoints)

% run spherical RFPCA
rfpca = RFPCA(mean_curves, data_curves, Inf);

% extract sfPCA information
scores = rfpca.scores.';
lambda = rfpca.Lambda.';
var_exp = lambda/sum(lambda);
exp_table = vertcat(scores,lambda,var_exp);

% prepare data for export
nCol = size(scores,2);
columns = 1:nCol;
Vars = repmat("Comp",nCol,1);
VarNames = append(Vars,string(columns'));
Rows = vertcat(Specimens,'lambda','var_exp');

scores_table = array2table(exp_table,'VariableNames', VarNames, 'RowNames', Rows);

%export sfPC scores
exportfilename = append(DataDir,Joint,'_PC_scores.csv');
writetable(scores_table,exportfilename,'WriteRowNames',true)


%% plot PC scores (mobility space)

dim1 = 1;
dim2 = 2;
dim3 = 3;
dim4 = 4;

% plot sfPC1 vs. sfPC2
figure();
scatter(scores(:,dim1),scores(:,dim2),'Marker','.','SizeData', 100);
text(scores(:,dim1)+0.25,scores(:,dim2),Specimens);
xlabel(append('\itf\rmPC ', string(dim1),': ', string(round(var_exp(dim1)*100,2)),'%'))
ylabel(append('\itf\rmPC ', string(dim2),': ', string(round(var_exp(dim2)*100,2)),'%'))
yline(0);
xline(0);

% plot sfPC1 vs. sfPC3
figure();
scatter(scores(:,dim1),scores(:,dim3),'Marker','.','SizeData', 100);
text(scores(:,dim1)+0.25,scores(:,dim3),Specimens);
xlabel(append('\itf\rmPC ', string(dim1),': ', string(round(var_exp(dim1)*100,2)),'%'))
ylabel(append('\itf\rmPC ', string(dim3),': ', string(round(var_exp(dim3)*100,2)),'%'))
yline(0);
xline(0);

% plot sfPC1 vs. sfPC4
figure();
scatter(scores(:,dim1),scores(:,dim4),'Marker','.','SizeData', 100);
text(scores(:,dim1)+0.25,scores(:,dim4),Specimens);
xlabel(append('\itf\rmPC ', string(dim1),': ', string(round(var_exp(dim1)*100,2)),'%'))
ylabel(append('\itf\rmPC ', string(dim4),': ', string(round(var_exp(dim4)*100,2)),'%'))
yline(0);
xline(0);

% plot sfPC1 vs. sfPC5
figure();
scatter(scores(:,dim1),scores(:,dim5),'Marker','.','SizeData', 100);
text(scores(:,dim1)+0.25,scores(:,dim5),Specimens);
xlabel(append('\itf\rmPC ', string(dim1),': ', string(round(var_exp(dim1)*100,2)),'%'))
ylabel(append('\itf\rmPC ', string(dim5),': ', string(round(var_exp(dim5)*100,2)),'%'))
yline(0);
xline(0);

% plot sfPC2 vs. sfPC3
figure();
scatter(scores(:,dim2),scores(:,dim3),'Marker','.','SizeData', 100);
text(scores(:,dim2)+0.25,scores(:,dim3),Specimens);
xlabel(append('\itf\rmPC ', string(dim2),': ', string(round(var_exp(dim2)*100,2)),'%'))
ylabel(append('\itf\rmPC ', string(dim3),': ', string(round(var_exp(dim3)*100,2)),'%'))
yline(0);
xline(0);



%% get extreme shapes

method = 2; % (1) lambda (variance) or (2) extreme points
mode = 0; % (0) zeros or (1) mean scores for score vectors

% number of RFPC axes to plot
K = 3; % K <= size(scores,1);

for j = 1:K
    min_shapes = rfpca.extremes(j,method,mode).min;
    min_shapes = vertcat(min_shapes,min_shapes(1,:,:)); % append first point again for plotting

    max_shapes = rfpca.extremes(j,method,mode).max;
    max_shapes = vertcat(max_shapes,max_shapes(1,:,:)); % append first point again for plotting
    
    % plot minimum
    PCmin = makeROMFigure(min_shapes(:,:,1).',min_shapes(:,:,2).',min_shapes(:,:,3).');
    axis off;
    exportgraphics(PCmin,append(DataDir,'Plots/PC',string(j),'_min.pdf'),'ContentType','vector');
    
    % plot maximum
    PCmax = makeROMFigure(max_shapes(:,:,1).',max_shapes(:,:,2).',max_shapes(:,:,3).');
    axis off;
    exportgraphics(PCmax,append(DataDir,'Plots/PC',string(j),'_max.pdf'),'ContentType','vector');
end


%% calculate distance matrices between taxa

% get dimenions of curves
[nC, ~, nP, nSpec] = size(data_curves);

% Curve-based spherical distance matrix in radians (average distance
% across all curve points of any two specimens)
Dc = zeros(nSpec, nSpec); 

for i = 1:nSpec
    for j = i+1:nSpec % offset specimen

        d2_sum = 0;
        
        % cycle through curves
        for c = 1:nC
            Xi = squeeze(data_curves(c,:,:,i)); % [3 x nP]
            Xj = squeeze(data_curves(c,:,:,j)); % [3 x nP]

            dots = sum(Xi .* Xj, 1);
            dots = max(min(dots,1),-1); % numerical safety

            dist = acos(dots); % [1 x nP], radians
            d2_sum = d2_sum + mean(dist.^2);
        end

        Dc(i,j) = sqrt(d2_sum / nC); % get mean distance
        Dc(j,i) = Dc(i,j); % squared matrix entry
    end
end

% Score-based Euclidean distance matrix
Ds = squareform(pdist(scores, 'euclidean'));

% compare euclidean with curve-based spherical distance
Dc_vec = Dc(:);
Ds_vec = Ds(:);

rho_spearman = corr(Dc_vec, Ds_vec, 'type', 'spearman');
rho_pearson  = corr(Dc_vec, Ds_vec, 'type', 'pearson');

fprintf('Spearman correlation (rank): %.4f\n', rho_spearman);
fprintf('Pearson correlation (linear): %.4f\n', rho_pearson);
fprintf('Adjusted R-squared: %.4f\n',fitlm(Dc_vec,Ds_vec).Rsquared.Adjusted);

% plot distance matrices against each other (i.e., they are basically 
% identical)
figure;
scatter(Ds_vec, Dc_vec, 12, 'filled');
xlabel('Score-space distance');
ylabel('Curve-space (spherical) distance');
title('Relationship between PCA score distances and spherical curve distances');
grid on;

% plot spherical distance matrix
figure;
image(Dc,'CDataMapping','scaled')
xticklabels(Specimens)  
yticklabels(Specimens)
colormap;
colorbar;

% plot RFPC score-based Euclidean distance matrix
figure;
image(Ds,'CDataMapping','scaled')
xticklabels(Specimens)
yticklabels(Specimens)
colormap;
colorbar;

