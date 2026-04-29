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
%   analysed using a (Riemannian) Spherical Functional Principal 
%   Component Analysis (SFPCA).
%
%   Written by Oliver Demuth
%
%   Last updated 29.04.2026 - Oliver Demuth

clc;
clear;
close all;

% load data
specimens = [];
specimens(:,:,1) = csvread('DDT09_Shoulder_Landmarks_2.csv',1);
specimens(:,:,2) = csvread('RLP_Shoulder_Landmarks_2.csv',1); 
specimens(:,:,3) = csvread('OLD1_Shoulder_Landmarks_2.csv',1); 
specimens(:,:,4) = csvread('OSD1_Shoulder_Landmarks_2.csv',1);
specimens(:,:,5) = csvread('OOC1_Shoulder_Landmarks_2.csv',1);
specimens(:,:,6) = csvread('OSG1_Shoulder_Landmarks_2.csv',1);
specimens(:,:,7) = csvread('OMS3_Shoulder_Landmarks_2.csv',1);
specimens(:,:,8) = csvread('ODP1_Shoulder_Landmarks_2.csv',1);
specimens(:,:,9) = csvread('OSH1_Shoulder_Landmarks_2.csv',1);
specimens(:,:,10)= csvread('OTO1_Shoulder_Landmarks_2.csv',1);
specimens(:,:,11)= csvread('OCM1_Shoulder_Landmarks_2.csv',1);

Joint = "Shoulder";
Specimens = [  "DDT09";   "ORLP";   "OLD1";   "OSD1";   "OOC1";   "OSG1";   "OMS3";   "ODP1";   "OSH1";   "OTO1";   "OCM1"];
col =       ['#8c1b22';'#d76634';'#f39423';'#cbb168';'#88a6bf';'#6a8497';'#1f7a8b';'#3a6b73';'#18674d';'#0a815f';'#5fbfa2'];

% initial alignment of curves with respective axes through their intrinsic Frechet mean
dir = eye(3);
[X_curves, X_meta] = preprocess_curves(specimens(:,1:3,:),dir(1,:));
[Y_curves, Y_meta] = preprocess_curves(specimens(:,4:6,:),dir(2,:));
[Z_curves, Z_meta] = preprocess_curves(specimens(:,7:9,:),dir(3,:));

%% calculate spherical anisotropy indices

nSpec = length(Specimens);
anisotropy = zeros(nSpec, 3);

for j = 1:length(Specimens)
    xc = X_curves(:,:,j);
    Vx = logmap_s2_vec(dir(1,:), xc);
    x_eig = eig(Vx' * Vx);
    anisotropy(j,1) = x_eig(3)/x_eig(2); % anisotropy index

    yc = Y_curves(:,:,j);
    Vy = logmap_s2_vec(dir(2,:), yc);
    y_eig = eig(Vy' * Vy);
    anisotropy(j,2) = y_eig(3)/y_eig(2); % anisotropy index

    zc = Z_curves(:,:,j);
    Vz = logmap_s2_vec(dir(3,:), zc);
    z_eig = eig(Vz' * Vz);
    anisotropy(j,3) = z_eig(3)/z_eig(2); % anisotropy index

end

anisotropy_table = array2table(anisotropy,'VariableNames', ["Kx","Ky","Kz"], 'RowNames', Specimens);
%writetable(anisotropy_table,'anisotropy.csv','WriteRowNames',true)

%% plot exemplary figure for anisotropy indices

specimenIdx = 11; % Pica

% project points on tangent plane
Vz_proj = logmap_s2_vec(dir(3,:), Z_curves(:,:,specimenIdx)) + dir(3,:);
Vz_rot =  (Z_meta(specimenIdx).R' * Vz_proj')';
V_plane = [[2,2,1];[-2,2,1];[-2,-2,1];[2,-2,1]] * Z_meta(specimenIdx).R; % 

% get axes of largest variation on tangent plane (lambda)
[U,~,~] = svd(Vz_rot');
axis1 = U(:,2);
axis2 = U(:,3); 
offset = (Z_meta(specimenIdx).R' * dir(:,3))';
line1 = [-5*axis1.'; 5*axis1.'] + offset; 
line2 = [-5*axis2.'; 5*axis2.'] + offset;

anisotropy_fig = figure();
sph = icosphere(3);

hold on

% plot sphere
hSphere = patch('Faces', sph.Faces, 'Vertices', 0.98*sph.Vertices);
hSphere.FaceColor = [1, 1, 1];
hSphere.FaceAlpha = 0.2;
hSphere.EdgeAlpha = 0.05;

% plot individual curve points
scatter3(specimens(:,1,specimenIdx),specimens(:,2,specimenIdx),specimens(:,3,specimenIdx),'.','CData', [0.8 0.2 0.2],'SizeData',30,'MarkerFaceAlpha',0.3,'MarkerEdgeAlpha',0.3); 
scatter3(specimens(:,4,specimenIdx),specimens(:,5,specimenIdx),specimens(:,6,specimenIdx),'.','CData', [0.2 0.8 0.2],'SizeData',30,'MarkerFaceAlpha',0.3,'MarkerEdgeAlpha',0.3); 
scatter3(specimens(:,7,specimenIdx),specimens(:,8,specimenIdx),specimens(:,9,specimenIdx),'.','CData', [0.2 0.2 0.8],'SizeData',50); 
scatter3(Vz_rot(:,1),Vz_rot(:,2),Vz_rot(:,3),'.','CData', [0,0,0],'SizeData',50); % plot points on tangent plane 

plot3([0 1], [0 0], [0 0], 'r', 'LineWidth', 2);
plot3([0 0], [0 1], [0 0], 'g', 'LineWidth', 2);
plot3([0 0], [0 0], [0 1], 'b', 'LineWidth', 2);
plot3(line1(:,1), line1(:,2), line1(:,3), 'k-', 'LineWidth', 1)
plot3(line2(:,1), line2(:,2), line2(:,3), 'k-', 'LineWidth', 1)

p = patch(V_plane(:,1),V_plane(:,2),V_plane(:,3),[0.2 0.2 0.8]);
p.FaceAlpha = 0.1;

hold off
axis equal; 

axisBounds = [floor(min(min(Vz_rot,-1),[],1)*11)/10; ... % lower axis bounds
              ceil(max(max(Vz_rot,1),[],1)*11)/10]; % upper axis bounds
axis(axisBounds);
view(135,30);
xlabel('X'); ylabel('Y'); zlabel('Z');

%exportgraphics(anisotropy_fig,append('Plots/',Specimens(specimenIdx),'_anisotropy.pdf'),'ContentType','vector');

%% curve matching

% This step will take several minutes to run

% define parameters for curve matching
params = struct();
params.a = 1.0;              % elastic metric parameter
params.b = 0.5;              % elastic metric parameter
params.lambda_u = 1e-3;      % smoothness penalty on u(t)
params.lambda_area = 1e-2;   % area preservation penalty
params.nShootSteps = 10;     % number of steps in geodesic shooting
params.maxiter = 300;        % Karcher iterations
params.patience = 100;       % Convergence iterations, look for best E after reaching basin
params.tau = 0.1;            % steepness of descent; large tau can result in overshooting
params.nC = 20;              % number of periodic B-spline basis functions (excluding constant)

[X_final, X_mean, X_info] = karcher_alignment_axis(X_curves, params);
[Y_final, Y_mean, Y_info] = karcher_alignment_axis(Y_curves, params);
[Z_final, Z_mean, Z_info] = karcher_alignment_axis(Z_curves, params);

% rotate specimens back to original frame

X_rotated = rotate_back_all(X_final,X_meta);
Y_rotated = rotate_back_all(Y_final,Y_meta);
Z_rotated = rotate_back_all(Z_final,Z_meta);

%% plot optimised curves

figX = plotCurves(X_rotated,mean_curve_intrinsic_s2(X_rotated),Specimens,col,true);
ax = gca;
hold(ax,"on");
plot3([0 1], [0 0], [0 0], 'r', 'LineWidth', 2);
plot3([0 0], [0 1], [0 0], 'g', 'LineWidth', 2);
plot3([0 0], [0 0], [0 1], 'b', 'LineWidth', 2);
hold off;
hLegend = findobj(gcf, 'Type', 'Legend');
hLegend.String((end-2):end) = []; % drop axes from legend
view(45,30)

figY = plotCurves(Y_rotated,mean_curve_intrinsic_s2(Y_rotated),Specimens,col,true);
ax = gca;
hold(ax,"on");
plot3([0 1], [0 0], [0 0], 'r', 'LineWidth', 2);
plot3([0 0], [0 1], [0 0], 'g', 'LineWidth', 2);
plot3([0 0], [0 0], [0 1], 'b', 'LineWidth', 2);
hold off;
hLegend = findobj(gcf, 'Type', 'Legend');
hLegend.String((end-2):end) = []; % drop axes from legend

figZ = plotCurves(Z_rotated,mean_curve_intrinsic_s2(Z_rotated),Specimens,col,true);
ax = gca;
hold(ax,"on");
plot3([0 1], [0 0], [0 0], 'r', 'LineWidth', 2);
plot3([0 0], [0 1], [0 0], 'g', 'LineWidth', 2);
plot3([0 0], [0 0], [0 1], 'b', 'LineWidth', 2);
hold off;
hLegend = findobj(gcf, 'Type', 'Legend');
hLegend.String((end-2):end) = []; % drop axes from legend


%% plot landmark sliding figure

sliding_fig = figure();
sph = icosphere(3);

% project points onto S2
x_data = specimens(:,1:3,specimenIdx);
x_data = x_data./(vecnorm(x_data,2,2));
y_data = specimens(:,4:6,specimenIdx);
y_data = y_data./(vecnorm(y_data,2,2));
z_data = specimens(:,7:9,specimenIdx);
z_data = z_data./(vecnorm(z_data,2,2));

hold on

% plot sphere
hSphere = patch('Faces', sph.Faces, 'Vertices', 0.98*sph.Vertices);
hSphere.FaceColor = [1, 1, 1];
hSphere.FaceAlpha = 0.2;
hSphere.EdgeAlpha = 0.05;

% plot arrows
quiver3(x_data(:,1),x_data(:,2),x_data(:,3), ...
    X_rotated(:,1,11) - x_data(:,1), ...
    X_rotated(:,2,11) - x_data(:,2), ...
    X_rotated(:,3,11) - x_data(:,3), ...
    0, ...
    'color', [0.8 0.2 0.2], ...
    'LineWidth',2, ...
    'MaxHeadSize',10 ...
    ); 
quiver3(y_data(:,1),y_data(:,2),y_data(:,3), ...
    Y_rotated(:,1,11) - y_data(:,1), ...
    Y_rotated(:,2,11) - y_data(:,2), ...
    Y_rotated(:,3,11) - y_data(:,3), ...
    0, ...
    'color', [0.2 0.8 0.2], ...
    'LineWidth',2, ...
    'MaxHeadSize',10 ...
    ); 
quiver3(z_data(:,1),z_data(:,2),z_data(:,3), ...
    Z_rotated(:,1,11) - z_data(:,1), ...
    Z_rotated(:,2,11) - z_data(:,2), ...
    Z_rotated(:,3,11) - z_data(:,3), ...
    0, ...
    'color', [0.2 0.2 0.8], ...
    'LineWidth',2, ...
    'MaxHeadSize',10 ...
    );

plot3([0 1], [0 0], [0 0], 'r', 'LineWidth', 2);
plot3([0 0], [0 1], [0 0], 'g', 'LineWidth', 2);
plot3([0 0], [0 0], [0 1], 'b', 'LineWidth', 2);

hold off
axis equal; 
axis([-1 1 -1 1 -1 1]); 
view(135,30);
xlabel('X'); ylabel('Y'); zlabel('Z');

%exportgraphics(sliding_fig,append('Plots/',Specimens(specimenIdx),'_align.pdf'),'ContentType','vector');


%% prepare data for Riemannian Functional Principal Component Analysis (RFPCA)

% get final mean curve
X_mean_orig = mean_curve_intrinsic_s2(X_rotated);
Y_mean_orig = mean_curve_intrinsic_s2(Y_rotated);
Z_mean_orig = mean_curve_intrinsic_s2(Z_rotated);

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
exportfilename = append(convertStringsToChars(Joint),'_PC_scores.csv');
writetable(scores_table,exportfilename,'WriteRowNames',true)


%% plot PC scores

dim1 = 1;
dim2 = 2;
dim3 = 3;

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



%% get extreme shapes

method = 2; % (1) lambda (variance) or (2) extreme points

% number of RFPC axes to plot
K = 3; % K <= size(scores,1);

for j = 1:K
    min_shapes = rfpca.extremes(j,method).min;
    min_shapes = vertcat(min_shapes,min_shapes(1,:,:)); % append first point again for plotting

    max_shapes = rfpca.extremes(j,2).max;
    max_shapes = vertcat(max_shapes,max_shapes(1,:,:)); % append first point again for plotting
    
    % plot minimum
    PCmin = makeROMFigure(min_shapes(:,:,1).',min_shapes(:,:,2).',min_shapes(:,:,3).');
    axis off;
    %exportgraphics(PCmin,append('Plots/PC',string(j),'_min.pdf'),'ContentType','vector');
    
    % plot maximum
    PCmax = makeROMFigure(max_shapes(:,:,1).',max_shapes(:,:,2).',max_shapes(:,:,3).');
    axis off;
    %exportgraphics(PCmax,append('Plots/PC',string(j),'_max.pdf'),'ContentType','vector');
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

