% ROM2Landmarks.m
%   Returns a user speccified number of points (landmarks) on the boundary
%   of the spherical frame projection for XROMM joint angle data from Maya.
%   This script and the relevant functions use several functions of the 
%   GIBBON (The Geometry and Image-Based Bioengineering add-ON) toolbox. 
%   These are as follows:
%       biharmonicSplineInterpolation.m
%       distND.m
%       evenlySampleCurve.m
%       isrounded.m
%
%   Written by Oliver Demuth
%
%   Last updated 24.07.2026 - Oliver Demuth

clc;
clear;

%Read in data from Maya, i.e., joint rotations X Y Z in rotation order ZYX (XYZ in Maya)
DataDir = '/Users/itz/Documents/Cambridge/PhD/Data_Chapter_03/Submission/Dataset/XROMM/';
OutDir = '/Users/itz/Documents/Cambridge/PhD/Data_Chapter_03/Submission/Dataset/Output/';

folders = dir(DataDir);
Specimens = string({folders([folders.isdir] & (~ismember({folders.name},{'.','..'}))).name}.');

% number of specimens and curve points
nSpec = length(Specimens);
n = 100;
Joint = 'Shoulder'; % rename accordingly

% define filter
RowFilters = struct();
RowFilters.OSH1.Trial2 = 3678:3697;
RowFilters.OSG1.Trial3 = 4574:4590;
RowFilters.OSG1.Trial7 = 3254:3273;
RowFilters.OLD1.Trial7 = 525:584;
RowFilters.DDT09.Trial4 = [3047,5035];
RowFilters.DDT09.Trial6 = 277:344;
RowFilters.DDT09.Trial7 = 5032;

% offset between Maya reference pose and Two-neutral rotation system
Offset = Maya2TransM([0,0,90]);

% colours for volume figures
volume_colours = ['#8c1b22';... % Eudromia
                  '#5fbfa2';... % Pica
                  '#88a6bf';... % Pelecanoides
                  '#f39423';... % Oxyura
                  '#6a8497';... % Puffinus
                  '#3a6b73';... % Haematopus
                  '#d76634';... % Alectoris
                  '#cbb168';... % Columba
                  '#1f7a8b';... % Xema
                  '#18674d';... % Accipiter
                  '#0a815f'];   % Strix

% preallocate variables
Summary = zeros(nSpec,7);
dirVecs = zeros(nSpec,9);

for i = 1:nSpec

    files = dir(append(DataDir,Specimens(i),'/*.csv'));
    fullpaths = string(fullfile({files.folder}, {files.name}));

    Data = zeros(5458,6,length(fullpaths));
    Specimen = char(Specimens(i));

    for k = 1:length(fullpaths)
        
        % get trial
        trialName = "Trial" + k;
        
        % load specimen data
        Data(:,:,k) = readmatrix(fullpaths(k),'NumHeaderLines', 1);

        % filter data
        if isfield(RowFilters, Specimen) && isfield(RowFilters.(Specimen), trialName)
            Data(RowFilters.(Specimen).(trialName),:,k) = nan;
        end
        
    end

    Data_ZYXorder = reshape(permute(Data,[1,3,2]),[],6);
    Data_ZYXorder = Data_ZYXorder(:,4:6); % get rotations
    Data_ZYXorder = Data_ZYXorder(~any(isnan(Data_ZYXorder), 2), :); %Remove any NaNs, i.e., missing data where beads were outside capture area

    if i == 7
        alpha = 22; % alpha for RLPs
    else
        alpha = 20;
    end

    [mob,shp,map,DataF] =  calcMobility(Data_ZYXorder,'sin',alpha,Offset); % alpha radius 22 for RLP otherwise big hole in the middle; 20 for all others
    Summary(i,1) = mob*(pi/180)^3; % volume in radians cubed

    % get rotation order independent rotation matrix
    RM = Maya2TransM(DataF); 
    
    % break the series of rotation matrices into series of X,Y,Z basis vectors and get XYZ coordinates for each area on the sphere
    [X,Y,Z] = deal(zeros(size(RM,3),3));
    for t = 1:size(RM,3)
        X(t,:) = [RM(:,1,t)]'; 
        Y(t,:) = [RM(:,2,t)]'; 
        Z(t,:) = [RM(:,3,t)]'; 
    end
    
    % fit spherical polygons to the point clusters
    % 0.95 for in silico ROM data, 0.9 for ex vivo XROMM
    X_ = boundSphericalPoints(X,0.9); % get boundary of points, uses GIBBON scripts, see boundSphericalPoints.m for details 
    Y_ = boundSphericalPoints(Y,0.9); % get boundary of points, uses GIBBON scripts, see boundSphericalPoints.m for details 
    Z_ = boundSphericalPoints(Z,0.9); % get boundary of points, uses GIBBON scripts, see boundSphericalPoints.m for details 
    
    % resample boundary and project the sampled points back onto sphere
    [X_res, uX] = resampleBoundary(X_,X,n,'biharmonic'); % resample curve, uses GIBBON scripts, see resampleBoundary.m for details 
    [Y_res, uY] = resampleBoundary(Y_,Y,n,'biharmonic'); % resample curve, uses GIBBON scripts, see resampleBoundary.m for details 
    [Z_res, uZ] = resampleBoundary(Z_,Z,n,'biharmonic'); % resample curve, uses GIBBON scripts, see resampleBoundary.m for details 
    
    % calculate area inscribed by resambled boundaries as a fraction of quarter sphere (pi sr)
    X_Area = sphericalArea(X_res)/pi;
    Y_Area = sphericalArea(Y_res)/pi; 
    Z_Area = sphericalArea(Z_res)/pi;
    
    % plot the spherical frame projection
    SFPFig = figure();
    
    makeROMFigure(vertcat(X_res,X_res(1,:))', vertcat(Y_res,Y_res(1,:))', vertcat(Z_res,Z_res(1,:))',[],SFPFig);
    hold on;
    
    alpha = 0.1;
    
    scatter3(X(:,1),X(:,2),X(:,3),'r.', 'MarkerEdgeAlpha', alpha, 'MarkerFaceAlpha', alpha); %'SizeData',70
    scatter3(Y(:,1),Y(:,2),Y(:,3),'.','CData', [0, 0.5, 0], 'MarkerEdgeAlpha', alpha, 'MarkerFaceAlpha', alpha);  %make darker green for Y points
    scatter3(Z(:,1),Z(:,2),Z(:,3),'b.', 'MarkerEdgeAlpha', alpha, 'MarkerFaceAlpha', alpha); 
    
    hold off;
    
    % plot the spherical frame projection boundary
    LMFig = figure();
    sph = icosphere(3);
    
    hold on
    
    hSphere = patch('Faces', sph.Faces, 'Vertices', 0.98*sph.Vertices);
    hSphere.FaceColor = [1, 1, 1];
    hSphere.FaceAlpha = 0.2;
    hSphere.EdgeAlpha = 0.05;
    
    scatter3(X_res(:,1),X_res(:,2),X_res(:,3),'.','CData', [0.8 0.2 0.2],'SizeData',60); 
    scatter3(Y_res(:,1),Y_res(:,2),Y_res(:,3),'.','CData', [0.2 0.8 0.2],'SizeData',60);  %make darker green for Y points
    scatter3(Z_res(:,1),Z_res(:,2),Z_res(:,3),'.','CData', [0.2 0.2 0.8],'SizeData',60); 
    
    plot3([0 1], [0 0], [0 0], 'r', 'LineWidth', 2);
    plot3([0 0], [0 1], [0 0], 'g', 'LineWidth', 2);
    plot3([0 0], [0 0], [0 1], 'b', 'LineWidth', 2);
    
    hold off
    
    axis equal; axis([-1 1 -1 1 -1 1]); view(135,30);
    xlabel('X'); ylabel('Y'); zlabel('Z');

    % plot volume figure
    shpFig = figure();

    col = volume_colours(i,:); % set according to specimen

    hold on;
    
    set(gcf,'color','w');set(gca,'color','w');set(gca, 'XColor', [0.15 0.15 0.15], 'YColor', [0.15 0.15 0.15], 'ZColor', [0.15 0.15 0.15]);
    
    Shape = plot(shp); % plot alpha shape 
    set(Shape, 'facecolor',col,'edgecolor',col,  'facealpha', '0.5', 'edgealpha', '0.5'); %set colour and opacity of alpha shape
    
    minLim = min(map);
    maxLim = max(map);
    
    interval = 30;
    
    xMin = floor(minLim(1)/interval)*interval;
    xMax = ceil(maxLim(1)/interval)*interval;
    yMin = floor(minLim(2)/interval)*interval;
    yMax = ceil(maxLim(2)/interval)*interval;
    zMin = floor(minLim(3)/interval)*interval;
    zMax = ceil(maxLim(3)/interval)*interval;
    
    xl = xMin:interval:xMax;
    yl = yMin:interval:yMax;
    zl = zMin:interval:zMax;
    
    hold on
    
    patch([xMin xMin xMax xMax],...
          [yMin yMax yMax yMin],...
          [zMin zMin zMin zMin],'white','LineStyle','none','FaceAlpha',1);
    
    plot_euler_lines(xl,yl,zMin,[0.85 0.85 0.85],0.5,'sin'); % from Lee et al. 2023
    
    xlim([xMin xMax])
    ylim([yMin yMax])
    zlim([zMin zMax])
    
    hold off
    
    xticks(xl)
    yticks(yl)
    zticks(zl)

    % get latex tip labels (i.e., as fraction of pi)
    xLabs = arrayfun(@deg2pi,xl);
    yLabs = arrayfun(@deg2pi,yl);
    zLabs = arrayfun(@deg2pi,zl);

    xticklabels(xLabs);
    yticklabels(yLabs);
    zticklabels(zLabs);

    set(gca, 'TickLabelInterpreter', 'latex');
    
    xlabel('FE_s_c [rad]');
    ylabel('ABAD [rad]');
    zlabel('LAR [rad]');
    
    view (45,25);
    
    grid on;
    axis on;

    % calculate anisotropies and correct areas

    % X axis
    mX = frechet_mean_s2(X_res);

    if dot(uX, mX) < 0 
        X_Area = 4 - X_Area;
    end
    Summary(i,2) = X_Area;
    
    Vx = logmap_s2_vec(uX, X_res);
    x_eig = eig(Vx' * Vx);
    if x_eig(2) == 0
        Summary(i,5) = 1;
    else
        Summary(i,5) = x_eig(3)/x_eig(2);
    end
    
    % Y axis
    mY = frechet_mean_s2(Y_res);

    if dot(uY, mY) < 0 
        Y_Area = 4 - Y_Area;
    end
    Summary(i,3) = Y_Area;

    Vy = logmap_s2_vec(uY, Y_res);
    y_eig = eig(Vy' * Vy);
    if y_eig(2) == 0
        Summary(i,6) = 1;
    else
        Summary(i,6) = y_eig(3)/y_eig(2);
    end
    
    % Z axis
    mZ = frechet_mean_s2(Z_res);
    
    if dot(uZ, mZ) < 0 
        Z_Area = 4 - Z_Area;
    end
    Summary(i,4) = Z_Area;

    Vz = logmap_s2_vec(uZ, Z_res);
    z_eig = eig(Vz' * Vz);
    if z_eig(2) == 0
        Summary(i,7) = 1;
    else
        Summary(i,7) = z_eig(3)/z_eig(2);
    end

    dirVecs(i,:) = horzcat(uX,uY,uZ);
    
    % report area of boundaries and volume
    fprintf([char(Specimens(i)),' ',Joint, ' area per axis\n'])
    fprintf(['X-axis = ' num2str(Summary(i,2),'%6.3f') ' pi sr\n'])
    fprintf(['Y-axis = ' num2str(Summary(i,3),'%6.3f') ' pi sr\n'])
    fprintf(['Z-axis = ' num2str(Summary(i,4),'%6.3f') ' pi sr\n'])
    fprintf(['Volume sc = ' num2str(Summary(i,1),'%6.3f'),' rad^3\n'])
    
    % assemble landmark data for output
    Vars1 = ["X.x";"X.y";"X.z";"Y.x";"Y.y";"Y.z";"Z.x";"Z.y";"Z.z"];
    Vars2 = repmat(convertCharsToStrings(Joint),length(Vars1),1);
    Vars3 = repmat(".",length(Vars1),1);
    Vars4 = repmat(convertCharsToStrings(Specimen),length(Vars1),1);
    VarNames = append(Vars4,Vars3,Vars2,Vars3,Vars1);
    
    X_Lm = array2table(X_res,'VariableNames', [VarNames(1), VarNames(2), VarNames(3)]);
    Y_Lm = array2table(Y_res,'VariableNames', [VarNames(4), VarNames(5), VarNames(6)]);
    Z_Lm = array2table(Z_res,'VariableNames', [VarNames(7), VarNames(8), VarNames(9)]);
    XYZ_Lm = [X_Lm, Y_Lm,Z_Lm];
    
    % export landmarks
    if isempty(Joint)
        exportfilename = append(OutDir,'LM/',Specimens(i),'_LM.csv');
    else
        exportfilename = append(OutDir,'LM/',Specimens(i),'_',Joint,'_LM.csv');
    end
    %writetable(XYZ_Lm,exportfilename);

end

dirTable = array2table(dirVecs,'VariableNames', {'X.x','X.y','X.z','Y.x','Y.y','Y.z','Z.x','Z.y','Z.z'}, 'RowNames', Specimens);
dirfilename = append(OutDir,Joint,'_dir_axes.csv');
writetable(dirTable,dirfilename,'WriteRowNames',true);

SummaryTable = array2table(Summary,'VariableNames', {'Vol','Ax','Ay','Az','Kx','Ky','Kz'}, 'RowNames', Specimens);
exportfilename = append(OutDir,Joint,'_geometric_measures.csv');
writetable(SummaryTable,exportfilename,'WriteRowNames',true);

%% ==== HELPER FUNCTIONS ==== %%

function label = deg2pi(d)
% turn tick labels in degrees into fractions of pi in Latex format
if d == 0
    label = "0";
else
    [num, den] = rat(d/180); % get fraction of pi
    if den == 1 && num == 1 % pi
        label = "$\pi$";
    elseif den == 1
        label = "$" + num + "\pi$";  % multiples of pi
    else
        label = "$" + string(erase(num2str(sign(num)),'1')) + "\frac{" + abs(num) + "}{" + den + "}\pi$"; % fraction of pi
    end
end
end