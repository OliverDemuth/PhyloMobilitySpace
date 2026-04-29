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
%   Last updated 29.04.2026 - Oliver Demuth

clear;

%Read in data from Maya, i.e., joint rotations X Y Z in rotation order ZYX (XYZ in Maya)
Specimen = 'RLP'; % rename accordingly
Joint = 'Shoulder'; % rename accordingly
n = 100; % specify number of landmarks for boundary resampling
DataDir = '/Users/itz/Documents/Cambridge/PhD/Data_Chapter_03/Code/Matlab/SFP/';
%DataDir = '/Users/itz/Documents/Cambridge/PhD/Data_Chapter_03/Maya/';
%DataDir = '/Users/itz/Documents/Cambridge/PhD/Data_Chapter_03/Data/XROMM/';

Trial1 = csvread(append(DataDir,Specimen,'2_Trial_0001.csv'),1);
Trial2 = csvread(append(DataDir,Specimen,'2_Trial_0002.csv'),1);
Trial3 = csvread(append(DataDir,Specimen,'3_Trial_0001.csv'),1);
Trial4 = csvread(append(DataDir,Specimen,'3_Trial_0002.csv'),1);
Trial5 = csvread(append(DataDir,Specimen,'3_Trial_0003.csv'),1);
Trial6 = csvread(append(DataDir,Specimen,'3_Trial_0004.csv'),1);
Trial7 = csvread(append(DataDir,Specimen,'3_Trial_0005.csv'),1);
Trial8 = csvread(append(DataDir,Specimen,'3_Trial_0006.csv'),1);
Trial9 = csvread(append(DataDir,Specimen,'3_Trial_0007.csv'),1);
Trial10 = csvread(append(DataDir,Specimen,'4_Trial_0001.csv'),1);
Trial11 = csvread(append(DataDir,Specimen,'4_Trial_0002.csv'),1);

% remove points where markers left the capture area
%Trial2(3678:3697,:) = nan; % OSH1
%Trial3(4574:4590,:) = nan; % OSG1
%Trial7(3254:3273,:) = nan; % OSG1
%Trial7(525:584,:) = nan; % OLD1
%Trial4(3047,:) = nan; %DDT09
%Trial6(277:344,:) = nan; %DDT09
%Trial7(5032,:) = nan; %DDT09

Data = vertcat(Trial1, Trial2, Trial3, Trial4, Trial5, Trial6, Trial7, Trial8, Trial9, Trial10, Trial11);
Data_ZYXorder = Data(:,4:6); % get rotations
Data_ZYXorder = Data_ZYXorder(~any(isnan(Data_ZYXorder), 2), :); %Remove any NaNs, i.e., missing data where beads were outside capture area

% filter data and calculate volume
Offset = Maya2TransM([0,0,90]);
[mob,shp,map,DataF] =  calcMobility(Data_ZYXorder,'sin',22,Offset); % alpha radius 22 for RLP otherwise big hole in the middle; 20 for all others
mobRad = mob*(pi/180)^3; % volume in radians cubed
 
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
X_res = resampleBoundary(X_,n,'biharmonic'); % resample curve, uses GIBBON scripts, see resampleBoundary.m for details 
Y_res = resampleBoundary(Y_,n,'biharmonic'); % resample curve, uses GIBBON scripts, see resampleBoundary.m for details 
Z_res = resampleBoundary(Z_,n,'biharmonic'); % resample curve, uses GIBBON scripts, see resampleBoundary.m for details 

% calculate area inscribed by resambled boundaries as a fraction of quarter sphere (pi sr)
X_Area = sphericalArea(X_res)/pi;
Y_Area = sphericalArea(Y_res)/pi; 
Z_Area = sphericalArea(Z_res)/pi;
Areas = vertcat(X_Area,Y_Area,Z_Area);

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

volume_colours = ['#5fbfa2';...
                  '#18674d';...
                  '#0a815f';...
                  '#1f7a8b';...
                  '#3a6b73';...
                  '#6a8497';...
                  '#88a6bf';...
                  '#cbb168';...
                  '#f39423';...
                  '#d76634';...
                  '#8c1b22'];
col = volume_colours(10,:); % set according to specimen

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
      [zMin zMin zMin zMin],"white","LineStyle","none","FaceAlpha",1);

plot_euler_lines(xl,yl,zMin,[0.85 0.85 0.85],0.5,'sin'); % from Lee et al. 2023

xlim([xMin xMax])
ylim([yMin yMax])
zlim([zMin zMax])

hold off

xticks(xMin:interval:xMax)
yticks(yMin:interval:yMax)
zticks(zMin:interval:zMax)

xlabel('FE_s_c');
ylabel('ABAD');
zlabel('LAR');

view (45,25);

grid on;
axis on;

%report area of boundaries and volume
fprintf([Specimen,' ',Joint, ' area per axis\n'])
fprintf(['X-axis = ' num2str(Areas(1),'%6.3f') ' pi sr\n'])
fprintf(['Y-axis = ' num2str(Areas(2),'%6.3f') ' pi sr\n'])
fprintf(['Z-axis = ' num2str(Areas(3),'%6.3f') ' pi sr\n'])
fprintf(['Volume sc = ' num2str(mobRad,'%6.3f'),' rad^3\n'])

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
exportfilename = append(Specimen,'_',Joint,'_Landmarks_2.csv');
%writetable(XYZ_Lm,exportfilename);
