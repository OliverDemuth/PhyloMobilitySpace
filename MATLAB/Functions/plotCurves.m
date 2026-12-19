function fig = plotCurves(curves,mean_curve,taxa,col,plotStart)
% PLOTCURVES
%   Plots all curves and their mean curve in the spherical frame
%   projection.
%
%   Input:
%     curves: [nP x 3 x nSpec] array of curves on S2
%     mean_curve: [nP x 3] array of curve points on S2
%     taxa: (strings) names of all specimens
%     col: (strings) colours corresponding to each specimen
%     plotStart: (boolean) optional attribute indicating whether the 
%                first and 10th curve point should be plotted
%   Returns:
%     fig: output figure
%
%   Written by Oliver Demuth 
%   Last updated 28.04.2026 - Oliver Demuth

if nargin < 5
    plotStart = false;
end

% initialise figure and legend
fig = figure(); 
hleg = legend();

% define sphere
sph = icosphere(3);

% plot sphere
hSphere = patch('Faces', sph.Faces, 'Vertices', 0.98*sph.Vertices,'handlevisibility', 'off');
hSphere.FaceColor = [1, 1, 1];
hSphere.FaceAlpha = 0.2;
hSphere.EdgeAlpha = 0.05;

hold on;

% intitialise legend
plotLegend = string();

% plot each curve
for j = 1:size(curves,3)

    plot3(vertcat(curves(:,1,j),curves(1,1,j)),vertcat(curves(:,2,j),curves(1,2,j)),vertcat(curves(:,3,j),curves(1,3,j)),'-',LineWidth=2,Color=col(j,:));
    
    % plot starting points and 10th point 
    if plotStart
        scatter3(curves(1,1,j),curves(1,2,j),curves(1,3,j),150,'k.'); % plot starting point
        hleg.String(end) = [];
        scatter3(curves(10,1,j),curves(10,2,j),curves(10,3,j),150,'b.'); % plot 10th point to check curve direction
        hleg.String(end) = [];
    end
    hold on;
    
    % append plots to legend
    plotLegend = vertcat(plotLegend,taxa(j)); % only append taxa, not curve points

end

% plot mean curve
plot3(vertcat(mean_curve(:,1),mean_curve(1,1)),vertcat(mean_curve(:,2),mean_curve(1,2)),vertcat(mean_curve(:,3),mean_curve(1,3)),'k-',LineWidth=3);

% append mean curve to legend
plotLegend = vertcat(plotLegend,'mean');

% plot starting point and 10th point on mean curve
if plotStart
    scatter3(mean_curve(1,1),mean_curve(1,2),mean_curve(1,3),300,'k.'); % plot starting point
    scatter3(mean_curve(10,1),mean_curve(10,2),mean_curve(10,3),300,'b.'); % plot 10th point to check curve direction

    % append points to legend
    plotLegend = vertcat(plotLegend,'P1','P10');
end

hold off;
axis equal; axis([-1 1 -1 1 -1 1]); view(135,30);
xlabel('X'); ylabel('Y'); zlabel('Z');

plotLegend(1) = []; % drop empty first legend entry
hleg.String = cellstr(plotLegend);
end
