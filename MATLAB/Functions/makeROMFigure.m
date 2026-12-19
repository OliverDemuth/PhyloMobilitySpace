function [fig,pl] = makeROMFigure(X,Y,Z,pts,fig)
% MAKEROMFIGURE
%   Generates a spherical frame projection
%
%   makeROMFigure(X,Y,Z) takes 3xN points X, Y and Z that each respectively
%   trace a spherical polygon, and plots them in red, green and blue on a
%   background unit sphere.
%
%   makeROMFigure(...,pts) additionally plots any 3xM points (for instance,
%   the raw point clusters that were used to generate the original
%   boundaries) as small black pts
%
%   makeROMFigure(...,pts,fig) or (...,[],fig) specifies a figure handle
%   for plotting.
%
%   fig = makeROMFigure(...) returns the figure handle
%
%   [fig, pl] = makeRomFigure(...) also returns the handle to the plotted
%   boundaries (for adjusting colors/line thickness)
%
%   See also: boundSphericalPoints.m
%
%   Written by Eva Herbst and Oliver Demuth
%   Last updated 17.01.2023 - Oliver Demuth

if nargin < 4
    pts = [];
end

if nargin < 5
    fig = figure();
end

figure(fig); clf(fig); hold on;

% plot boundaries
pl.X = plot3(X(1,:),X(2,:),X(3,:));
pl.Y = plot3(Y(1,:),Y(2,:),Y(3,:));
pl.Z = plot3(Z(1,:),Z(2,:),Z(3,:));

% adjust boundaries
pl.X.LineWidth = 2.5; pl.X.Color = [0.8 0.2 0.2];
pl.Y.LineWidth = 2.5; pl.Y.Color = [0.2 0.8 0.2];
pl.Z.LineWidth = 2.5; pl.Z.Color = [0.2 0.2 0.8];

% plot data points if supplied
if nargin > 3 && ~isempty(pts)
    pl.sc = scatter3(pts(1,:),pts(2,:),pts(3,:));
    pl.sc.Marker = '.'; pl.sc.SizeData = 10; pl.sc.CData = [0 0 0];
    pl.sc.MarkerFaceAlpha = 0.2;
    pl.sc.MarkerEdgeAlpha = 0.2;
end

hold on;

% plot sphere
sph = icosphere(3); 
hSphere = patch('Faces', sph.Faces, 'Vertices', 0.98*sph.Vertices);
hSphere.FaceColor = [1, 1, 1];
hSphere.FaceAlpha = 0.2;
hSphere.EdgeAlpha = 0.05;

% plot axes
plot3([0 1], [0 0], [0 0], 'r', 'LineWidth', 2);
plot3([0 0], [0 1], [0 0], 'g', 'LineWidth', 2);
plot3([0 0], [0 0], [0 1], 'b', 'LineWidth', 2);
hold off;

axis equal; axis([-1 1 -1 1 -1 1]); view(135,30);
xlabel('X'); ylabel('Y'); zlabel('Z');

end
