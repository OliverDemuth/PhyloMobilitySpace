function B = boundSphericalPoints(P,threshold)
% BOUNDSPHERICALPOINTS
%   Returns boundaries of points on a spherical projection and its
%   triangulation
%
%   B = boundSphericalPoints(P,threshold) takes Nx3 points P on the surface
%       of a unit sphere and returns the Mx3 points B that represent a 
%       spherical boundary. The threshold, between 0 and 1, that determines
%       the 'tightness' of the boundary mapping. Edge midpoints that are
%       below the threshold will be removed from the patch. At 0, the
%       boundary is the convex hull of the points, and at 1, only retains
%       edges that lie on the sphere surface. Lower shrink values will give
%       'smoother' shapes but may overestimate the area of the cluster,
%       while higher threshold values better fit the data but give jagged
%       edges. Reasonable values lie between 0.9 and 0.99. 
%
%   First, the sphere centroid (0,0,0) is appended to the data points and 
%   a convex hull is calculated. Then edges are subsequently removed if 
%   their midpoints lie below the threshold within the sphere. Finally, the
%   boundary edges are extracted from the patch using GIBBON scripts and 
%   the boundary points returned. 
%   
%   Written by Oliver Demuth
%   Last updated 27.04.2026 - Oliver Demuth

% ensure unit vectors 
P = P ./ vecnorm(P,2,2);

% get boundary and all edges
P(end+1,:) = [0,0,0];
k = convhull(P);
e = edges(triangulation(k,P));

% get midpoints of edges
midPoints = vecnorm(((P(e(:,1),:)+P(e(:,2),:))/2),2,2); % if vector from origin to midpoint is <1 then midpoints are not on unitsphere surface

% remove edges that are intersecting sphere
dropEdges = e(midPoints < threshold,:);

% remove faces from triangulation
keepFaces = true(size(k,1),1);
for i = 1:size(k,1)
    keepFaces(i) = ~any(all(ismember(dropEdges,k(i,:)),2));
end

bf = k(keepFaces,:); % drop edges intersecting sphere
Eb = patchBoundary(bf); % get boundary edges of  patch with patchBoundary.m from GIBBON

% seperate boundary sets if multiple sets present
optionStruct.outputType='label';
G = tesgroup(Eb,optionStruct);
[GC,GR] = groupcounts(G);
[~,ind] = max(GC);

% get boundary curve
nList = edgeListToCurve(Eb(G==GR(ind),:)); % get boundary curve with edgeListToCurve.m from GIBBON

% get points 
B = P(nList(1:end-1),:); % drop last element from list (repeated)
end

