function Vr = resampleBoundary(V,n,interpPar)
% resampleBoundary
%   Returns the resampled boundary of the spherical frame projection
%   This scripts uses several functions of the GIBBON (The Geometry and 
%   Image-Based Bioengineering add-ON) toolbox. These are as follows:
%       biharmonicSplineInterpolation.m
%       distND.m
%       evenlySampleCurve.m
%       isrounded.m
%       pathLength.m
%
%   Input parameters:
%       V        : 3xM coordinates (double) for a point on the unit sphere 
%       n        : target number of points for resampling
%       interpPar: interpolation parameter, i.e.: 'linear', 'nearest', 
%                  'next', 'previous', 'spline', 'pchip' (default), 
%                  'cubic' or 'biharmonic'.
%
%   Written by Oliver Demuth
%   Last updated 16.10.2024

% resample curve with evenlySampleCurve.m from GIBBON
V_3D = evenlySampleCurve(V,n,interpPar,1);

%restack points based on smallest Z value (to ensure initial homology for comparison)
[~,v] = min(V_3D(:,3));
p1 = V_3D(1:v-1,:);
p2 = V_3D(v:end,:);
Vr = vertcat(p2,p1);
end
