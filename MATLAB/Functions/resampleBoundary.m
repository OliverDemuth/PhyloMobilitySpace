function [Vr, mU] = resampleBoundary(V,P,n,interpPar,varargin)
% RESAMPLEBOUNDARY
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
%       V        : 3xM coordinates (double) of boundary point on the unit sphere 
%       P        : 3xN coordinates (double) of points on the unit sphere
%       n        : target number of points for resampling
%       interpPar: interpolation parameter, i.e.: 'linear', 'nearest', 
%                  'next', 'previous', 'spline', 'pchip' (default), 
%                  'cubic' or 'biharmonic'.
%       varargin : optional boolean variable indicating whether the -mU should be flipped a priori
%
%   Written by Oliver Demuth
%   Last updated 24.07.2026

if nargin == 5
    flip = varargin{1};
else
    flip = 0;
end

% ensure curve points lie on unit sphere
V = V./vecnorm(V,2,2);

% project curve into tangent plane around Frechet mean using log map
mV = frechet_mean_s2(P);
lV = logmap_s2_vec(mV, V);
lV = cleanBoundary(lV); % remove duplicated points

% resample curve in the tangent plane with evenlySampleCurve.m from GIBBON
sV = evenlySampleCurve(lV,n,interpPar,1);

% project back onto unit sphere using exponential map
V_3D = expmap_s2_vec(mV, sV);

% resample curves linearily to remove bias from log map representation
V_3D = evenlySampleCurve(V_3D,n,'linear',1);

% ensure curve points lie on unit sphere
V_3D = V_3D./vecnorm(V_3D,2,2);

% recalculate mean for boundary points
mU = frechet_mean_s2(V_3D);

% flip mU if means point into different directions
if dot(mV, mU) < 0 
    mU = -mU; % both mV and mU now point roughly into the same direction
end

% a priori flip
if flip == 1
    mU = -mU;
end

% project curve points into tangent plane of mU
lU = logmap_s2_vec(mU, V_3D);

% build a stable 2D basis in the tangent plane
tmp = [1 0 0];
if abs(dot(tmp, mU)) > 0.9
    tmp = [0 1 0];
end

e1 = tmp - dot(tmp, mU)*mU; % project to tangent plane
e1 = e1 / norm(e1);
e2 = cross(mU, e1); % orthonormal, right-handed

% express log-mapped points in this 2D basis
u = lU * e1'; % x-coordinates
v = lU * e2'; % y-coordinates

% enforce positive signed area (CCW)
A = sum(u(1:end-1).*v(2:end) - u(2:end).*v(1:end-1));
if A < 0
    V_3D = flipud(V_3D);
end

% restack points based on smallest Z value (to ensure initial homology for comparison)
[~,v] = min(V_3D(:,3));
p1 = V_3D(1:v-1,:);
p2 = V_3D(v:end,:);
Vr = vertcat(p2,p1);
end
