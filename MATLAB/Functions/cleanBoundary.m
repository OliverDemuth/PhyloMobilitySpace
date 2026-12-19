function A = cleanBoundary(A)
% CLEANBOUNDARY
%   Returns the cleaned boundary of a spherical frame projection. This
%   script uses several functions of the GIBBON (The Geometry and
%   Image-Based Bioengineering add-ON) toolbox. These are as follows:
%       pathLength.m
%
%   Input parameters:
%       A        : 3xM coordinates (double) for a point on the unit sphere 
%
%   Written by Oliver Demuth
%   Last updated 22.07.2026

path = pathLength(A);
A(diff(path) <= 1e-12,:) = []; % remove duplicate/superimposed points
end
