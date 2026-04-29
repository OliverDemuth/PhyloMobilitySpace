function R = get_R_spherical_2neu(plane,abd, axial)
%GET_R_SPHERICAL_2NEU computes rotation matrix from "Two-Neutral Spherical Angles" as
%described in Supplementary Materials S10. 
%
% R = get_R_spherical_2neu(plane,abd, axial)
%
%Inputs:
%   -plane: kx1 or 1xk array of plane of elevation angles, in degrees (alpha)
%   -abd: kx1 or 1xk array of abduction angles, in degrees (beta)
%   -axial: kx1 or 1xk array of axial rotation, in degrees (gamma)
%
%Outputs:
%   -R: 4x4xk of 'k' rotation matrices, where each 4x4 transformation
%   matrix describes the humerus relative to the scapula. The matrix is a
%   4x4 but does not apply any translations to the humerus. T
%
% Authors: Erin CS Lee, Michael J Rainbow
% Date: 2022-11-25
% Correspondance: erin.lee@queensu.ca
%-------------------------------------------------------------------------

alpha = plane;
beta = abd;
gamma = axial;

for k = 1:length(beta)
    
    b = deg2rad(beta(k));
    a = deg2rad(alpha(k));
    g = (a)*b/(pi/2) + deg2rad(gamma(k));
        R(:,:,k) = eye(4);
        R(1:3,1:3,k) =  [(cos(g) - cos(a)^2*sin(b)^2*(cos(g) - 1))*(cos(b) - sin(a)^2*(cos(b) - 1)) - cos(a)*sin(b)*(sin(a)*sin(b)*sin(g) - cos(a)*cos(b)*sin(b)*(cos(g) - 1)) - cos(a)*sin(a)*(cos(b) - 1)*(cos(a)*sin(a)*(cos(g) - 1)*sin(b)^2 + cos(b)*sin(g)), sin(a)*sin(b)*(cos(a)*sin(a)*(cos(g) - 1)*sin(b)^2 + cos(b)*sin(g)) - cos(a)*sin(b)*(cos(g) - cos(a)^2*sin(b)^2*(cos(g) - 1)) - cos(b)*(sin(a)*sin(b)*sin(g) - cos(a)*cos(b)*sin(b)*(cos(g) - 1)), (cos(a)*sin(a)*(cos(g) - 1)*sin(b)^2 + cos(b)*sin(g))*(cos(b) - cos(a)^2*(cos(b) - 1)) + sin(a)*sin(b)*(sin(a)*sin(b)*sin(g) - cos(a)*cos(b)*sin(b)*(cos(g) - 1)) - cos(a)*sin(a)*(cos(g) - cos(a)^2*sin(b)^2*(cos(g) - 1))*(cos(b) - 1);
            (sin(a)*sin(b)*sin(g) + cos(a)*cos(b)*sin(b)*(cos(g) - 1))*(cos(b) - sin(a)^2*(cos(b) - 1)) + cos(a)*sin(b)*(cos(g) - cos(b)^2*(cos(g) - 1)) - cos(a)*sin(a)*(cos(b) - 1)*(cos(a)*sin(b)*sin(g) - cos(b)*sin(a)*sin(b)*(cos(g) - 1)),     cos(b)*(cos(g) - cos(b)^2*(cos(g) - 1)) - cos(a)*sin(b)*(sin(a)*sin(b)*sin(g) + cos(a)*cos(b)*sin(b)*(cos(g) - 1)) + sin(a)*sin(b)*(cos(a)*sin(b)*sin(g) - cos(b)*sin(a)*sin(b)*(cos(g) - 1)),     (cos(a)*sin(b)*sin(g) - cos(b)*sin(a)*sin(b)*(cos(g) - 1))*(cos(b) - cos(a)^2*(cos(b) - 1)) - sin(a)*sin(b)*(cos(g) - cos(b)^2*(cos(g) - 1)) - cos(a)*sin(a)*(cos(b) - 1)*(sin(a)*sin(b)*sin(g) + cos(a)*cos(b)*sin(b)*(cos(g) - 1));
            - (cos(b)*sin(g) - cos(a)*sin(a)*sin(b)^2*(cos(g) - 1))*(cos(b) - sin(a)^2*(cos(b) - 1)) - cos(a)*sin(b)*(cos(a)*sin(b)*sin(g) + cos(b)*sin(a)*sin(b)*(cos(g) - 1)) - cos(a)*sin(a)*(cos(g) - sin(a)^2*sin(b)^2*(cos(g) - 1))*(cos(b) - 1), sin(a)*sin(b)*(cos(g) - sin(a)^2*sin(b)^2*(cos(g) - 1)) - cos(b)*(cos(a)*sin(b)*sin(g) + cos(b)*sin(a)*sin(b)*(cos(g) - 1)) + cos(a)*sin(b)*(cos(b)*sin(g) - cos(a)*sin(a)*sin(b)^2*(cos(g) - 1)), (cos(g) - sin(a)^2*sin(b)^2*(cos(g) - 1))*(cos(b) - cos(a)^2*(cos(b) - 1)) + sin(a)*sin(b)*(cos(a)*sin(b)*sin(g) + cos(b)*sin(a)*sin(b)*(cos(g) - 1)) + cos(a)*sin(a)*(cos(b) - 1)*(cos(b)*sin(g) - cos(a)*sin(a)*sin(b)^2*(cos(g) - 1))];

    
end
end
