function outMap = euler2map(pos3d,type)
%EULER2MAP %Returns cosine- or sine-corrected coordinates from input joint angles
%Adapted from: 
%(Manafzadeh and Gatesy, 2020 - "A coordinate-system-independent method for comparing joint
%rotational mobilities")
%
% [outMap] = GET_CIRCENVELOPE(pos3d,type) 
%
%INPUT: 
%   -pos3d: nx3 of euler angle values (plane angle, abduction, axial rot)
%   -type: (string) indicating which method ('cos' or 'sin' only)
%OUTPUT:
%   -outMap: nx3 of coordinates on map
%
% Authors: Erin CS Lee, Michael J Rainbow
% Date: 2022-11-21
% Correspondance: erin.lee@queensu.ca
%-------------------------------------------------------------------------

alpha_c = 0;
alpha = pos3d(:,1); % plane of elevation
beta = pos3d(:,2); %abduction
gamma = pos3d(:,3); %axial rotation

switch type
    case 'cos'
        X = (alpha - alpha_c).*(cosd(beta));
        Y = beta;
        Z = gamma;
    case 'sin'
        X = (alpha - alpha_c).*(sind(beta));
        Y = beta;
        Z = gamma;
end

outMap = [X,Y,Z];
end

