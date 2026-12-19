function rot = map2Maya(map,OffsetMat)
% MAP2MAYA
%   Returns Maya transformations from coordinates in the two-neutral 
%   spherical rotation system. 
% 
%   rot = map2Maya(map, OffsetMat) takes an Mx3 array of coordinates
%         (sine corrected rotations in degrees) and an optional offset 
%         rotation matrix as either 4x4 or 3x3 matrix.
%
%         Mx3 matrix:
%          1 is α
%          2 is β
%          3 is 𝛾
%
%        Corresponding to the following anatomical axes:
%          α = Plane of elevation, β = Abduction, and 𝛾 = Axial Rotation 
%        
%        Returns:
%          Mx3 array of Maya rotations:
%           1 is Rx
%           2 is Ry
%           3 is Rz
%
%        Corresponding to the following anatomical axes:
%          Rz = FE, Ry = ABAD, and Rx = LAR 
%
%   Maya rotations are returned in Z, Y', X" order (note ZYX in the name 
%   refers to rotation order not column order, which is XYZ for the 
%   standard Maya rotation order), where Z = FE, Y = ABAD, X = LAR
%
%   Written by Oliver Demuth 
%
%   Last updated 21.07.2026 - Oliver Demuth

    tempMat = eye(4);

    if nargin == 2 
        if size(OffsetMat,1) == 3
            tempMat(1:3,1:3) = OffsetMat;
        elseif size(OffsetMat,1) == 4
            tempMat = OffsetMat;
        end
    end

    rot = zeros(size(map));
    map_2neu = [map(:,1)./(sind(map(:,2))+eps),map(:,2),map(:,3)];
    for i = 1:size(rot,1)
        rotMat = get_R_spherical_2neu(map_2neu(i,1),map_2neu(i,2),map_2neu(i,3)); % from Lee et al. 2023
        corrMat = rotMat/tempMat;
        rot(i,:) = flip(rad2deg(rotm2eul(corrMat(1:3,1:3))));
    end
end