function TM = Maya2TransM(Data_ZYXorder,Offset)
% MAYA2TRANSM
%   Returns transformation matrix array TM for Maya transformations. 
% 
%   TM = Maya2RotM(Data_ZYXorder, Offset) takes an Mx6 or Mx3 array of 
%        joint transformations (translations and rotations (in degrees) or 
%        rotations only) from Maya, where columns are as follows:
%
%        Mx6 matrix:        Mx3 matrix:
%          1 is Tx            1 is Rx
%          2 is Ty            2 is Ry
%          3 is Tz            3 is Rz
%          4 is Rx 
%          5 is Rz 
%          6 is Rz
%
%        Corresponding to the following anatomical axes:
%          Rz = FE, Ry = ABAD, and Rx = LAR 
%        
%        Returns:
%          4x4xM transformation matrix array TM for Mx6 input matrix or
%          3x3XM rotation matrix array TM for Mx3 input matrix
%
%   Get Maya rotations, in Z, Y', X" order (note ZYX in the name refers to
%   rotation order not column order, which is XYZ for the standard Maya 
%   rotation order), where Z = FE, Y = ABAD, X = LAR
%
%   Written by Oliver Demuth 
%
%   Last updated 27.04.2026 - Oliver Demuth

% Preallocate size of rotation matrix
dims = size(Data_ZYXorder);
TM = zeros(4,4,size(Data_ZYXorder,1));
offsetMat = eye(4);

% check if Offset supplied
if nargin > 1
    if ~all(size(Offset) == 4)
        offsetMat(1:3,1:3) = Offset(1:3,1:3);
    else
        offsetMat = Offset;
    end
end

% Convert Euler angles to rotation matrix (which is rotation order independent)
for i = 1:dims(1)

    Mat = eye(4);
    
    % check if translations are present 
    if dims(2) == 3 % only rotations supplied
        
        % extract rotations
        Rx = Data_ZYXorder(i,1);
        Ry = Data_ZYXorder(i,2);
        Rz = Data_ZYXorder(i,3);

    elseif dims(2) == 6 % rotations and transformations supplied
        
        % assign translations
        Mat(4,1) = Data_ZYXorder(i,1);
        Mat(4,2) = Data_ZYXorder(i,2);
        Mat(4,3) = Data_ZYXorder(i,3);
        
        % extract rotations
        Rx = Data_ZYXorder(i,4);
        Ry = Data_ZYXorder(i,5);
        Rz = Data_ZYXorder(i,6);

    else
        error('Column number missmatch. Please only provide arrays of dimension Mx6 (translations and rotations) or Mx3 (rotations only).')
    end

    % compute rotation matrix elements
    Mat(1,1) = cosd(Ry) * cosd(Rz);
    Mat(1,2) =-cosd(Rx) * sind(Rz) + sind(Rx) * sind(Ry) * cosd(Rz);
    Mat(1,3) = sind(Rx) * sind(Rz) + cosd(Rx) * sind(Ry) * cosd(Rz);

    Mat(2,1) = cosd(Ry) * sind(Rz);
    Mat(2,2) = cosd(Rx) * cosd(Rz) + sind(Rx) * sind(Ry) * sind(Rz);
    Mat(2,3) =-sind(Rx) * cosd(Rz) + cosd(Rx) * sind(Ry) * sind(Rz);

    Mat(3,1) =-sind(Ry);
    Mat(3,2) = sind(Rx) * cosd(Ry);
    Mat(3,3) = cosd(Rx) * cosd(Ry);

    % apply offset
    TM(:,:,i) = Mat * offsetMat; 
end

% remove translation row and trailing column if only rotations are supplied 
if dims(2) == 3
    TM = TM(1:3,1:3,:);
end
