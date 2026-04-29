% pathLength.m
%   This calculates the cumultative path length for points on a sphere
%   using 
%
%   Written by Oliver Demuth
%
%   Last updated 14.10.2024 - Oliver Demuth


function D=pathLength(V)

% function D=pathLength(V)
% ------------------------------------------------------------------------
%
% This function calculates the "current" curve patch length for each of the
% points of the curve defined by the input argument V. The curve may be
% multidimensional. The output D is a vector of size [size(V,1) 1] whereby
% each entry is defined as the sum of the point-to-point (Euclidean)
% distances (i.e. the curve patch length) leading up to that point. Hence
% it is clear that D(1) is 0 and D(end) is the total curve length. 
%
%
% Kevin Mattheus Moerman
% kevinmoerman@hotmail.com
% 08/05/2013
%------------------------------------------------------------------------

%Compute distance metric
D=zeros(size(V,1),1); %Initialise with zeros (first values stays zero)
for i = 2:length(D)
    D(i) = atan(vecnorm(cross(V(i-1,:),V(i,:)))/dot(V(i-1,:),V(i,:)));
end
D(2:end)=cumsum(sqrt(sum(diff(V,1,1).^2,2)),1);
 
