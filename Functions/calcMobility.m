function [mobility,shp,map,DataF] = calcMobility(Data,type,rad,Offset)
% CALCMOBILITY
%   Returns mobility parameters from Maya joint angles. 
%
%   Input:
%     Data: (Nx3) XYZ Maya joint angles in degrees with ZY'X" roation order
%     type: (string) indicating which method ('cos' or 'sin' only)
%     rad: (float) alpha radius for the alpha shape
%     offset: (1x3) optional angular offset between the Maya coordinate
%             system and the two-neutral coordinate system in degrees
%   Returns:
%     mobility: alpha shape volume
%     shp: alpha shape
%     map: coordinates in the two-neutral spherical coordinate system
%     DataF: filtered Maya joint angles
%
%   Data points are filtered out if they form isolated islands in the
%   two-neutral coordinate system that cannot be reached from the main
%   point cloud. 
%   
%   Written by Oliver Demuth
%   Last updated 29.04.2026 - Oliver Demuth


% check if offset angles have been supplied
if nargin < 4
    transMat = Maya2TransM(Data);
else
    transMat = Maya2TransM(Data,Offset);
end

% get two-neutral spherical rotation system representation of Maya data
[plane, abd, axial] = get_spherical_angles_2neu(transMat); % from Lee et al. 2023
map = euler2map([plane, abd, axial],type); % from Lee et al. 2023
pc = pointCloud(map);

% remove 'isolated islands' from data
[labels,numClusters] = pcsegdist(pc,rad/2); % define clusters
ClusterBins = (1:numClusters); % number of clusters
ClusterElementCount = histcounts(labels,numClusters); % elements within each cluster
ElementsPerBin = transpose([ClusterBins; ClusterElementCount]);
ClustersFilteredNum = ElementsPerBin(ElementsPerBin(:,2) >= max(ClusterElementCount),:); % only retains points within largerst cluster
filter = labels == ClustersFilteredNum(:,1);

% extract filtered data
DataF = Data(filter,:);

% calculate mobility and get alpha shape
Cluster = select(pc,find(filter)); % select largest cluster
map = Cluster.Location;
shp = alphaShape(map,rad);
mobility = volume(shp);

end

