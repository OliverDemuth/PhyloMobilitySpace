function [indList] = edgeListToCurve(E)
% EDGELISTTOCURVE
%   Returns ordered list of curve points. 
%   
%   Written by Kevin Mattheus Moerman for the GIBBON package
%   Modified by Oliver Demuth
%   Last updated 03.06.2026 - Oliver Demuth

% Check for empty case
if isempty(E)
    indList = [];
    return;
end

% Check for errors
if any(E(:,1) == E(:,2))
    ind = find(E(:,1) == E(:,2));
    error(['Invalid edges encountered, edge(s) "',sprintf('%d, ',ind),'" have the same start and end point']);
end

if size(E,1) == 1
    indList = E;
else
    [~,indV,~] = tesIND(E,[],0);
    logicEndPoints = sum(indV > 0,2) == 1;
    
    if nnz(logicEndPoints) == 0 % closed loop
        indStartPoint = E(1,1);
    else
        indStartPoint = find(logicEndPoints,1);
    end

    indStartEdge = find(any(E == indStartPoint,2),1);
    E_now = E(indStartEdge,:);
    
    indUni = unique(E(:));
    
    ind1 = E(indStartEdge,E_now == indStartPoint);
    ind2 = E(indStartEdge,E_now ~= indStartPoint);
    indList = ones(1,numel(indUni));
    indList(1) = ind1;
    indList(2) = ind2;
    q = 3;
    Es = E;
    Es(indStartEdge,:) = NaN;

    % run through curve edges and find next element
    while 1
        [indE_next,~] = find(Es == ind2,1);
        E_now = Es(indE_next,:);
        Es(indE_next,:) = NaN;
        ind3 = E_now(E_now ~= ind2);

        % break if multiple curves are present 
        if ind2 == ind1
            indList(q:end) = [];
            break
        end

        indList(q) = ind3;
        ind2 = ind3;

        % break when curve complete
        if nnz(isnan(Es)) == numel(Es)
            break
        end
        q = q+1;
    end
    
    % Fix order
    logicFlip = (E(:,1) == indList(1)) & (E(:,2) == indList(2));
    if ~any(logicFlip)
        indList = flipud(indList); %invert curve to conform to edge directions
    end
end

end

