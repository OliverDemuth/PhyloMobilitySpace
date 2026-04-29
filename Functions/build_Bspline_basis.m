function B = build_Bspline_basis(nP, nC)
% BUILD_BSPLINE_BASIS
%   Build cubic B-spline basis
%
%   Input:
%     nP: number of sample points
%     nC: number of periodic B-spline basis functions (excluding constant)
%
%   Returns:
%     B: B-spline basis
%   
%   Written by Oliver Demuth
%   Last updated 28.04.2026 - Oliver Demuth
    

% set degree
degree = 3;  % cubic

% build periodic knot vector
knots = linspace(0, 1, nC + degree + 1); % nC + degree + 1 knots for a periodic spline

% remove duplicate endpoints to enforce periodicity
knots = knots(2:end-1);

% parameter grid
t = linspace(0, 1, nP);

% evaluate periodic B-spline basis
B = zeros(nP, nC);
for i = 1:nC
    coeffs = zeros(1, nC);
    coeffs(i) = 1;
    pp = spmak(knots, coeffs); % periodic spline
    B(:,i) = fnval(pp, t);
end

% add constant basis function
B = [ones(nP,1), B];

% normalise columns
for i = 1:size(B,2)
    colmax = max(abs(B(:,i)));
    if colmax > 0
        B(:,i) = B(:,i) / colmax;
    end
end

end