function Rbar = mean_rotation(Rs)
% MEAN_ROTATION
%   Calculates the mean rotation 
%
%   Input:
%     Rs: [N x 3 x 3] array of rotation matrices
%
%   Returns:
%     Rbar: [3 x 3] mean rotation matrix
%   
%   Written by Oliver Demuth
%   Last updated 25.06.2026 - Oliver Demuth

N = size(Rs,3);
Rbar = eye(3); % initial guess
maxIter = 1000;
tol = 1e-12;

for iter = 1:maxIter

    % Compute Rbar' * Ri for all i
    Delta = pagemtimes(Rbar', Rs); % 3x3xN

    % Extract rotation angles
    tr = squeeze(Delta(1,1,:) + Delta(2,2,:) + Delta(3,3,:));
    theta = acos(max(min((tr - 1)/2, 1), -1));

    % Log map for each rotation
    Omega = zeros(3,N);
    for i = 1:N
        if theta(i) < 1e-12
            Omega(:,i) = [0;0;0];
        else
            w_hat = (Delta(:,:,i) - Delta(:,:,i)') / (2*sin(theta(i)));
            Omega(:,i) = theta(i) * vee(w_hat);
        end
    end

    % Mean tangent vector
    Omega_mean = mean(Omega, 2);

    % Convergence
    if norm(Omega_mean) < tol
        break
    end

    % Update
    Rbar = Rbar * expm(hat(Omega_mean));
end
end

function X = hat(v)
    X = [    0,-v(3), v(2);
          v(3),    0,-v(1);
         -v(2), v(1),   0];
end

function v = vee(X)
    v = [X(3,2); X(1,3); X(2,1)];
end