function [plane, abd,axial] = get_spherical_angles_2neu(Tsh)
%GET_SPHERICAL_ANGLES_2NEU computes "Two-Neutral Spherical Angles" as
%described in Supplementary Materials S10. For angles to have anatomical
%meaning, x is lateral, y is superior, and z is posterior (see
%Supplementary materials S2). 
%
% [plane, abd,axial] = get_spherical_angles_2neu(Tsh)
%
%Inputs:
%   -Tsh: 3x3xk or 4x4xk of 'k' matrices, where 3x3 or 4x4 contains rotation
%   matrix of of the humerus relative to the scapula 
%
%Outputs:
%   -plane: plane of elevation, in degrees (alpha)
%   -abd: abduction, in degrees (beta)
%   -axial: axial rotation, in degrees (gamma)
%
%
% Authors: Erin CS Lee, Michael J Rainbow
% Date: 2022-11-25
% Correspondance: erin.lee@queensu.ca
%-------------------------------------------------------------------------

for k = 1:size(Tsh,3)
    
    T = Tsh(1:3,1:3,k);
    
    %See Equation 1, rotation matrix is opposite of usual
    
    %Equation 3 from paper (but using our matrix convention)
   % alpha  = sign(T(3,2))*acos(-T(1,2)/norm([T(1,2), T(3,2)]));
    if sign(T(3,2))==1
         alpha  = sign(T(3,2))*acos(-T(1,2)/norm([T(1,2), T(3,2)]));
    elseif sign(T(3,2))==-1
        alpha  = sign(T(3,2))*acos(-T(1,2)/norm([T(1,2), T(3,2)]));
    else %sign == 0
        alpha  = acos(-T(1,2)/norm([T(1,2), T(3,2)]));
    end
    
    %Equation 4 -> elevation angle
    beta = acos(T(2,2));
    
    %pg 1383, set alpha=0 when beta=0 or pi (has no practical meaning)
    if abs(beta-pi) < 1e-7 || abs(beta) < 1e-7
        alpha = 0;
    end
    
    %(matrix for long axis rotation accounting for axial correction)
    a = alpha; b = beta; %g = wrapToHalfPi(a)*b/(pi/2); 
    g = (a)*b/(pi/2);
    R_l = [(cos(g) - cos(a)^2*sin(b)^2*(cos(g) - 1))*(cos(b) - sin(a)^2*(cos(b) - 1)) - cos(a)*sin(b)*(sin(a)*sin(b)*sin(g) - cos(a)*cos(b)*sin(b)*(cos(g) - 1)) - cos(a)*sin(a)*(cos(b) - 1)*(cos(a)*sin(a)*(cos(g) - 1)*sin(b)^2 + cos(b)*sin(g)), sin(a)*sin(b)*(cos(a)*sin(a)*(cos(g) - 1)*sin(b)^2 + cos(b)*sin(g)) - cos(a)*sin(b)*(cos(g) - cos(a)^2*sin(b)^2*(cos(g) - 1)) - cos(b)*(sin(a)*sin(b)*sin(g) - cos(a)*cos(b)*sin(b)*(cos(g) - 1)), (cos(a)*sin(a)*(cos(g) - 1)*sin(b)^2 + cos(b)*sin(g))*(cos(b) - cos(a)^2*(cos(b) - 1)) + sin(a)*sin(b)*(sin(a)*sin(b)*sin(g) - cos(a)*cos(b)*sin(b)*(cos(g) - 1)) - cos(a)*sin(a)*(cos(g) - cos(a)^2*sin(b)^2*(cos(g) - 1))*(cos(b) - 1);
            (sin(a)*sin(b)*sin(g) + cos(a)*cos(b)*sin(b)*(cos(g) - 1))*(cos(b) - sin(a)^2*(cos(b) - 1)) + cos(a)*sin(b)*(cos(g) - cos(b)^2*(cos(g) - 1)) - cos(a)*sin(a)*(cos(b) - 1)*(cos(a)*sin(b)*sin(g) - cos(b)*sin(a)*sin(b)*(cos(g) - 1)),     cos(b)*(cos(g) - cos(b)^2*(cos(g) - 1)) - cos(a)*sin(b)*(sin(a)*sin(b)*sin(g) + cos(a)*cos(b)*sin(b)*(cos(g) - 1)) + sin(a)*sin(b)*(cos(a)*sin(b)*sin(g) - cos(b)*sin(a)*sin(b)*(cos(g) - 1)),     (cos(a)*sin(b)*sin(g) - cos(b)*sin(a)*sin(b)*(cos(g) - 1))*(cos(b) - cos(a)^2*(cos(b) - 1)) - sin(a)*sin(b)*(cos(g) - cos(b)^2*(cos(g) - 1)) - cos(a)*sin(a)*(cos(b) - 1)*(sin(a)*sin(b)*sin(g) + cos(a)*cos(b)*sin(b)*(cos(g) - 1));
            - (cos(b)*sin(g) - cos(a)*sin(a)*sin(b)^2*(cos(g) - 1))*(cos(b) - sin(a)^2*(cos(b) - 1)) - cos(a)*sin(b)*(cos(a)*sin(b)*sin(g) + cos(b)*sin(a)*sin(b)*(cos(g) - 1)) - cos(a)*sin(a)*(cos(g) - sin(a)^2*sin(b)^2*(cos(g) - 1))*(cos(b) - 1), sin(a)*sin(b)*(cos(g) - sin(a)^2*sin(b)^2*(cos(g) - 1)) - cos(b)*(cos(a)*sin(b)*sin(g) + cos(b)*sin(a)*sin(b)*(cos(g) - 1)) + cos(a)*sin(b)*(cos(b)*sin(g) - cos(a)*sin(a)*sin(b)^2*(cos(g) - 1)), (cos(g) - sin(a)^2*sin(b)^2*(cos(g) - 1))*(cos(b) - cos(a)^2*(cos(b) - 1)) + sin(a)*sin(b)*(cos(a)*sin(b)*sin(g) + cos(b)*sin(a)*sin(b)*(cos(g) - 1)) + cos(a)*sin(a)*(cos(b) - 1)*(cos(b)*sin(g) - cos(a)*sin(a)*sin(b)^2*(cos(g) - 1))];
    
    %Equation 10, the x-axis following long axis rotation
    v_p =   R_l*[1;0;0];
    v_1 = T(:,1);  %a1 from final attitude
    
   %equation 13 - if beta=180, then the magnitude is zero --> this avoids
   %nans
    if norm(cross(v_p,v_1)) == 0
        a_p = cross(v_p,v_1);
    else
        a_p = cross(v_p,v_1)/norm(cross(v_p,v_1));
    end
    
    %     %Equation 11
    gamma = sign(dot(a_p,T(:,2)))*acos(dot(v_p,v_1)/(norm(v_p)*norm(v_1)));
    
    abd(k,1) = rad2deg(real(beta));
    plane(k,1) = rad2deg(real(alpha));
    axial(k,1) = rad2deg(real(gamma));
    
    if isnan(beta) || isnan(alpha) || isnan(gamma)
        k %break
    end
    
end

end