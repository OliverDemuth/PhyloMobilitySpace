function [longitude, latitude] = plot_euler_lines(plane,abduc,LAR,colour,lwid,type)
%PLOT_EULER_LINES.M Plots longitude and latitude lines for plane and abduction angles on
%cosine or sine-corrected surface.
%(Manafzadeh and Gatesy, 2020 - "A coordinate-system-independent method for comparing joint
%rotational mobilities")
%
% [longitude,latitude] = PLOT_EULER_LINES(plane,abduc,LAR,colour,lwid,type) 
%
%Inputs: 
%   -plane: nx1 of plane angle values in DEGREES 
%   -abduc: nx1 of abduction values in DEGREES (does not need to be same
%   length as 'plane')
%   -LAR: mx1 of axial rotation values at which to plot map layers 
%   -colour: line colour
%   -lwid: line width
%   -type: sine or cosine corrected? 'sin' for sin and 'cos' for cos
%Outputs:
%   -Plots the longitude and latitude lines on 3D plto
%   -longitude: cell arrays for longitude lines, where each contains the 3d coordinates of the line
%   -latitide: cell arrays for latitude lines, where each contains the 3d coordinates of the line

%central alpha is zero (ie. prime meridian) 
%
%
% Authors: Erin CS Lee, Michael J Rainbow
% Date: 2022-11-25
% Correspondance: erin.lee@queensu.ca


%add to existing plot
hold on;
for m = 1:length(LAR)
    
    %plot longitude lines
    for n = 1:length(plane);
        line_euler = [repmat(plane(n),100,1),linspace(abduc(1),abduc(end),100)',repmat(LAR(m),100,1)];
        line_map = euler2map(line_euler,type);
        plot3(line_map(:,1),line_map(:,2),line_map(:,3),'-','linewidth',lwid,'color',colour);
        longitude{n,1} = line_map;
    end
    
    %plot latitude lines
    for n = 1:length(abduc);
        line_euler = [linspace(plane(1),plane(end),100)',repmat(abduc(n),100,1),repmat(LAR(m),100,1)];
        line_map = euler2map(line_euler,type);
        plot3(line_map(:,1),line_map(:,2),line_map(:,3),'-','linewidth',lwid,'color',colour);
        latitude{n,1} = line_map;
    end    
    
end

end
        