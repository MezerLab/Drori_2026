function [P_ext1, P_ext2] = extrapolate3D(P1, P2, distance)
% extrapolate a line (can be 3D) by a distance

% Define the direction vector
d = P2 - P1;

% Normalize the direction vector
u = d / norm(d);

% Extrapolate in both directions by the desired distance
P_ext1 = P1 - distance * u;  % Extrapolation from P1
P_ext2 = P2 + distance * u;  % Extrapolation from P2
end
