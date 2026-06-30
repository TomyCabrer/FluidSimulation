function [x_new, y_new] = Runge_Kutta(px, py, u, v, h)
%Runge_Kutta 4th-order Runge-Kutta advection of points through a velocity field.
% INPUT:
%   px, py - current positions of particles or grid points
%   u, v   - velocity fields in the x and y directions
%   h      - time step (positive = forward advection, negative = backward)
% OUTPUT:
%   x_new, y_new - new positions after advection
%
% Velocities are sampled with bilinear interp2; positions that fall outside
% the grid use an extrapolation value of 0 (no flow beyond the domain) rather
% than the default NaN, which would otherwise propagate into the velocity
% field and the particle positions.

    % k1: velocity at the current position.
    k1x = interp2(u, px, py, 'linear', 0);
    k1y = interp2(v, px, py, 'linear', 0);

    % k2: velocity at the midpoint stepped along k1.
    k2x = interp2(u, px + h/2 * k1x, py + h/2 * k1y, 'linear', 0);
    k2y = interp2(v, px + h/2 * k1x, py + h/2 * k1y, 'linear', 0);

    % k3: velocity at the midpoint stepped along k2.
    k3x = interp2(u, px + h/2 * k2x, py + h/2 * k2y, 'linear', 0);
    k3y = interp2(v, px + h/2 * k2x, py + h/2 * k2y, 'linear', 0);

    % k4: velocity at the end point stepped along k3.
    k4x = interp2(u, px + h * k3x, py + h * k3y, 'linear', 0);
    k4y = interp2(v, px + h * k3x, py + h * k3y, 'linear', 0);

    % Weighted average of the four slopes.
    x_new = px + h/6 * (k1x + 2*k2x + 2*k3x + k4x);
    y_new = py + h/6 * (k1y + 2*k2y + 2*k3y + k4y);
end
