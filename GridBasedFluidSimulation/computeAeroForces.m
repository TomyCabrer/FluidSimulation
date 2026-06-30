function [CL, CD, Fx, Fy] = computeAeroForces(p, u, v, obstacle, Uin, chord, rho, nu)
%computeAeroForces Lift/drag coefficients of a masked body on a colocated grid.
%   [CL, CD] = computeAeroForces(P, U, V, OBSTACLE, UIN, CHORD, RHO, NU)
%   integrates the pressure and skin-friction tractions over the boundary
%   faces of the logical body mask OBSTACLE and returns the nondimensional
%   lift (CL) and drag (CD) coefficients. [CL,CD,Fx,Fy] also returns the raw
%   force components.
%
%   Grid / convention (matches fluidStep.m, Geometry.m):
%     * P,U,V,OBSTACLE are (s) x (s*ar) arrays on a colocated uniform grid,
%       dx = dy = 1. Column index j = x (increases downstream, +x). Row index
%       i = y (increases up, +y) -- the solver does v = v - dpdy, so the row
%       direction is the +y / v-velocity direction (no image flip).
%     * Freestream is +x (inflow u = 1). Drag = Fx is therefore positive when
%       the net force on the body points downstream (+x). Lift = Fy is positive
%       up (+y).
%     * No-slip is enforced by zeroing u,v inside obstacle cells; p is pinned
%       to 0 inside the body, so SURFACE pressure is read from the fluid
%       neighbour, never from the obstacle cell.
%
%   Inputs:
%     P,U,V    : pressure and velocity fields (grid units; U,V in cells/step)
%     OBSTACLE : logical body mask, same size as P
%     UIN      : freestream speed (= 1 here, cells/step)
%     CHORD    : chord length in grid cells (e.g. ObstSize = 100)
%     RHO      : density (= 1)
%     NU       : kinematic viscosity (sim_params.vis = 1e-5). With rho=1 the
%                dynamic viscosity mu = rho*nu = nu.
%
%   Method:
%     (1) A boundary face is an obstacle cell touching a fluid cell. Each such
%         face has unit length (dy=dx=1) and an axis-aligned outward normal n
%         (pointing OUT of the body, into the fluid).
%     (2) Pressure force:   dF = -p_face * n * dl,  p_face = fluid-side p.
%         (Front stagnation face has n=(-1,0), p>0 => +x drag, as it must.)
%     (3) Skin friction: no-slip gives u=0 in the wall cell, so the wall-normal
%         velocity gradient ~ (U_fluid - 0)/dn with dn = 1 cell. The wall shear
%         (force/area on the body) is the TANGENTIAL part of mu*dU/dn:
%             U_t = U_fluid - (U_fluid . n) n,   dF_visc = mu * U_t * dl.
%         (Fluid streaming +x over the top face drags the body +x => +x drag.)
%     (4) Sum over all faces -> (Fx,Fy); resolve Fx=drag, Fy=lift.
%     (5) Normalise by q = 0.5*rho*Uin^2*chord (per unit span): CD=Fx/q, CL=Fy/q.

    if nargin < 7 || isempty(rho), rho = 1;    end
    if nargin < 8 || isempty(nu),  nu  = 0;    end   % set 0 to get pressure-only
    mu = rho * nu;

    % Coefficients are undefined at zero dynamic pressure; avoid 0/0 -> NaN/Inf.
    if Uin <= 0
        warning('computeAeroForces:zeroInflow', ...
                'Uin <= 0; lift/drag coefficients are undefined. Returning zeros.');
        CL = 0; CD = 0; Fx = 0; Fy = 0;
        return
    end

    O = logical(obstacle);
    Fl = ~O;                       % fluid mask
    [s, w] = size(O);

    Fx = 0; Fy = 0;

    % Face orientations: [di dj nx ny]
    %   di,dj : array offset to the fluid neighbour (drow, dcol)
    %   nx,ny : outward normal in physical (x,y).  row+1 -> +y, col+1 -> +x.
    dirs = [ 0  1   1  0;     % fluid to the right  (col+1) -> +x face
             0 -1  -1  0;     % fluid to the left   (col-1) -> -x face
             1  0   0  1;     % fluid "above"+y     (row+1) -> +y face
            -1  0   0 -1];    % fluid "below"-y     (row-1) -> -y face

    for k = 1:size(dirs,1)
        di = dirs(k,1); dj = dirs(k,2);
        nx = dirs(k,3); ny = dirs(k,4);

        % Pull the neighbour fields back onto the obstacle cell (i,j), with
        % zero padding at the domain edge so a wall-adjacent body face is
        % handled gracefully (vectorised, no loops over cells).
        Nf = false(s, w); pN = zeros(s, w); uN = zeros(s, w); vN = zeros(s, w);
        ri = max(1, 1-di):min(s, s-di);   % rows i with i+di in [1,s]
        rj = max(1, 1-dj):min(w, w-dj);   % cols j with j+dj in [1,w]
        Nf(ri, rj) = Fl(ri+di, rj+dj);
        pN(ri, rj) = p(ri+di, rj+dj);
        uN(ri, rj) = u(ri+di, rj+dj);
        vN(ri, rj) = v(ri+di, rj+dj);

        faces = O & Nf;                   % body cells with a fluid neighbour here

        % ---- Pressure force:  dF = -p_face * n * dl  (dl = 1) ----
        sp = sum(pN(faces));
        Fx = Fx - sp * nx;
        Fy = Fy - sp * ny;

        % ---- Skin friction:  dF = mu * U_tangential * dl  (dn = 1) ----
        if mu ~= 0
            Uf = uN(faces);  Vf = vN(faces);
            Udotn = Uf*nx + Vf*ny;        % normal component
            Ut = Uf - Udotn*nx;           % tangential x
            Vt = Vf - Udotn*ny;           % tangential y
            Fx = Fx + mu * sum(Ut);
            Fy = Fy + mu * sum(Vt);
        end
    end

    q  = 0.5 * rho * Uin^2 * max(chord, 1);   % dynamic pressure * chord (per span)
    CD = Fx / q;                          % drag  (+x)
    CL = Fy / q;                          % lift  (+y)
end
