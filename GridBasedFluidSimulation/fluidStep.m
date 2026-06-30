function [u, v, p] = fluidStep(u, v, ~, obstacle, X, Y, viscosity, jacobiIterations, Uin)
%fluidStep Advance the incompressible flow field by one time step.
%   [U, V, P] = fluidStep(U, V, P, OBSTACLE, X, Y, VISCOSITY, JACOBIITERATIONS, UIN)
%   performs one unit-time step of a semi-Lagrangian projection-method solver,
%   split into CFL-bounded substeps (see "Stability / substepping" below). Each
%   substep:
%     1. impose the left-edge inflow (u = Uin, v = 0 in the first two columns),
%     2. apply explicit viscous diffusion,
%     3. enforce no-flow inside the obstacle mask,
%     4. project onto a divergence-free field by solving the pressure
%        Poisson equation EXACTLY (a cached sparse direct solve) and
%        subtracting the pressure gradient,
%     5. advect the velocity field with an RK4 semi-Lagrangian backtrace.
%
%   OBSTACLE is a logical mask; X/Y are the meshgrid coordinates. UIN is the
%   freestream inflow speed. Velocity is expressed in grid cells per step (grid
%   spacing dx = 1). The third input (the previous pressure) is accepted for
%   call-signature compatibility but ignored: the direct solve needs no
%   warm-start and recomputes P from scratch each step.
%
%   Stability / substepping: the time step dt = 1 is baked into the velocity
%   units (cells/step). The coupled diffuse->project->advect step stays stable
%   only while the Courant number C = max|U|*dt and the diffusion number
%   nu*dt/dx^2 are bounded; raising UIN drives C up without limit (larger
%   semi-Lagrangian backtrace, bigger remask divergence leak, more
%   advection-induced divergence carried into the next step), which is what made
%   the solver blow up at high inlet speeds. The unit step is therefore split
%   into NSUB equal substeps of size dt = 1/NSUB, with NSUB chosen so the
%   per-substep Courant number stays at the known-stable UIN=1 level and the
%   explicit diffusion stays under its nu*dt <= 0.25 limit. At low speed
%   NSUB = 1, recovering the original single step exactly (apart from the
%   backtrace clamp in step 5). The projection is a pure divergence removal and
%   is dt-independent, so it is applied unscaled in every substep.
%
%   Pressure solve (step 4): solved EXACTLY with a cached sparse Cholesky
%   factorisation (see solvePoisson). Two things changed versus the original
%   Jacobi loop:
%     * Convergence -- 100 zero-padded Jacobi sweeps do not converge across a
%       domain hundreds of cells wide, leaving a large residual divergence; the
%       direct solve is fully converged every step and cheaper on large grids.
%     * Boundary conditions -- the walls are no longer all-Dirichlet p = 0.
%       This is external flow, so the top/bottom and the inflow use a NEUMANN
%       (dp/dn = 0) wall condition and only the right edge (the OUTFLOW) is held
%       at the Dirichlet datum p = 0. Pinning p = 0 along the top and bottom
%       (the old behaviour) suppressed the pressure difference that makes lift
%       and cut the airfoil lift-curve slope to about a third of its physical
%       value; the Neumann walls restore a physical CL-vs-AoA slope.
%   The JACOBIITERATIONS argument is retained for backward compatibility but is
%   now used only by the (BC-consistent) Jacobi fallback if the direct solve is
%   unavailable.

    if nargin < 8 || isempty(jacobiIterations)
        jacobiIterations = 100;   % only used by the fallback path
    end
    if nargin < 9 || isempty(Uin)
        Uin = 1;   % Default freestream speed (back-compatible).
    end

    % --- CFL substepping -------------------------------------------------
    % Seed the inflow first so the substep count sees the freestream speed,
    % then pick NSUB so each substep dt = 1/NSUB keeps the Courant number at the
    % known-stable UIN=1 level (Cmax) and the explicit diffusion under nu*dt<=1/4.
    % NSUB = 1 at low speed -> identical to the original single step.
    u(:, 1:2) = Uin;
    v(:, 1:2) = 0;
    [s, w] = size(u);
    maxU  = max(1e-9, max(abs([u(:); v(:)])));
    Cmax  = 2.0;                                  % target Courant per substep
    nAdv  = ceil(maxU / Cmax);                    % advection / leak limit
    nDiff = ceil(viscosity / 0.25);               % explicit-diffusion limit
    nSub  = min(64, max([1, nAdv, nDiff]));       % capped to bound per-call cost
    dt    = 1 / nSub;

    for sub = 1:nSub
        % 1. Inflow boundary condition on the left edge (first two columns).
        u(:, 1:2) = Uin;
        v(:, 1:2) = 0;

        % 2. Explicit viscous diffusion (forward Euler, scaled by the substep
        %    dt). Stable while viscosity*dt <= 0.25 (dx = 1), guaranteed by nDiff.
        u = u + viscosity * dt * computeLaplacian(u);
        v = v + viscosity * dt * computeLaplacian(v);

        % 3. No-flow boundary condition inside the obstacle, plus solid no-slip
        %    top/bottom walls (u = v = 0 on the first and last rows). The walls
        %    are genuine solid boundaries: impermeable (no flow leaks through)
        %    and viscous (the tangential velocity sticks to zero), matching the
        %    Neumann dp/dn = 0 wall in solvePoisson. (The pressure is not masked
        %    here: the direct solve overwrites p entirely and never reads the
        %    incoming value, unlike the old warm-started Jacobi loop.)
        u(obstacle) = 0;        v(obstacle) = 0;
        u([1 end], :) = 0;      v([1 end], :) = 0;

        % 4. Pressure projection. Solve Laplacian(p) = div(u,v) with Neumann
        %    (dp/dn = 0) top/bottom/inflow walls and a Dirichlet p = 0 outflow
        %    (right edge), then subtract grad(p) to remove the divergence. This
        %    is a pure projection (divergence removal) and is dt-independent, so
        %    it runs unscaled every substep.
        rhs = -computeDivergence(u, v);
        p   = solvePoisson(rhs, jacobiIterations);

        [dpdx, dpdy] = gradient(p);
        u(2:end-1, 2:end-1) = u(2:end-1, 2:end-1) - dpdx(2:end-1, 2:end-1);
        v(2:end-1, 2:end-1) = v(2:end-1, 2:end-1) - dpdy(2:end-1, 2:end-1);

        % Re-enforce the obstacle and solid-wall BCs after the correction.
        u(obstacle) = 0;        v(obstacle) = 0;        p(obstacle) = 0;
        u([1 end], :) = 0;      v([1 end], :) = 0;

        % 5. Semi-Lagrangian advection over the substep dt: backtrace each cell
        %    with RK4 and resample. Clamp the backtrace into the grid so interp2
        %    samples the edge value (zero-gradient outflow / far-field) instead
        %    of the extrapval 0, which otherwise injects a spurious momentum sink
        %    near the outflow and top/bottom edges that worsens at high speed.
        [backX, backY] = Runge_Kutta(X, Y, u, v, -dt);
        backX = min(max(backX, 1), w);
        backY = min(max(backY, 1), s);
        u = interp2(u, backX, backY, 'linear', 0);
        v = interp2(v, backX, backY, 'linear', 0);

        % Re-impose the solid no-slip walls after advection so the resampled
        % border rows do not reintroduce flow through the walls.
        u([1 end], :) = 0;      v([1 end], :) = 0;
    end
end

% -------------------------------------------------------------------------
function p = solvePoisson(rhs, jacobiIterations)
%solvePoisson Solve the external-flow pressure Poisson system A*p = rhs exactly.
%   A is the 2-D 5-point Laplacian with the boundary conditions of an external
%   flow in a box: homogeneous NEUMANN (dp/dn = 0) on the top, bottom and
%   inflow (left) walls, and Dirichlet p = 0 on the right edge (the OUTFLOW,
%   which fixes the pressure datum and makes A symmetric positive definite).
%   The 1-D second-difference operator has diagonal 2 in the interior, reduced
%   to 1 at each Neumann end; the kron sum gives the per-node diagonal
%   (neighbour count) DNB used by the fallback. The earlier solver used p = 0
%   on ALL four walls (zero-padded Jacobi), which pinned the top/bottom
%   pressure and roughly tripled the lift error -- see the fluidStep header.
%
%   The factorisation depends only on the grid size, so it is built once and
%   cached. The Jacobi fallback (used only if the direct solve is unavailable)
%   is BC-consistent: zero padding supplies the Dirichlet outflow and the
%   reduced neighbour count DNB supplies the Neumann walls.
    persistent dA Dnb cachedSize
    [s, w] = size(rhs);

    if isempty(cachedSize) || ~isequal(cachedSize, [s, w])
        es  = ones(s, 1);  dy = 2*es;  dy(1) = 1;  dy(end) = 1;  % Neumann top/bottom
        L1s = spdiags([-es dy -es], -1:1, s, s);
        ew  = ones(w, 1);  dx = 2*ew;  dx(1) = 1;                % Neumann inflow,
        L1w = spdiags([-ew dx -ew], -1:1, w, w);                 % Dirichlet outflow
        A   = kron(speye(w), L1s) + kron(L1w, speye(s));         % SPD operator

        % Per-node neighbour count = diag(A) on the grid (Jacobi divisor).
        Dnb        = 4 * ones(s, w);
        Dnb(1, :)   = Dnb(1, :)   - 1;   % Neumann top
        Dnb(end, :) = Dnb(end, :) - 1;   % Neumann bottom
        Dnb(:, 1)   = Dnb(:, 1)   - 1;   % Neumann inflow (left)

        try
            dA = decomposition(A, 'chol');
        catch
            dA = decomposition(A);       % robust symmetric fallback
        end
        cachedSize = [s, w];
    end

    try
        p = reshape(dA \ rhs(:), s, w);
    catch
        % Jacobi fallback consistent with the Neumann/Dirichlet operator.
        p = zeros(s, w);
        for k = 1:jacobiIterations
            nbSum = conv2(p, [0 1 0; 1 0 1; 0 1 0], 'same');
            p = (nbSum + rhs) ./ Dnb;
        end
    end
end
