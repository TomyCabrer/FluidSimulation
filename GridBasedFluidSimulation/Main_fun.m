function Main_fun()
%Main_fun Run the interactive grid-based fluid simulation.
%   Reads the current parameters from the global sim_params (populated by the
%   GUI), advances a semi-Lagrangian incompressible solver and animates passive
%   tracer particles until the user presses Stop or closes the simulation
%   figure. The final velocity and pressure fields are stored in sim_results.
%
%   The simulation window offers live controls (callbacks fire during drawnow):
%     * a Display popup to switch the background field shown behind the
%       particles: Particles only / Pressure / Velocity magnitude / Vorticity;
%     * a Stop button for a clean exit that leaves the final frame on screen.
%
%   When the obstacle has resolved bodies, the title also reports per-body
%   lift/drag coefficients (qualitative; see computeAeroForces).
%
%   The per-step physics lives in fluidStep; this function owns the particle
%   bookkeeping and visualisation.

    global sim_params

    s         = sim_params.s;       % Grid height (rows)
    ar        = sim_params.ar;      % Aspect ratio -> grid width = s*ar
    obstacle  = sim_params.ob;      % Logical obstacle mask
    viscosity = sim_params.vis;     % Kinematic viscosity
    Uin       = sim_params.Uin;     % Inflow (freestream) speed
    bodies    = sim_params.bodies;  % Per-body struct array (for CL/CD)

    jacobiIterations = 100;         % Pressure-Poisson Jacobi sweeps per step
    maxParticles     = 50000;       % Cap on tracer particles (bounds cost)

    % Coordinate grid used for advection.
    [X, Y] = meshgrid(1:s*ar, 1:s);

    % Pressure and velocity fields (start at rest).
    p = zeros(s, s*ar);
    u = zeros(s, s*ar);
    v = zeros(s, s*ar);

    % Tracer particles seeded in the inflow (left two columns); the same seed
    % is re-injected every step to maintain a continuous stream.
    [seedX, seedY] = meshgrid(1:2, 1:s);
    px = seedX(:);
    py = seedY(:);
    inflowX = px;
    inflowY = py;

    % Close the obstacle preview and reuse figure 1 for the animation, leaving
    % the control GUI open so parameters can be changed and the sim re-run.
    if ishandle(2), close(2); end
    f  = figure(1);
    clf(f);
    % Large animation window (90% x 80% of the screen) so the wide, short flow
    % domain (width = s*ar) is shown big.
    set(f, 'Name', 'Fluid simulation', 'NumberTitle', 'off', ...
           'Units', 'normalized', 'Position', [0.04, 0.12, 0.92, 0.78]);
    ax = axes('Parent', f, 'Position', [0.06, 0.10, 0.90, 0.80]);

    % Background scalar field, created FIRST so it sits behind the particles.
    % u/v/p are laid out [row = Y, col = X], which is exactly imagesc's CData
    % orientation, so the matrix is assigned directly (no transpose).
    hField = imagesc(ax, 1:s*ar, 1:s, zeros(s, s*ar));
    set(hField, 'Visible', 'off', 'AlphaData', ~obstacle);
    hold(ax, 'on')
    colormap(ax, parula)
    hCB = colorbar(ax); set(hCB, 'Visible', 'off');

    % Tracer particles and the static obstacle, drawn on top of the field.
    hParticles = scatter(ax, px, py, 1, 'filled', 'MarkerFaceColor', [0 0.4470 0.7410]);
    [obsY, obsX] = find(obstacle);
    plot(ax, obsX, obsY, 'ok', 'MarkerSize', 4);
    uistack(hField, 'bottom');

    % imagesc flips YDir; restore Y-up so row 1 sits at the bottom, matching the
    % particle convention (py = row).
    set(ax, 'YDir', 'normal')
    axis(ax, 'equal'); axis(ax, [0 s*ar 0 s])
    xlabel(ax, 'X'); ylabel(ax, 'Y'); grid(ax, 'on');
    hTitle = title(ax, '');

    % Live controls. Callbacks only write appdata (they fire during drawnow);
    % the loop reads the flags each frame.
    setappdata(f, 'fieldMode', sim_params.displayMode);
    setappdata(f, 'stop', false);
    modeKeys   = {'particles', 'pressure', 'velocity', 'vorticity'};
    modeLabels = {'Particles only', 'Pressure', 'Velocity magnitude', 'Vorticity'};
    startIdx   = find(strcmpi(modeKeys, sim_params.displayMode), 1);
    if isempty(startIdx), startIdx = 1; end
    uicontrol(f, 'Style', 'popupmenu', 'Units', 'normalized', ...
              'Position', [0.01 0.95 0.26 0.05], ...
              'String', modeLabels, 'Value', startIdx, ...
              'Callback', @(src, ~) setappdata(f, 'fieldMode', modeKeys{src.Value}));
    uicontrol(f, 'Style', 'pushbutton', 'String', 'Stop', 'Units', 'normalized', ...
              'Position', [0.90 0.95 0.09 0.05], ...
              'Callback', @(~, ~) setappdata(f, 'stop', true));

    % Main loop: runs until the user presses Stop or closes the figure.
    % ishandle is checked FIRST so getappdata is never called on a dead handle.
    while ishandle(f) && ~getappdata(f, 'stop')
        [u, v, p] = fluidStep(u, v, p, obstacle, X, Y, viscosity, jacobiIterations, Uin);

        % Advect tracer particles forward over the unit frame, then re-seed the
        % inflow. The hop is CFL-substepped (matching fluidStep) so a fast
        % freestream cannot fling a particle clear across the obstacle in a
        % single step -- tunnelling through it and tearing up the streaklines.
        % The arrays grow by the inflow seed each step (and are capped below), so
        % growth is bounded and preallocation is not applicable here.
        maxU = max(1e-9, max(abs([u(:); v(:)])));
        nSub = min(64, max(1, ceil(maxU / 2.0)));
        for sub = 1:nSub
            [px, py] = Runge_Kutta(px, py, u, v, 1/nSub);
        end
        px = [px; inflowX];   %#ok<AGROW>
        py = [py; inflowY];   %#ok<AGROW>

        % Drop particles that left the domain OR drifted into the obstacle. A
        % tracer that enters the mask meets the zeroed interior velocity and
        % freezes there; without this cull it piles into a growing static blob on
        % the body (worse the longer the run and the faster the flow).
        inDomain = px > 0 & px <= s*ar & py > 0 & py <= s;
        keepP    = inDomain;
        ci = min(max(round(px), 1), s*ar);
        ri = min(max(round(py), 1), s);
        keepP(inDomain) = ~obstacle(sub2ind(size(obstacle), ri(inDomain), ci(inDomain)));
        px = px(keepP);
        py = py(keepP);

        % Cap the particle count (keep the most recently seeded) to bound the
        % per-frame cost as particles recirculate.
        if numel(px) > maxParticles
            keep = numel(px) - maxParticles + 1 : numel(px);
            px = px(keep);
            py = py(keep);
        end

        % The user may have closed the figure during the step.
        if ~ishandle(f)
            break
        end

        % Update the reusable graphics objects in place.
        set(hParticles, 'XData', px, 'YData', py);
        updateField(ax, hField, hCB, getappdata(f, 'fieldMode'), u, v, p);
        set(hTitle, 'String', titleText(u, v, p, bodies, Uin, viscosity));
        drawnow
    end

    % Persist the final fields for post-processing (reached on Stop or close).
    global sim_results
    sim_results.u = u;
    sim_results.v = v;
    sim_results.p = p;
end

% -------------------------------------------------------------------------
function updateField(ax, hField, hCB, mode, u, v, p)
%updateField Update the background field CData in place for the chosen mode.
    switch mode
        case 'pressure'
            set(hField, 'CData', p, 'Visible', 'on'); setSymClim(ax, p);
            hCB.Label.String = 'pressure';
        case 'velocity'
            C = hypot(u, v);
            set(hField, 'CData', C, 'Visible', 'on'); set(ax, 'CLimMode', 'auto');
            hCB.Label.String = '|U|';
        case 'vorticity'
            C = computeVorticity(u, v);
            set(hField, 'CData', C, 'Visible', 'on'); setSymClim(ax, C);
            hCB.Label.String = '\omega';
        otherwise   % 'particles' (or anything unknown) -> field hidden
            set(hField, 'Visible', 'off'); set(hCB, 'Visible', 'off');
            return
    end
    set(hCB, 'Visible', 'on');
end

% -------------------------------------------------------------------------
function setSymClim(ax, C)
%setSymClim Symmetric colour limits about zero for signed fields.
    m = max(abs(C(:)));
    if isfinite(m) && m > 0
        set(ax, 'CLim', [-m m]);
    else
        set(ax, 'CLim', [-1 1]);
    end
end

% -------------------------------------------------------------------------
function str = titleText(u, v, p, bodies, Uin, nu)
%titleText Build the title: max velocity plus per-body CL/CD (qualitative).
    str = sprintf('max|U| = %.3f', max(u(:)));
    for k = 1:numel(bodies)
        [cl, cd] = computeAeroForces(p, u, v, bodies(k).mask, Uin, bodies(k).chord, 1, nu);
        str = [str, sprintf('   |  %s: C_L=%.2f  C_D=%.2f', bodies(k).name, cl, cd)]; %#ok<AGROW>
    end
    if ~isempty(bodies)
        str = [str, '   (C_L/C_D qualitative)'];
    end
end
