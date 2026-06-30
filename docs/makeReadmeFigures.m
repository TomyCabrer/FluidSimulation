function makeReadmeFigures()
%makeReadmeFigures Regenerate the figures embedded in the project README.
%   Runs the solver headlessly for a few representative cases and writes PNGs
%   into docs/images/. Re-run after changing the geometry, GUI or numerics to
%   keep the README pictures in sync. No GUI and no toolboxes beyond base
%   MATLAB are required.
%
%   Figures produced (docs/images/):
%     geometry_gallery.png    SG6043, NACA8412 and a slotted multi-element
%                             tandem (negative gap) - the geometry capability.
%     airfoil_velocity.png    Velocity magnitude + particle streaklines around
%                             an SG6043 at incidence.
%     airfoil_fields.png      Pressure and vorticity for the same run.
%     tandem_velocity.png     Velocity + vorticity through the multi-element
%                             (F1-style) tandem wing.
%     cl_polar.png            Lift/drag AoA sweep vs the published SG6043 polar.

    here   = fileparts(mfilename('fullpath'));      % docs/
    root   = fileparts(here);                       % repo root
    src    = fullfile(root, 'GridBasedFluidSimulation');
    addpath(src); addpath(fullfile(src, 'GUI'));
    outdir = fullfile(here, 'images');
    if ~exist(outdir, 'dir'), mkdir(outdir); end

    set(0, 'DefaultFigureVisible', 'off');
    global sim_params %#ok<GVMIS>
    run(fullfile(src, 'Geometry.m'));               % defaults into sim_params
    sim_params.vis = 0.03;

    % ---- 1. Geometry gallery -------------------------------------------------
    fig = figure('Color', 'w', 'Position', [100 100 1500 360]);
    tl  = tiledlayout(fig, 1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');

    nexttile(tl);
    sp = baseAirfoil(sim_params, 'SG6043', 8);
    drawGeometry(sp, 'SG6043,  AoA 8\circ');

    nexttile(tl);
    sp = baseAirfoil(sim_params, 'NACA8412', 6);
    drawGeometry(sp, 'NACA8412,  AoA 6\circ');

    nexttile(tl);
    sp = baseTandem(sim_params);
    drawGeometry(sp, 'Tandem: smaller 2nd, below & behind');

    title(tl, 'Geometry: selectable airfoils and tandem configurations', ...
          'FontWeight', 'bold');
    exportgraphics(fig, fullfile(outdir, 'geometry_gallery.png'), 'Resolution', 140);
    close(fig);

    % ---- 2 & 3. Single-airfoil flow -----------------------------------------
    sp = baseAirfoil(sim_params, 'SG6043', 8);
    sp.Uin = 1.5;
    [u, v, p, ob, bodies, px, py] = runFlow(sp, 600, true);

    fig = figure('Color', 'w', 'Position', [100 100 1200 320]);
    ax  = axes(fig);
    renderField(ax, hypot(u, v), ob, sp, '|U|  -  SG6043, AoA 8\circ, U_{in}=1.5', ...
                parula, 'seq');
    scatter(ax, px, py, 2, 'w', 'filled', 'MarkerFaceAlpha', 0.5);
    exportgraphics(fig, fullfile(outdir, 'airfoil_velocity.png'), 'Resolution', 140);
    close(fig);

    fig = figure('Color', 'w', 'Position', [100 100 1200 560]);
    tl  = tiledlayout(fig, 2, 1, 'Padding', 'compact', 'TileSpacing', 'compact');
    renderField(nexttile(tl), p, ob, sp, 'Pressure', divmap(), 'robust');
    renderField(nexttile(tl), computeVorticity(u, v), ob, sp, ...
                'Vorticity \omega', divmap(), 'sym0');
    title(tl, 'SG6043 at AoA 8\circ: pressure and vorticity', 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(outdir, 'airfoil_fields.png'), 'Resolution', 140);
    close(fig);

    % ---- 4. Multi-element tandem flow ---------------------------------------
    sp = baseTandem(sim_params);
    sp.Uin = 1.5;
    [u, v, p, ob, bodies] = runFlow(sp, 600, false); %#ok<ASGLU>

    fig = figure('Color', 'w', 'Position', [100 100 1200 560]);
    tl  = tiledlayout(fig, 2, 1, 'Padding', 'compact', 'TileSpacing', 'compact');
    renderField(nexttile(tl), hypot(u, v), ob, sp, 'Velocity magnitude |U|', ...
                parula, 'seq');
    renderField(nexttile(tl), computeVorticity(u, v), ob, sp, ...
                'Vorticity \omega', divmap(), 'sym0');
    title(tl, 'Tandem wing: smaller 2nd element, below and a little behind', ...
          'FontWeight', 'bold');
    exportgraphics(fig, fullfile(outdir, 'tandem_velocity.png'), 'Resolution', 140);
    close(fig);

    % ---- 4b. Flow past a sphere (2-D cylinder) ------------------------------
    % Taller, less-blocked domain so the separated wake (not channel blockage)
    % sets the velocity scale and the vortex street is clear behind the body.
    sp = sim_params;
    sp.s = 80; sp.ar = 5;
    sp.shape = 'sphere'; sp.ObstSize = 44; sp.DispRight = 24; sp.DispUp = 40;
    sp.Uin = 1.5; sp.vis = 0.02;
    [u, v, p, ob, bodies] = runFlow(sp, 850, false); %#ok<ASGLU>

    fig = figure('Color', 'w', 'Position', [100 100 1200 560]);
    tl  = tiledlayout(fig, 2, 1, 'Padding', 'compact', 'TileSpacing', 'compact');
    renderField(nexttile(tl), hypot(u, v), ob, sp, 'Velocity magnitude |U|', ...
                parula, 'seq');
    renderField(nexttile(tl), computeVorticity(u, v), ob, sp, ...
                'Vorticity \omega', divmap(), 'sym0');
    title(tl, 'Flow past a sphere (2-D cylinder): separated wake', 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(outdir, 'sphere_flow.png'), 'Resolution', 140);
    close(fig);

    % ---- 5. CL/CD polar vs SG6043 reference ---------------------------------
    sim_params.shape = 'airfoil';
    sim_params.foilName = 'SG6043';
    sim_params.foil = airfoilLibrary('SG6043');
    sim_params.AoA = 0; sim_params.Uin = 1; sim_params.DispUp = 30;
    compareToAirfoilData(-4:2:10, 220, 60);         % builds its own figure
    % Its onCleanup restorer redraws the obstacle preview last, so grab the
    % polar figure explicitly by name rather than trusting gcf.
    fpolar = findobj('Type', 'figure', 'Name', 'SG6043: simulation vs reference polar');
    exportgraphics(fpolar(1), fullfile(outdir, 'cl_polar.png'), 'Resolution', 140);
    close(fpolar);

    fprintf('Wrote README figures to %s\n', outdir);
end

% =========================================================================
function sp = baseAirfoil(sp, name, aoa)
    sp.shape = 'airfoil';
    sp.foilName = name;
    sp.foil = airfoilLibrary(name);
    sp.AoA = aoa;
    sp.DispUp = 30; sp.DispRight = 5; sp.ObstSize = 90;
end

function sp = baseTandem(sp)
    sp.shape = 'tandem';
    sp.foilName = 'NACA6412';
    sp.foil = airfoilLibrary('NACA6412');
    sp.AoA = 4; sp.TandemAoA2 = 7;
    sp.TandemStagger = -16;     % 2nd element below the main
    sp.TandemGap = 14;          % a little behind
    sp.TandemScale2 = 0.55;     % smaller 2nd element
    sp.DispUp = 36; sp.DispRight = 6; sp.ObstSize = 80;
end

function [u, v, p, ob, bodies, px, py] = runFlow(sp, nSteps, withParticles)
%runFlow Advance the solver nSteps and (optionally) advect tracer particles.
    s = sp.s; ar = sp.ar; W = s*ar; vis = sp.vis; Uin = sp.Uin;
    [X, Y] = meshgrid(1:W, 1:s);
    wq = warning('off', 'all');
    [ob, bodies] = buildObstacle(sp);
    warning(wq);
    u = zeros(s, W); v = u; p = u;
    [sx, sy] = meshgrid(1:2, 1:s); px = sx(:); py = sy(:);
    for it = 1:nSteps
        [u, v, p] = fluidStep(u, v, p, ob, X, Y, vis, 100, Uin);
        if withParticles
            mU = max(1e-9, max(abs([u(:); v(:)])));
            nSub = min(64, max(1, ceil(mU/2)));
            for k = 1:nSub, [px, py] = Runge_Kutta(px, py, u, v, 1/nSub); end
            px = [px; sx(:)]; py = [py; sy(:)]; %#ok<AGROW>
            in = px > 0 & px <= W & py > 0 & py <= s;
            keep = in;
            ci = min(max(round(px), 1), W); ri = min(max(round(py), 1), s);
            keep(in) = ~ob(sub2ind([s W], ri(in), ci(in)));
            px = px(keep); py = py(keep);
            if numel(px) > 40000, px = px(end-39999:end); py = py(end-39999:end); end
        end
    end
end

function drawGeometry(sp, ttl)
%drawGeometry Filled black body silhouette(s) for the geometry gallery.
    wq = warning('off', 'all');
    [~, bodies] = buildObstacle(sp);
    warning(wq);
    s = sp.s; W = s*sp.ar;
    hold on;
    for k = 1:numel(bodies)
        ol = bodies(k).outline;
        fill(ol.X_top, ol.Y_top, [0.1 0.1 0.1], 'EdgeColor', 'k', 'LineWidth', 1);
    end
    axis equal; axis([0 min(W, 160) 0 s]); box on; grid on;
    xlabel('x'); ylabel('y'); title(ttl);
end

function renderField(ax, field, ob, sp, ttl, cmap, mode)
%renderField imagesc a scalar field with the exact body mask painted black.
%   mode: 'seq'    auto colour limits (sequential field, e.g. |U|)
%         'sym0'   symmetric about 0 at the robust (98th-pct) magnitude
%         'robust' 2nd-98th-percentile window centred on the median
    s = sp.s; W = s*sp.ar;
    imagesc(ax, 1:W, 1:s, field);
    set(ax, 'YDir', 'normal'); axis(ax, 'equal'); axis(ax, [0 W 0 s]);
    colormap(ax, cmap); colorbar(ax);
    switch mode
        case 'sym0'
            m = robustMax(abs(field(:)));
            clim(ax, [-m m]);
        case 'robust'
            [lo, hi, med] = robustRange(field(:));
            r = max(hi - med, med - lo);
            clim(ax, [med - r, med + r]);
        otherwise   % 'seq' -> leave auto limits
    end
    hold(ax, 'on');
    image(ax, 1:W, 1:s, zeros(s, W, 3), 'AlphaData', double(ob));  % exact black body
    xlabel(ax, 'x'); ylabel(ax, 'y'); title(ax, ttl);
end

function m = robustMax(v)
    v = sort(v(isfinite(v)));
    if isempty(v), m = 1; return; end
    m = v(max(1, round(0.98*numel(v))));
    if ~(isfinite(m) && m > 0), m = 1; end
end

function [lo, hi, med] = robustRange(v)
    v = sort(v(isfinite(v))); n = numel(v);
    if n == 0, lo = 0; hi = 1; med = 0.5; return; end
    lo  = v(max(1, round(0.02*n)));
    hi  = v(min(n, round(0.98*n)));
    med = v(max(1, round(0.50*n)));
    if hi <= lo, hi = lo + 1; end
end

function c = divmap()
%divmap Blue-white-red diverging colormap (no toolbox dependency).
    n = 128;
    b = [0.23 0.30 0.75]; w = [1 1 1]; r = [0.71 0.02 0.15];
    top = [linspace(b(1), w(1), n)', linspace(b(2), w(2), n)', linspace(b(3), w(3), n)'];
    bot = [linspace(w(1), r(1), n)', linspace(w(2), r(2), n)', linspace(w(3), r(3), n)'];
    c = [top; bot];
end
