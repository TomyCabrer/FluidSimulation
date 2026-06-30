function updateSimulationPreview()
%updateSimulationPreview Redraw the obstacle preview from sim_params.
%   Builds the obstacle mask for the current shape (airfoil / tandem / sphere)
%   via buildObstacle, plots the outline(s) and filled cells in figure 2, and
%   caches the mask, coordinate grid and per-body metadata back into sim_params
%   for the solver:
%       sim_params.ob     logical obstacle mask
%       sim_params.X/.Y   meshgrid coordinates
%       sim_params.bodies per-body struct array (mask/chord/name/outline)
%       sim_params.chord  reference chord of the primary body (CL/CD)

    global sim_params
    s  = sim_params.s;     % Grid height (rows)
    ar = sim_params.ar;    % Aspect ratio -> grid width = s*ar

    [X, Y] = meshgrid(1:s*ar, 1:s);

    [ob, bodies] = buildObstacle(sim_params);
    [obsY, obsX] = find(ob);

    % Reuse figure 2 (clear it) instead of destroying and recreating it on
    % every slider movement, which caused flicker.
    figure(2);
    clf;
    hold on
    for k = 1:numel(bodies)
        ol = bodies(k).outline;
        if isfield(ol, 'X_top') && ~isempty(ol.X_top), plot(ol.X_top, ol.Y_top, 'k'); end
        if isfield(ol, 'X_bot') && ~isempty(ol.X_bot), plot(ol.X_bot, ol.Y_bot, 'k'); end
    end
    plot(obsX, obsY, 'ok', 'MarkerSize', 4)   % Filled obstacle cells
    xlabel('X');
    ylabel('Y');
    title(['Obstacle preview: ', sim_params.shape]);
    axis equal;
    axis([0 s*ar 0 s]);
    hold off

    % Cache the obstacle mask, grid and body metadata for the solver.
    sim_params.ob     = ob;
    sim_params.X      = X;
    sim_params.Y      = Y;
    sim_params.bodies = bodies;
    if ~isempty(bodies)
        sim_params.chord = bodies(1).chord;
    else
        sim_params.chord = 0;
    end
end
