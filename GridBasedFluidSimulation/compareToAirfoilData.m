function results = compareToAirfoilData(alphaList, nSteps, nAvg)
%compareToAirfoilData Sweep angle of attack and compare CL/CD to SG6043 data.
%   RESULTS = compareToAirfoilData() runs the solver for a single SG6043 foil at
%   a range of angles of attack, time-averages the lift/drag coefficients over
%   the last steps of each run, and plots them against the published SG6043
%   reference polar (see sg6043Reference). It returns a struct with the swept
%   angles and the simulated/reference coefficients.
%
%   compareToAirfoilData(ALPHALIST, NSTEPS, NAVG) overrides the angle list
%   (deg), the number of solver steps per angle, and the number of trailing
%   steps to average (defaults: -4:2:12, 150 steps, average last 50).
%
%   The current sim_params is used for grid size, aspect ratio, viscosity,
%   inflow speed and obstacle size. The shape is forced to 'airfoil' for the
%   sweep and the original AoA/shape are restored on exit (even on error).
%
%   WARNING: the coefficients are QUALITATIVE. The pressure solve uses the
%   physical external-flow walls (Neumann top/bottom/inflow, Dirichlet outflow),
%   which restores a physical CL-vs-AoA SLOPE (it tracks the reference and
%   sharpens further with grid resolution). The ABSOLUTE lift, however, stays
%   low and the zero-lift angle sits near 0 deg instead of the reference
%   ~-4.5 deg. This absolute offset is FUNDAMENTAL to this solver class, not a
%   tuning bug -- it was investigated directly and does not close:
%     (1) Reynolds mismatch. The effective Re ~ Uin*chord/vis ~ 3e3 is ~70x
%         below the XFOIL Re=2e5 reference; a real SG6043 at Re~3e3 (thick
%         laminar boundary layer, partial separation) genuinely makes much
%         less camber lift than at 2e5, so part of the gap is physics.
%     (2) Sustainable bound circulation is capped. The staircased mask, the
%         1-cell boundary layer, the leak through the (no-penetration-free)
%         mask and semi-Lagrangian numerical diffusion let the body hold only
%         a small bound vortex. Direct tests -- finer rasterisation, a sharp
%         trailing-edge Kutta strip, and explicit circulation injection on the
%         near-wall band -- all SATURATE CL(0) near +0.1, far short of the
%         inviscid ~+0.6, and push the field toward instability beyond that.
%   Read the plot for relative trends (slope of CL vs alpha, drag bucket), not
%   absolute values; it will not match XFOIL.

    global sim_params

    if nargin < 1 || isempty(alphaList), alphaList = -4:2:12; end
    if nargin < 2 || isempty(nSteps),    nSteps    = 150;     end
    if nargin < 3 || isempty(nAvg),      nAvg      = 50;      end
    nAvg = max(1, min(nAvg, nSteps));   % average at least 1, at most nSteps

    s   = sim_params.s;
    ar  = sim_params.ar;
    vis = sim_params.vis;
    Uin = sim_params.Uin;
    jacobiIterations = 100;
    [X, Y] = meshgrid(1:s*ar, 1:s);

    % Restore the user's AoA/shape/airfoil (and refresh the preview) on any exit
    % path. The comparison is against the SG6043 reference polar, so the sweep is
    % forced onto a single SG6043 foil regardless of the currently selected
    % airfoil, then the selection is restored.
    aoaSaved   = sim_params.AoA;
    shapeSaved = sim_params.shape;
    foilSaved  = sim_params.foil;
    nameSaved  = '';
    if isfield(sim_params, 'foilName'), nameSaved = sim_params.foilName; end
    restorer   = onCleanup(@() restoreParams(aoaSaved, shapeSaved, foilSaved, nameSaved));
    sim_params.shape    = 'airfoil';
    sim_params.foil     = airfoilLibrary('SG6043');
    if isfield(sim_params, 'foilName'), sim_params.foilName = 'SG6043'; end

    alphaList = alphaList(:).';
    CLsim = zeros(size(alphaList));
    CDsim = zeros(size(alphaList));

    fprintf('SG6043 AoA sweep (%d angles, %d steps, average last %d):\n', ...
            numel(alphaList), nSteps, nAvg);

    for ii = 1:numel(alphaList)
        sim_params.AoA = alphaList(ii);
        [ob, bodies] = buildObstacle(sim_params);
        chord = bodies(1).chord;

        p = zeros(s, s*ar); u = p; v = p;
        clAcc = 0; cdAcc = 0; cnt = 0;
        for k = 1:nSteps
            [u, v, p] = fluidStep(u, v, p, ob, X, Y, vis, jacobiIterations, Uin);
            if k > nSteps - nAvg
                [cl, cd] = computeAeroForces(p, u, v, ob, Uin, chord, 1, vis);
                clAcc = clAcc + cl; cdAcc = cdAcc + cd; cnt = cnt + 1;
            end
        end
        CLsim(ii) = clAcc / cnt;
        CDsim(ii) = cdAcc / cnt;
        fprintf('  AoA = %5.1f deg   CL = %8.4f   CD = %8.4f   (chord = %d cells)\n', ...
                alphaList(ii), CLsim(ii), CDsim(ii), round(chord));
    end

    ref = sg6043Reference();

    figure('Name', 'SG6043: simulation vs reference polar', 'NumberTitle', 'off');

    subplot(1, 2, 1); hold on; grid on;
    plot(ref.alpha, ref.cl, '-o', 'DisplayName', 'SG6043 ref (XFOIL Re=200k)');
    plot(alphaList, CLsim, '-s', 'LineWidth', 1.5, 'DisplayName', 'Simulation');
    xlabel('Angle of attack (deg)'); ylabel('C_L');
    title('Lift coefficient'); legend('Location', 'best');

    subplot(1, 2, 2); hold on; grid on;
    plot(ref.alpha, ref.cd, '-o', 'DisplayName', 'SG6043 ref (XFOIL Re=200k)');
    plot(alphaList, CDsim, '-s', 'LineWidth', 1.5, 'DisplayName', 'Simulation');
    xlabel('Angle of attack (deg)'); ylabel('C_D');
    title('Drag coefficient'); legend('Location', 'best');

    sgtitle('Qualitative comparison (teaching-grade solver; not validated)');

    results = struct('alpha', alphaList(:), 'CL', CLsim(:), 'CD', CDsim(:), 'ref', ref);
end

% -------------------------------------------------------------------------
function restoreParams(aoa, shape, foil, name)
%restoreParams Restore the swept parameters and refresh the preview.
    global sim_params
    sim_params.AoA   = aoa;
    sim_params.shape = shape;
    sim_params.foil  = foil;
    if ~isempty(name), sim_params.foilName = name; end
    if exist('updateSimulationPreview', 'file')
        updateSimulationPreview();
    end
end
