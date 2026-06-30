
% Define the geometry for the simulation and initialise simulation parameters.
% The airfoil coordinates live in airfoilLibrary (one source of truth, shared
% with the GUI dropdown); the default section is the SG6043.

% Global variable to store simulation parameters
global sim_params
sim_params.n = 1;              % Number of simulations or the current simulation count
sim_params.ar = 5;             % Aspect ratio of the simulation domain (width = s*ar)
sim_params.AoA = 0;            % Angle of attack (degrees)
sim_params.DispRight = 5;      % Displacement to the right for the foil (or object)
sim_params.DispUp = 30;        % Displacement upwards (vertical centre of a s=60 grid)
sim_params.s = 60;             % Grid height in cells (taller grid -> less blockage)
sim_params.ObstSize = 90;      % Chord/size of the obstacle in cells
sim_params.foilName = 'SG6043';                  % Selected airfoil (see airfoilLibrary)
sim_params.foil = airfoilLibrary(sim_params.foilName); % Outline coordinates (unit chord)
sim_params.vis = 0.03;         % Kinematic viscosity. Sets the Reynolds regime: low
                               % vis -> near-inviscid (massive trailing-edge
                               % separation, vortex shedding, ~zero lift); higher
                               % vis -> attached boundary layer, a Kutta-like
                               % trailing-edge condition, and physical lift. 0.03
                               % gives attached flow with a sane CL-vs-AoA slope.
                               % Stability cap for the explicit diffusion is 0.25.

% --- Added parameters -----------------------------------------------------
sim_params.Uin = 1;            % Inflow (freestream) velocity, grid cells/step
sim_params.shape = 'airfoil';  % Obstacle shape: 'airfoil' | 'tandem' | 'sphere'
sim_params.TandemGap = 14;     % Tandem: streamwise gap between fore/aft foils (cells;
                               % negative overlaps them into a slotted wing)
sim_params.TandemStagger = -16;% Tandem: vertical stagger of the aft foil (cells;
                               % negative puts the 2nd element below the main)
sim_params.TandemAoA2 = 6;     % Tandem: angle of attack of the aft foil (degrees)
sim_params.TandemScale2 = 0.6; % Tandem: aft chord as a fraction of the fore chord
                               % (smaller second element)
sim_params.displayMode = 'particles'; % 'particles'|'pressure'|'velocity'|'vorticity'
sim_params.ob = [];            % Logical obstacle mask (built by updateSimulationPreview)
sim_params.X = [];             % Cached coordinate grid (X)
sim_params.Y = [];             % Cached coordinate grid (Y)
sim_params.chord = 0;          % Reference chord length (cells) for CL/CD normalization
sim_params.bodies = [];        % Per-body struct array (mask/chord/name/outline)

% Global variable to store simulation results
global sim_results
sim_results.u = 0;  % Initialize velocity field in x-direction
sim_results.v = 0;  % Initialize velocity field in y-direction
sim_results.p = 0;  % Initialize pressure field
