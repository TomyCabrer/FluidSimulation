% Imperial College London Student License
% Copyright (c) Bartolome Cabrer Falomir
% See the LICENSE file at the repository root for the full terms.
%
% Entry point for the grid-based fluid simulation. Run this script in MATLAB:
% it adds the GUI folder to the path, initialises the foil geometry and
% default parameters, and opens the control panel. Adjust the parameters
% there and press "Start Simulation"; close the simulation figure to stop.
%
% Results are stored in the global sim_results (fields u, v, p) once the
% simulation figure is closed.

clear

% Make the solver and GUI helper functions available regardless of the current
% folder (the root holds Geometry/airfoilLibrary/buildObstacle; GUI holds the
% control-panel callbacks).
thisDir = fileparts(mfilename('fullpath'));
if ~isempty(thisDir)
    addpath(thisDir);
    addpath(fullfile(thisDir, 'GUI'));
end

Geometry   % Initialise foil geometry and default simulation parameters
createUI   % Build the control GUI and obstacle preview
