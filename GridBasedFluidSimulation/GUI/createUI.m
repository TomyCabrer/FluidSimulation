function createUI()
%createUI Build the simulation control GUI.
%   Creates a control panel with sliders (angle of attack, vertical/horizontal
%   displacement, inflow velocity, viscosity) and dropdowns (airfoil, shape,
%   obstacle size, grid size, aspect ratio), plus tandem-wing controls (with a
%   negative-Gap slot for multi-element wings) and two buttons:
%   one to start the simulation and one to run an angle-of-attack sweep and
%   compare the lift/drag coefficients to published SG6043 data. A live obstacle
%   preview is shown in figure 2.
%
%   Every control routes through the single callback updateSimParams(value,
%   param), which updates sim_params and redraws the preview. (Routing every
%   control through one callback avoids the earlier duplicate-Callback bug,
%   where MATLAB silently kept only the last of two callbacks on a control.)

    close all;

    guiFig = figure('Name', 'Simulation Parameters', 'NumberTitle', 'off', ...
                    'Position', [300, 130, 390, 700], 'MenuBar', 'none', ...
                    'ToolBar', 'none', 'Resize', 'off', 'Color', [0.94 0.94 0.94]);

    % --- Flow / placement sliders -------------------------------------------
    flowPanel = uipanel('Parent', guiFig, 'Title', 'Flow & placement', ...
                        'FontSize', 12, 'Position', [0.04, 0.605, 0.92, 0.36], ...
                        'BackgroundColor', [0.94 0.94 0.94]);

    addSlider(flowPanel, 'AoA (deg)',    175, -45,  45,    0, 'AoA',       true);
    addSlider(flowPanel, 'Disp Up',      140,   0,  60,   30, 'DispUp',    true);
    addSlider(flowPanel, 'Disp Right',   105,   1,  30,    5, 'DispRight', true);
    addSlider(flowPanel, 'Inflow Uin',    70, 0.2,   3,    1, 'Uin',       false);
    addSlider(flowPanel, 'Viscosity',     25, 0.002, 0.2, 0.03, 'vis',     false, '%.3f');

    % --- Geometry dropdowns --------------------------------------------------
    geomPanel = uipanel('Parent', guiFig, 'Title', 'Geometry', 'FontSize', 12, ...
                        'Position', [0.04, 0.34, 0.92, 0.25], ...
                        'BackgroundColor', [0.94 0.94 0.94]);

    addChoiceDropdown(geomPanel, 'Airfoil',       130, airfoilLibrary('list'), 1, 'foilName');
    addChoiceDropdown(geomPanel, 'Shape',         100, {'airfoil','tandem','sphere'}, 1, 'shape');
    addDropdown(geomPanel,       'Obstacle Size',  70, {'50','70','90','110','130','150'}, 3, 'ObstSize');
    addDropdown(geomPanel,       'Grid Size',      40, {'40','50','60','80','100'},     3, 's');
    addDropdown(geomPanel,       'Aspect Ratio',   10, {'3','4','5','6','7'},           3, 'ar');

    % --- Tandem-wing controls (used when Shape = tandem) --------------------
    % A NEGATIVE Gap overlaps the two elements streamwise to form a slotted
    % multi-element (F1-style) wing; combine with Stagger, Aft AoA and a smaller
    % Aft Size for a main element plus a secondary element below/behind it.
    tandemPanel = uipanel('Parent', guiFig, 'Title', 'Tandem wing (Shape = tandem)', ...
                          'FontSize', 12, 'Position', [0.04, 0.10, 0.92, 0.215], ...
                          'BackgroundColor', [0.94 0.94 0.94]);

    addSlider(tandemPanel, 'Gap',       96, -60, 120,  14, 'TandemGap',     true);
    addSlider(tandemPanel, 'Stagger',   66, -25,  25, -16, 'TandemStagger', true);
    addSlider(tandemPanel, 'Aft AoA',   36, -20,  20,   6, 'TandemAoA2',    true);
    addSlider(tandemPanel, 'Aft Size',   6, 0.3, 1.0, 0.6, 'TandemScale2',  false, '%.2f');

    % --- Buttons -------------------------------------------------------------
    uicontrol('Parent', guiFig, 'Style', 'pushbutton', 'Position', [30, 18, 150, 34], ...
              'String', 'Start Simulation', 'FontSize', 11, ...
              'Callback', @(~, ~) Main_fun());
    uicontrol('Parent', guiFig, 'Style', 'pushbutton', 'Position', [210, 18, 150, 34], ...
              'String', 'Aero: C_L/C_D vs SG6043', 'FontSize', 10, ...
              'Callback', @(~, ~) compareToAirfoilData());

    % Initialise the obstacle preview (figure 2).
    updateSimulationPreview();
end

% -------------------------------------------------------------------------
function addSlider(parent, label, y, lo, hi, val, param, isInt, fmtStr)
%addSlider Create a labelled slider wired to updateSimParams(value, param).
%   ISINT (default true) rounds the value readout to an integer; set false for
%   continuous parameters. FMTSTR optionally overrides the printf format of the
%   readout for continuous parameters (default '%.2f', e.g. '%.3f' for viscosity).
    if nargin < 8 || isempty(isInt),  isInt  = true;   end
    if nargin < 9 || isempty(fmtStr), fmtStr = '%.2f'; end
    if isInt
        fmt = @(x) num2str(round(x));
    else
        fmt = @(x) num2str(x, fmtStr);
    end

    uicontrol('Parent', parent, 'Style', 'text', 'Position', [10, y, 100, 20], ...
              'String', label, 'HorizontalAlignment', 'left');
    hSlider = uicontrol('Parent', parent, 'Style', 'slider', 'Position', [115, y, 150, 20], ...
                        'Min', lo, 'Max', hi, 'Value', val);
    hValue  = uicontrol('Parent', parent, 'Style', 'text', 'Position', [272, y, 48, 20], ...
                        'String', fmt(val), 'HorizontalAlignment', 'left');
    addlistener(hSlider, 'ContinuousValueChange', @(src, ~) updateSimParams(src.Value, param));
    addlistener(hSlider, 'ContinuousValueChange', @(src, ~) set(hValue, 'String', fmt(src.Value)));
end

% -------------------------------------------------------------------------
function addDropdown(parent, label, y, options, defaultIdx, param)
%addDropdown Create a labelled popup menu wired to updateSimParams(value, param).
%   The callback parses the selected string to a number so the actual size /
%   grid / aspect value is stored (not the 1-based menu index).
    uicontrol('Parent', parent, 'Style', 'text', 'Position', [10, y, 100, 20], ...
              'String', label, 'HorizontalAlignment', 'left');
    uicontrol('Parent', parent, 'Style', 'popupmenu', 'Position', [115, y, 150, 22], ...
              'String', options, 'Value', defaultIdx, ...
              'Callback', @(src, ~) updateSimParams(str2double(src.String{src.Value}), param));
end

% -------------------------------------------------------------------------
function addChoiceDropdown(parent, label, y, options, defaultIdx, param)
%addChoiceDropdown Labelled popup whose STRING value is passed to updateSimParams.
%   Used for text-valued parameters (e.g. the obstacle shape) where the menu
%   entry itself is the value, not a number.
    uicontrol('Parent', parent, 'Style', 'text', 'Position', [10, y, 100, 20], ...
              'String', label, 'HorizontalAlignment', 'left');
    uicontrol('Parent', parent, 'Style', 'popupmenu', 'Position', [115, y, 150, 22], ...
              'String', options, 'Value', defaultIdx, ...
              'Callback', @(src, ~) updateSimParams(src.String{src.Value}, param));
end
