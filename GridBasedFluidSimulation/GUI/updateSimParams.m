function updateSimParams(value, param)
%updateSimParams Update one simulation parameter and refresh the preview.
%   updateSimParams(VALUE, PARAM) writes VALUE into the field of the global
%   sim_params selected by PARAM, then redraws the obstacle preview.
%
%   Text parameters ('shape', 'displayMode', 'foilName') take a string VALUE;
%   setting 'foilName' also reloads sim_params.foil from airfoilLibrary. Numeric
%   parameters take a finite scalar; integer parameters (AoA, displacements,
%   tandem gap/stagger/AoA2) are rounded. Unknown names, non-finite numbers and
%   wrong-typed values are ignored with a warning.

    global sim_params

    textParams = {'shape', 'displayMode', 'foilName'};
    if any(strcmp(param, textParams))
        if ~(ischar(value) || isstring(value))
            warning('updateSimParams:badValue', ...
                    'Ignoring non-text value for parameter "%s".', param);
            return
        end
        sim_params.(param) = char(value);
        % Switching the airfoil reloads its outline coordinates from the library.
        if strcmp(param, 'foilName')
            sim_params.foil = airfoilLibrary(sim_params.foilName);
        end
        updateSimulationPreview();
        return
    end

    if ~isscalar(value) || ~isnumeric(value) || ~isfinite(value)
        warning('updateSimParams:badValue', ...
                'Ignoring non-finite value for parameter "%s".', param);
        return
    end

    switch param
        case 'AoA'
            sim_params.AoA = round(value);
        case 'DispUp'
            sim_params.DispUp = round(value);
        case 'DispRight'
            sim_params.DispRight = round(value);
        case 'Uin'
            sim_params.Uin = value;
        case 'vis'
            % Explicit viscous diffusion is stable only for vis <= 0.25
            % (dx = dt = 1); clamp to a safe band and keep it positive.
            sim_params.vis = min(max(value, 1e-4), 0.24);
        case 's'
            sim_params.s = round(value);        % grid dimension -> must be integer
        case 'ar'
            sim_params.ar = round(value);       % grid dimension -> must be integer
        case 'ObstSize'
            sim_params.ObstSize = round(value); % drives linspace point count
        case 'TandemGap'
            sim_params.TandemGap = round(value);
        case 'TandemStagger'
            sim_params.TandemStagger = round(value);
        case 'TandemAoA2'
            sim_params.TandemAoA2 = round(value);
        case 'TandemScale2'
            sim_params.TandemScale2 = min(max(value, 0.2), 1);   % aft chord fraction
        otherwise
            warning('updateSimParams:unknownParam', ...
                    'Unknown parameter "%s"; ignored.', param);
            return
    end

    % Refresh the preview with the updated parameters.
    updateSimulationPreview();
end
