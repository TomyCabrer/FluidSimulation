function [ob, bodies] = buildObstacle(sp)
%buildObstacle Rasterise the obstacle mask(s) for the current shape.
%   [OB, BODIES] = buildObstacle(SP) builds the union logical obstacle mask OB
%   (size SP.s x SP.s*SP.ar) for the obstacle described by SP.shape, together
%   with a struct array BODIES holding one entry per solid body. Each body has:
%       .mask    logical mask of that body (same size as OB)
%       .chord   reference length in grid cells for CL/CD normalisation
%       .name    label ('foil' | 'fore' | 'aft' | 'sphere')
%       .outline polyline(s) for the preview: fields X_top,Y_top,X_bot,Y_bot
%
%   SP.shape is one of:
%       'airfoil' - single foil (the section selected via sp.foil) at
%                   (DispRight, DispUp), angle AoA.
%       'tandem'  - fore + aft foils. The aft foil sits one chord plus TandemGap
%                   downstream, offset vertically by TandemStagger and at angle
%                   TandemAoA2, with a chord TandemScale2 times the fore chord
%                   (a smaller second element). TandemGap may be NEGATIVE, sliding
%                   the aft element forward to OVERLAP the fore one and form a
%                   slotted multi-element wing (an F1-style main plane + flap).
%                   The fore chord is auto-reduced so both fit the domain width (a
%                   warning is issued).
%       'sphere'  - filled disk (2-D cylinder). Radius is derived from ObstSize
%                   and clamped to the grid; the disk is placed downstream of
%                   DispRight so it clears the inflow columns.
%
%   The solver uses OB only as a Dirichlet no-flow mask, so overlapping bodies
%   merge harmlessly (logical OR is idempotent).

    s  = sp.s;
    ar = sp.ar;
    W  = s * ar;
    ob = false(s, W);
    bodies = emptyBody();

    [Xg, Yg] = meshgrid(1:W, 1:s);

    switch lower(sp.shape)
        case 'airfoil'
            b = makeFoil(sp.foil, sp.AoA, sp.ObstSize, sp.DispRight, sp.DispUp, s, ar, 'foil');
            ob = ob | b.mask;
            bodies(end+1) = b;

        case 'tandem'
            % Auto-scale the per-foil chord so fore + gap + aft fit the width.
            % The gap may be NEGATIVE: a negative gap slides the aft element
            % forward so it OVERLAPS the fore element streamwise, which -- paired
            % with a vertical stagger and a higher aft angle -- builds a slotted
            % multi-element wing (e.g. an F1 front/rear wing main plane + flap).
            % The aft element can also be SMALLER: its chord is TandemScale2 (a
            % fraction in [0.2, 1]) times the fore chord, for a main element plus
            % a smaller secondary element. The masks merge by logical OR, so
            % overlap is harmless.
            gap   = round(sp.TandemGap);
            scale = 0.6;
            if isfield(sp, 'TandemScale2')
                scale = min(max(sp.TandemScale2, 0.2), 1);
            end
            Nfit  = floor((W - sp.DispRight - gap - 4) / (1 + scale));
            N     = max(8, min(sp.ObstSize, Nfit));
            aftN  = max(6, round(N * scale));
            if N < sp.ObstSize
                warning('buildObstacle:tandemFit', ...
                    ['Tandem foils downscaled to chord %d cells to fit the ' ...
                     'domain (ObstSize=%d will not fit; raise aspect ratio / ' ...
                     'grid size or lower the gap).'], N, sp.ObstSize);
            end
            % Aft-element leading-edge column, clamped on-grid to [2, W-aftN]: a
            % deeply negative gap would push it off the LEFT edge, a large
            % positive gap (on a small domain) off the RIGHT edge -- either way
            % the aft mask would otherwise rasterise empty. The fore foil's own
            % position is unaffected.
            aftX  = min(max(2, sp.DispRight + N + gap), W - aftN);
            bFore = makeFoil(sp.foil, sp.AoA,        N,    sp.DispRight, ...
                             sp.DispUp, s, ar, 'fore');
            bAft  = makeFoil(sp.foil, sp.TandemAoA2, aftN, aftX, ...
                             sp.DispUp + sp.TandemStagger, s, ar, 'aft');
            ob = ob | bFore.mask | bAft.mask;
            bodies(end+1) = bFore;
            bodies(end+1) = bAft;

        case 'sphere'
            % Radius from ObstSize, clamped so the disk fits the grid height,
            % and centred downstream of the inflow columns.
            r  = max(2, min(round(sp.ObstSize / 4), floor(0.40 * s)));
            cx = min(max(sp.DispRight + r, r + 1), W - r);
            cy = min(max(sp.DispUp,        r + 1), s - r);
            mask = (Xg - cx).^2 + (Yg - cy).^2 <= r^2;
            cols = find(any(mask, 1));
            if isempty(cols)
                chord = 2 * r;
            else
                chord = cols(end) - cols(1) + 1;   % rasterised diameter
            end
            th = linspace(0, 2*pi, 120);
            outline = struct('X_top', cx + r*cos(th), 'Y_top', cy + r*sin(th), ...
                             'X_bot', [], 'Y_bot', []);
            b = struct('mask', mask, 'chord', chord, 'name', 'sphere', ...
                       'outline', outline);
            ob = ob | mask;
            bodies(end+1) = b;

        otherwise
            error('buildObstacle:unknownShape', ...
                  'Unknown shape "%s" (expected airfoil | tandem | sphere).', sp.shape);
    end
end

% -------------------------------------------------------------------------
function b = makeFoil(foil0, AoA, N, dispR, dispU, s, ar, name)
%makeFoil Rasterise one foil outline into a logical mask by polygon fill.
%   Rotate the foil outline about the leading edge by AoA, scale by N, displace,
%   then fill the cells inside the closed outline with inpolygon. A per-column
%   vertical close (fill between the topmost and bottommost inside cell) makes
%   the body solid and connected with no holes. Returns the mask, the chord
%   length N (cells) for CL/CD normalisation, and the rotated outline polylines
%   for plotting.
%
%   This replaces an earlier per-column interp1(...,'pchip','extrap') sampler.
%   After rotation the per-surface x-coordinates are no longer monotonic and the
%   integer sample columns fall outside the data hull, so the pchip
%   extrapolation overshot wildly at certain angles (notably AoA = 6 deg, where
%   it threw a spurious vertical streak from row ~20 up to row 58 and split the
%   mask into two pieces). inpolygon needs no extrapolation and no monotonic
%   surface, so it is robust at every angle.

    fx = foil0(:,1);
    fy = foil0(:,2);

    % Rigid rotation about the leading edge (~origin) by the angle of attack.
    % Positive AoA is nose-up: the leading edge rises and the trailing edge
    % drops (a proper rotation matrix R(-AoA), not a small-angle shear).
    rx =  fx .* cosd(AoA) + fy .* sind(AoA);
    ry = -fx .* sind(AoA) + fy .* cosd(AoA);

    % Scale to obstacle size and apply the displacement -> outline in grid cells.
    px = rx .* N + dispR;
    py = ry .* N + dispU;

    % Reference chord for CL/CD normalisation = the true chord length N (the
    % foil spans x in [0,1] before scaling). Rigid rotation preserves length, so
    % this is AoA-independent -- unlike the streamwise PROJECTED extent
    % (~ N*cosd(AoA)) used before, which spuriously inflated CL with AoA.
    chord = N;

    % Polygon fill: cells whose centre lies inside the closed (rotated) outline.
    W = s * ar;
    [Xg, Yg] = meshgrid(1:W, 1:s);
    mask = inpolygon(Xg, Yg, px, py);

    % Rasterise the closed boundary too, so sub-cell-thin regions (the trailing
    % edge) always leave a one-cell trace. Without this, inpolygon finds no
    % interior cell in a thin column and the mask pinches into disconnected
    % pieces. Each edge is stepped at <=1 cell spacing (Bresenham-style).
    bx = [px; px(1)];   by = [py; py(1)];
    for k = 1:numel(bx)-1
        n  = max(1, ceil(max(abs(bx(k+1)-bx(k)), abs(by(k+1)-by(k)))));
        xs = round(linspace(bx(k), bx(k+1), n+1));
        ys = round(linspace(by(k), by(k+1), n+1));
        ok = xs >= 1 & xs <= W & ys >= 1 & ys <= s;
        mask(sub2ind([s W], ys(ok), xs(ok))) = true;
    end

    % Per-column vertical close: fill between the first and last inside cell so
    % the body is solid and connected (no pinched-off trailing edge, no holes).
    cols = find(any(mask, 1));
    for col = cols
        rows = find(mask(:, col));
        mask(rows(1):rows(end), col) = true;
    end

    % Keep only the largest 4-connected component, so a stray boundary pixel
    % shaken loose by rounding can never leave a detached fleck of "solid" in
    % the flow. Guarantees a single solid body at every angle.
    mask = keepLargestComponent(mask);

    % Closed rotated outline for the preview, clamped into the grid so plotting
    % never runs off the axes. Drawn as one closed polyline (X_bot left empty),
    % so the preview does not depend on locating a leading-edge split vertex --
    % which is NOT the strict minimum-x point for strongly cambered sections
    % (the upper surface dips slightly ahead of x = 0 near the nose).
    Xo = min(max([px; px(1)].', 1), W);
    Yo = min(max([py; py(1)].', 1), s);

    % Warn (rather than silently render nothing) when the body lands off-grid:
    % an empty mask means the placement/size pushed the foil out of the domain,
    % which would otherwise show up only as a phantom "C_L = 0.00" body.
    if nnz(mask) == 0
        warning('buildObstacle:emptyMask', ...
                ['The "%s" element is off-grid: its mask is empty. Check ' ...
                 'DispUp/DispRight, Obstacle Size and (tandem) Gap.'], name);
    end

    b = struct('mask', mask, 'chord', max(chord, 1), 'name', name, ...
               'outline', struct('X_top', Xo, 'Y_top', Yo, ...
                                 'X_bot', [], 'Y_bot', []));
end

% -------------------------------------------------------------------------
function m = keepLargestComponent(m)
%keepLargestComponent Reduce a logical mask to its largest 4-connected blob.
%   Grassfire flood fill (no Image Processing Toolbox dependency). Called once
%   per body build, so the per-seed growth loop is cheap.
    if nnz(m) == 0, return; end
    [s, W] = size(m);
    seen = false(s, W);
    best = false(s, W);  bestN = 0;
    for seed = find(m).'
        if seen(seed), continue; end
        comp = false(s, W);  comp(seed) = true;  seen(seed) = true;
        frontier = comp;
        while any(frontier(:))
            grow = ( [frontier(2:end, :); false(1, W)]  | ...   % from below
                     [false(1, W); frontier(1:end-1, :)] | ...  % from above
                     [frontier(:, 2:end), false(s, 1)]  | ...   % from the right
                     [false(s, 1), frontier(:, 1:end-1)] ) & m & ~comp;
            comp     = comp | grow;
            seen     = seen | grow;
            frontier = grow;
        end
        n = nnz(comp);
        if n > bestN, bestN = n;  best = comp; end
    end
    m = best;
end

% -------------------------------------------------------------------------
function b = emptyBody()
%emptyBody Return a 0x0 struct array with the body fields (for growth).
    b = struct('mask', {}, 'chord', {}, 'name', {}, 'outline', {});
end
