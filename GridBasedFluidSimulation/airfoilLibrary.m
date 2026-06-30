function out = airfoilLibrary(name)
%airfoilLibrary Named airfoil coordinate sets for the simulation.
%   COORDS = airfoilLibrary(NAME) returns an N-by-2 matrix of (x, y) outline
%   coordinates for the named airfoil, normalised to a unit chord (x in [0, 1]).
%   The outline is a single closed loop in Selig order -- starting at the
%   trailing edge, running forward over the UPPER surface to the leading edge,
%   then back along the LOWER surface to the trailing edge -- which is the
%   ordering buildObstacle/makeFoil expects. (For strongly cambered NACA
%   sections the upper surface dips a fraction of a percent-chord ahead of x = 0
%   near the nose, so the leading edge is not exactly the minimum-x vertex; the
%   rasteriser fills the whole closed polygon and does not rely on that.)
%
%   NAMES = airfoilLibrary('list') returns the curated cellstr of selectable
%   airfoils (used to populate the GUI dropdown), so the menu and the geometry
%   share one source of truth.
%
%   Supported names:
%       'SG6043'    Selig/Giguere SG6043 low-Reynolds high-lift airfoil
%                   (UIUC tabulated coordinates; the original default).
%       'NACA####'  Any NACA 4-digit section, generated analytically from the
%                   MPXX code: M = max camber (% chord), P = camber position
%                   (tenths of chord), XX = thickness (% chord). E.g. 'NACA0012'
%                   (symmetric), 'NACA4412', 'NACA8412' (heavy camber, useful as
%                   an F1-style high-downforce element in tandem).
%
%   The 4-digit sections use the closed-trailing-edge thickness coefficient
%   (-0.1036) so the outline closes to a point, giving a watertight polygon for
%   the rasteriser.
%
%   References:
%     * NACA 4-digit thickness/camber equations: Abbott, I.H. & von Doenhoff,
%       A.E., "Theory of Wing Sections", Dover, 1959 (orig. Jacobs, Ward &
%       Pinkerton, NACA Report No. 460, 1933).
%     * SG6043 coordinates: UIUC Applied Aerodynamics Group / Selig airfoil
%       database, https://m-selig.ae.illinois.edu/ads/coord/sg6043.dat
%     (See also sg6043Reference.m for the published polar and its source.)

    if nargin < 1 || isempty(name)
        name = 'SG6043';
    end
    key = upper(strtrim(char(name)));

    % Curated menu (single source of truth for the GUI dropdown).
    list = {'SG6043', 'NACA0012', 'NACA2412', 'NACA4412', 'NACA6412', 'NACA8412'};
    if strcmp(key, 'LIST')
        out = list;
        return
    end

    if strcmp(key, 'SG6043')
        out = sg6043Coords();
        return
    end

    if strncmp(key, 'NACA', 4) && numel(key) == 8 && all(isstrprop(key(5:8), 'digit'))
        out = naca4(key(5:8));
        return
    end

    error('airfoilLibrary:unknownName', ...
          ['Unknown airfoil "%s". Use airfoilLibrary(''list'') for the menu, ' ...
           '''SG6043'', or a NACA 4-digit code such as ''NACA4412''.'], key);
end

% -------------------------------------------------------------------------
function c = naca4(digits)
%naca4 Generate NACA 4-digit coordinates (Selig order, unit chord, closed TE).
    m = str2double(digits(1))   / 100;   % max camber (fraction of chord)
    p = str2double(digits(2))   / 10;    % camber position (fraction of chord)
    t = str2double(digits(3:4)) / 100;   % max thickness (fraction of chord)

    N    = 120;                          % points per surface
    beta = linspace(0, pi, N);
    x    = (1 - cos(beta)) / 2;          % cosine spacing: clusters at LE and TE

    % Thickness half-distribution (closed trailing edge: last coeff -0.1036).
    yt = 5*t * (0.2969*sqrt(x) - 0.1260*x - 0.3516*x.^2 + 0.2843*x.^3 - 0.1036*x.^4);

    % Mean camber line and its slope (zero for a symmetric section).
    yc  = zeros(size(x));
    dyc = zeros(size(x));
    if m > 0 && p > 0
        f       = x < p;
        yc(f)   = m / p^2     * (2*p*x(f) - x(f).^2);
        dyc(f)  = 2*m / p^2   * (p - x(f));
        b       = ~f;
        yc(b)   = m / (1-p)^2 * ((1 - 2*p) + 2*p*x(b) - x(b).^2);
        dyc(b)  = 2*m / (1-p)^2 * (p - x(b));
    end
    th = atan(dyc);

    % Offset the thickness normal to the camber line to get the two surfaces.
    xu = x - yt.*sin(th);   yu = yc + yt.*cos(th);
    xl = x + yt.*sin(th);   yl = yc - yt.*cos(th);

    % Selig order: trailing edge -> (upper) -> leading edge -> (lower) -> TE.
    % Reverse the upper surface to start at the TE; drop the duplicate LE point
    % from the lower surface so the leading edge appears exactly once.
    Xu = flip(xu);   Yu = flip(yu);
    Xl = xl(2:end);  Yl = yl(2:end);
    c  = [Xu(:) Yu(:); Xl(:) Yl(:)];
end

% -------------------------------------------------------------------------
function c = sg6043Coords()
%sg6043Coords Tabulated SG6043 outline (UIUC coordinates, Selig order).
    c = [
        1.000000   .000000
         .998105   .000656
         .992735   .002712
         .984387   .006072
         .973434   .010465
         .960071   .015523
         .944288   .020916
         .925966   .026547
         .905161   .032475
         .882072   .038683
         .856884   .045099
         .829794   .051648
         .801008   .058240
         .770741   .064777
         .739215   .071138
         .706663   .077173
         .673195   .082684
         .638892   .087606
         .603962   .091903
         .568537   .095505
         .532761   .098415
         .496847   .100592
         .460955   .102010
         .425276   .102690
         .389995   .102599
         .355272   .101752
         .321306   .100174
         .288269   .097880
         .256330   .094905
         .225671   .091274
         .196447   .087021
         .168817   .082199
         .142926   .076839
         .118895   .070995
         .096866   .064730
         .076936   .058094
         .059198   .051170
         .043757   .043981
         .030622   .036590
         .019828   .029159
         .011416   .021706
         .005277   .014355
         .001496   .007410
         .000024   .000942
         .000588  -.004677
         .003930  -.008595
         .010772  -.011195
         .020868  -.013164
         .034086  -.014302
         .050504  -.014598
         .070145  -.014215
         .092915  -.013293
         .118637  -.011970
         .147117  -.010343
         .178147  -.008477
         .211498  -.006446
         .246927  -.004303
         .284172  -.002104
         .322960   .000114
         .363008   .002319
         .404014   .004498
         .445705   .006689
         .487849   .008933
         .530290   .011167
         .572862   .013270
         .615252   .015037
         .657041   .016351
         .697849   .017212
         .737347   .017604
         .775201   .017514
         .811085   .016945
         .844678   .015916
         .875671   .014467
         .903773   .012654
         .928712   .010558
         .950241   .008276
         .968141   .005908
         .982146   .003613
         .992088   .001700
         .998026   .000453
         .999999   .000000
    ];
end
