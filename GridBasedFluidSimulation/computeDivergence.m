function div = computeDivergence(u, v)
%computeDivergence Divergence of a 2-D vector field (u, v).
%   DIV = computeDivergence(U, V) returns du/dx + dv/dy using MATLAB's
%   gradient (central differences with dx = dy = 1).
%
%   Renamed from "divergence" to avoid shadowing the MATLAB builtin of the
%   same name.

    [dux, ~]  = gradient(u);   % du/dx
    [~,  dvy] = gradient(v);   % dv/dy
    div = dux + dvy;
end
