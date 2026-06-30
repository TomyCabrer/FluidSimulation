function lap = computeLaplacian(f)
%computeLaplacian Discrete Laplacian of a scalar field (5-point stencil).
%   LAP = computeLaplacian(F) returns the central finite-difference Laplacian
%   of matrix F on a uniform grid with spacing dx = 1. The one-cell border is
%   left at zero (Dirichlet boundary), so only interior points are updated.
%   Used to apply viscous diffusion.
%
%   Renamed from "laplacian" to avoid shadowing the PDE/Symbolic Toolbox
%   builtin of the same name.
%
%   Stencil:
%     lap(i,j) = f(i+1,j) + f(i-1,j) + f(i,j+1) + f(i,j-1) - 4*f(i,j)

    lap = zeros(size(f));
    lap(2:end-1, 2:end-1) = f(3:end,   2:end-1) + f(1:end-2, 2:end-1) + ...
                            f(2:end-1, 3:end)   + f(2:end-1, 1:end-2) - ...
                            4 * f(2:end-1, 2:end-1);
end
