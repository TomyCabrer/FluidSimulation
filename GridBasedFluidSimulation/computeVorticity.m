function w = computeVorticity(u, v)
%computeVorticity Out-of-plane vorticity of a 2-D velocity field.
%   W = computeVorticity(U, V) returns omega = dv/dx - du/dy using MATLAB's
%   gradient (central differences, dx = dy = 1). For fields laid out
%   [row = Y, col = X], gradient's first output is the column (X) derivative
%   and its second is the row (Y) derivative, so no transpose is needed and W
%   has the same layout as U and V (drops straight into an imagesc CData).

    [dvdx, ~]   = gradient(v);   % d v / d x  (along columns = X)
    [~,   dudy] = gradient(u);   % d u / d y  (along rows    = Y)
    w = dvdx - dudy;
end
