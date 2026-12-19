function [X, Y, i_surface, j_surface] = EllipticOGrid(afoil_x, afoil_y, R, nc, nr, omega, tol, maxit)
% EllipticOGrid  Elliptic O-grid around an aerofoil (algebraic start, PSOR smoothing)
%
%   [X, Y, i_surface, j_surface] = EllipticOGrid(afoil_x, afoil_y, R, nc, nr)
%   [X, Y, i_surface, j_surface] = EllipticOGrid(afoil_x, afoil_y, R, nc, nr, omega, tol, maxit)
%
%   afoil_x, afoil_y : aerofoil coordinates in Selig order, as for HGrid (upper surface
%                      from the trailing edge to the leading edge, then the lower surface
%                      back to the trailing edge)
%   R                : radius of the outer circle, centred at mid-chord (aerofoil units)
%   nc               : points around the aerofoil. Must be ODD so that the leading edge
%                      falls on a grid line. Column nc is a copy of column 1 (the cut).
%   nr               : points from the outer circle to the aerofoil surface
%   omega            : PSOR relaxation factor, 1 < omega < 2   (default 1.8)
%   tol              : stop when no point moves more than this in one sweep (default 1e-6)
%   maxit            : maximum number of sweeps (default 5000)
%
%   X, Y are nr-by-nc, laid out like HGrid: row 1 is the far field, row nr is the
%   aerofoil surface. Columns run anticlockwise: trailing edge, upper surface, leading
%   edge, lower surface, trailing edge.
%   i_surface = nr and j_surface = 1:nc, so the surface is X(i_surface, j_surface).
%
%   Quick look:  [X,Y] = EllipticOGrid(x, y, 5, 121, 41);  plot(X, Y, 'b', X', Y', 'b'); axis equal

arguments
    afoil_x (1,:) double
    afoil_y (1,:) double
    R       (1,1) double {mustBePositive}
    nc      (1,1) double {mustBeInteger, mustBePositive}
    nr      (1,1) double {mustBeInteger, mustBePositive}
    omega   (1,1) double = 1.8
    tol     (1,1) double = 1e-6
    maxit   (1,1) double = 5000
end

assert(mod(nc,2) == 1, 'nc must be odd, so that the leading edge sits on a grid line.');

%% 1. Boundaries: aerofoil (row nr) and outer circle (row 1)
[xa, ya] = resample_surface(afoil_x, afoil_y, nc);       % 1-by-nc, starts and ends at the TE

xm  = 0.5*(min(afoil_x) + max(afoil_x));                  % circle centre: mid-chord
phi = 2*pi*(0:nc-1)/(nc-1);                               % equal angles, anticlockwise from the TE side
xo  = xm + R*cos(phi);
yo  = R*sin(phi);
xo(nc) = xo(1);  yo(nc) = yo(1);                          % close the circle exactly

%% 2. Algebraic grid: straight lines between the aerofoil and the circle, equally spaced
s = linspace(1, 0, nr).';                                 % 1 on the circle, 0 on the aerofoil
X = s*xo + (1 - s)*xa;
Y = s*yo + (1 - s)*ya;

%% 3. Elliptic smoothing by PSOR
% Index space: columns j are xi (around the aerofoil), rows i are eta (towards the wall).
% Both have unit spacing, so the lecture's Delta-eta factors drop out. Solving
%     a x_xixi - 2b x_xieta + c x_etaeta = 0     (same for y)
% for the centre point gives a weighted average of its eight neighbours.
for it = 1:maxit
    err = 0;
    for i = 2:nr-1                                        % rows 1 and nr are fixed boundaries
        for j = 1:nc-1
            jm = j - 1;
            if j == 1, jm = nc - 1; end                   % periodic cut: left of column 1 is column nc-1
            jp = j + 1;                                   % column nc always holds the latest column 1

            x_xi  = 0.5*(X(i,jp)   - X(i,jm));    y_xi  = 0.5*(Y(i,jp)   - Y(i,jm));
            x_eta = 0.5*(X(i+1,j)  - X(i-1,j));   y_eta = 0.5*(Y(i+1,j)  - Y(i-1,j));
            a = x_eta^2 + y_eta^2;
            b = x_xi*x_eta + y_xi*y_eta;
            c = x_xi^2 + y_xi^2;

            xt = ( a*(X(i,jp) + X(i,jm)) + c*(X(i+1,j) + X(i-1,j)) ...
                 - 0.5*b*(X(i+1,jp) - X(i+1,jm) - X(i-1,jp) + X(i-1,jm)) ) / (2*(a + c));
            yt = ( a*(Y(i,jp) + Y(i,jm)) + c*(Y(i+1,j) + Y(i-1,j)) ...
                 - 0.5*b*(Y(i+1,jp) - Y(i+1,jm) - Y(i-1,jp) + Y(i-1,jm)) ) / (2*(a + c));

            dx = omega*(xt - X(i,j));
            dy = omega*(yt - Y(i,j));
            X(i,j) = X(i,j) + dx;
            Y(i,j) = Y(i,j) + dy;
            err = max(err, max(abs(dx), abs(dy)));

            if j == 1                                     % keep the duplicate column in step
                X(i,nc) = X(i,1);
                Y(i,nc) = Y(i,1);
            end
        end
    end
    if err < tol, break; end
end

if err < tol
    fprintf('EllipticOGrid: converged in %d sweeps (largest move %.2e)\n', it, err);
else
    warning('EllipticOGrid:noConvergence', 'Not converged after %d sweeps (largest move %.2e).', maxit, err);
end

%% 4. Sanity check: the Jacobian must keep one sign everywhere, otherwise grid lines cross
J = 0.25*( (X(2:end-1,3:end) - X(2:end-1,1:end-2)).*(Y(3:end,2:end-1) - Y(1:end-2,2:end-1)) ...
         - (X(3:end,2:end-1) - X(1:end-2,2:end-1)).*(Y(2:end-1,3:end) - Y(2:end-1,1:end-2)) );
if min(J(:)) <= 0
    warning('EllipticOGrid:folded', 'Grid has folded cells (Jacobian <= 0). Try fewer rows, a smaller R or a smaller omega.');
end

i_surface = nr;
j_surface = 1:nc;

end


function [xs, ys] = resample_surface(x, y, n)
% Resample the aerofoil to n points, clustered at the leading and trailing edges.
x = x(:).';  y = y(:).';

% Anticlockwise order (upper surface first), judged from the signed area (shoelace formula)
if sum(x.*circshift(y,-1) - circshift(x,-1).*y) < 0
    x = fliplr(x);  y = fliplr(y);
end

% One trailing-edge point: if the TE is open, close it at the midpoint
xte = 0.5*(x(1) + x(end));   yte = 0.5*(y(1) + y(end));
x([1 end]) = xte;            y([1 end]) = yte;

% Drop repeated points, then measure arc length from the TE round the aerofoil
keep = [true, hypot(diff(x), diff(y)) > 1e-10];
x = x(keep);  y = y(keep);
s = [0, cumsum(hypot(diff(x), diff(y)))];
[~, ile] = min(x);                                        % leading edge = most forward point

% Cosine spacing on each half: fine at the TE and at the LE
nh = (n - 1)/2;
f  = 0.5*(1 - cos(pi*(0:nh)/nh));                         % runs 0 -> 1
sq = [s(ile)*f, s(ile) + (s(end) - s(ile))*f(2:end)];

xs = interp1(s, x, sq, 'pchip');
ys = interp1(s, y, sq, 'pchip');
xs(end) = xs(1);  ys(end) = ys(1);                           % close the loop exactly (interp1 leaves a ~1e-16 gap)
end
