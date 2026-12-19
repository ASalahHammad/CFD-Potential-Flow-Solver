function [X, Y, i_surface, j_surface] = EllipticCGrid(afoil_x, afoil_y, R, L, na, nw, nr, r, omega, tol, maxit)
% EllipticCGrid  Elliptic C-grid around an aerofoil (algebraic start, PSOR smoothing)
%
%   [X, Y, i_surface, j_surface] = EllipticCGrid(afoil_x, afoil_y, R, L, na, nw, nr)
%   [X, Y, i_surface, j_surface] = EllipticCGrid(..., r, omega, tol, maxit)
%
%   afoil_x, afoil_y : aerofoil coordinates in Selig order, as for HGrid
%   R                : radius of the outer semicircle, centred on the trailing edge (aerofoil units)
%   L                : length of the wake, from the trailing edge to the exit plane
%   na               : points on the aerofoil surface. Must be ODD (leading edge on a grid line).
%                      The trailing edge is counted twice, once at each end.
%   nw               : points on each wake branch, trailing edge excluded
%   nr               : points from the outer boundary down to the aerofoil / wake line
%   r                : growth ratio of the wall-normal spacing on the two exit planes
%                      (1 = equal spacing). Keep it small: a large r squeezes the rows
%                      towards the wake line at the exit and skews the cells there.   (default 1.03)
%   omega            : PSOR relaxation factor, 1 < omega < 2                    (default 1.8)
%   tol              : stop when no point moves more than this in one sweep     (default 1e-6)
%   maxit            : maximum number of sweeps                                 (default 5000)
%
%   X, Y are nr-by-nc with nc = na + 2*nw, laid out like HGrid: row 1 is the far field,
%   row nr is the aerofoil surface and the wake line. Columns run anticlockwise:
%   upper wake (coming in), trailing edge, upper surface, leading edge, lower surface,
%   trailing edge, lower wake (going out).
%   i_surface = nr and j_surface = nw+1 : nw+na, so the surface is X(i_surface, j_surface).
%
%   Wake line: the two branches are one physical line, so its points are solved like any
%   interior point, with the cells on the other side of the line as neighbours. Column j
%   of the upper branch and column nc+1-j of the lower branch are therefore identical.
%
%   Quick look:  [X,Y] = EllipticCGrid(x, y, 5, 5, 101, 40, 41);  plot(X, Y, 'b', X', Y', 'b'); axis equal

arguments
    afoil_x (1,:) double
    afoil_y (1,:) double
    R       (1,1) double {mustBePositive}
    L       (1,1) double {mustBePositive}
    na      (1,1) double {mustBeInteger, mustBePositive}
    nw      (1,1) double {mustBeInteger, mustBePositive}
    nr      (1,1) double {mustBeInteger, mustBePositive}
    r       (1,1) double {mustBePositive} = 1.03
    omega   (1,1) double = 1.8
    tol     (1,1) double = 1e-6
    maxit   (1,1) double = 5000
end

assert(mod(na,2) == 1, 'na must be odd, so that the leading edge sits on a grid line.');
nc = na + 2*nw;

%% 1. Boundaries: wall row (aerofoil + wake line) and outer row
[xa, ya] = resample_surface(afoil_x, afoil_y, na);       % starts and ends at the TE
xte = xa(1);  yte = ya(1);

phi = pi/2 + pi*(0:na-1)/(na-1);                          % semicircle: top -> nose -> bottom

% Wake stations: the first step equals the spacing on the semicircle, so the outer boundary
% has no jump where the semicircle ends. The steps then grow by a constant ratio q, chosen
% so that nw steps add up to L. The same stations are used on the wake line (start-up
% guess only) and along the outer boundary.
d0 = pi*R/(na-1);
assert(L > 2*d0, 'L is too short for this R and na: the wake must be longer than two outer cells.');
q  = fzero(@(q) d0*sum(q.^(0:nw-1)) - L, [0.5 3]);
xw = xte + d0*cumsum(q.^(0:nw-1));

xwall = [fliplr(xw), xa,                         xw];
ywall = [yte*ones(1,nw), ya,                     yte*ones(1,nw)];
xout  = [fliplr(xw), xte + R*cos(phi),           xw];
yout  = [(yte + R)*ones(1,nw), yte + R*sin(phi), (yte - R)*ones(1,nw)];

%% 2. Algebraic grid: straight lines from the wall row to the outer row, stretched by r
s = fliplr(stretch(nr-1, r)).';                           % 1 on the outer row, 0 on the wall row
X = zeros(nr+1, nc);                                      % one extra (ghost) row below the wall row
Y = zeros(nr+1, nc);
X(1:nr,:) = s*xout + (1 - s)*xwall;
Y(1:nr,:) = s*yout + (1 - s)*ywall;

%% 3. Elliptic smoothing by PSOR (same scheme as EllipticOGrid, see the comments there)
% Rows i are eta (towards the wall), columns j are xi (along the C), unit spacing.
% Fixed: row 1, columns 1 and nc (exit planes), and the aerofoil part of row nr.
% Free: everything else, including the upper wake line (row nr, columns 2..nw).
for it = 1:maxit
    % Ghost row: the cell row on the far side of the wake line. The point below column j
    % of the upper branch is the first point above column nc+1-j of the lower branch.
    X(nr+1, 1:nw+1) = X(nr-1, nc:-1:nc-nw);
    Y(nr+1, 1:nw+1) = Y(nr-1, nc:-1:nc-nw);

    err = 0;
    for i = 2:nr
        if i < nr
            jlist = 2:nc-1;
        else
            jlist = 2:nw;                                 % wall row: only the wake line is free
        end
        for j = jlist
            jm = j - 1;   jp = j + 1;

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

            if i == nr                                    % the lower branch is the same line
                X(nr, nc+1-j) = X(nr, j);
                Y(nr, nc+1-j) = Y(nr, j);
            end
        end
    end
    if err < tol, break; end
end

X = X(1:nr,:);                                            % drop the ghost row
Y = Y(1:nr,:);

if err < tol
    fprintf('EllipticCGrid: converged in %d sweeps (largest move %.2e)\n', it, err);
else
    warning('EllipticCGrid:noConvergence', 'Not converged after %d sweeps (largest move %.2e).', maxit, err);
end

%% 4. Sanity check: the Jacobian must keep one sign everywhere, otherwise grid lines cross
J = 0.25*( (X(2:end-1,3:end) - X(2:end-1,1:end-2)).*(Y(3:end,2:end-1) - Y(1:end-2,2:end-1)) ...
         - (X(3:end,2:end-1) - X(1:end-2,2:end-1)).*(Y(2:end-1,3:end) - Y(2:end-1,1:end-2)) );
if min(J(:)) <= 0
    warning('EllipticCGrid:folded', 'Grid has folded cells (Jacobian <= 0). Try fewer rows, a smaller R or a smaller omega.');
end

i_surface = nr;
j_surface = nw+1 : nw+na;

end


function g = stretch(n, r)
% n+1 values from 0 to 1 with geometric growth ratio r between neighbouring spacings
if abs(r - 1) < 1e-12
    g = (0:n)/n;
else
    g = (r.^(0:n) - 1)/(r^n - 1);
end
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
