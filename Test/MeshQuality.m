function Q = MeshQuality(X, Y, show)
% MeshQuality  Basic quality check for one structured block of grid nodes.
%
%   Q = MeshQuality(X, Y)          prints a summary and plots two maps
%   Q = MeshQuality(X, Y, false)   summary only
%
%   X, Y : nr-by-nc node coordinates, from EllipticOGrid, EllipticCGrid or one block of
%          HGrid (call it once for Xu,Yu and once for Xl,Yl). Cell (i,j) has corners
%          (i,j), (i,j+1), (i+1,j+1), (i+1,j).
%
%   Metrics (each one a matrix with one value per cell, returned in Q):
%     area    cell area. Zero or negative means a folded cell, i.e. a broken grid.
%     aspect  longest side / shortest side. 1 is ideal; the solver tolerates large
%             values far from the aerofoil but not near it.
%     skew    how far the angle between the cell's two directions is from 90 degrees.
%             0 is square. Above about 45 the solution accuracy starts to suffer.
%     growth  size ratio of neighbouring cells, always >= 1. Keep it below about 1.3.

if nargin < 3, show = true; end
assert(isequal(size(X), size(Y)), 'X and Y must be the same size.');

% Corners of every cell, anticlockwise when the grid is anticlockwise
x1 = X(1:end-1,1:end-1);  x2 = X(1:end-1,2:end);  x3 = X(2:end,2:end);  x4 = X(2:end,1:end-1);
y1 = Y(1:end-1,1:end-1);  y2 = Y(1:end-1,2:end);  y3 = Y(2:end,2:end);  y4 = Y(2:end,1:end-1);

% Area from the diagonals. The sign only says which way the grid is numbered, so flip it
% to match the majority of cells: whatever is then <= 0 is genuinely folded.
A = 0.5*((x3 - x1).*(y4 - y2) - (x4 - x2).*(y3 - y1));
A = sign(median(A(:)))*A;

% Average edge vectors of the cell in each direction (j = along the row, i = along the column)
ejx = 0.5*((x2 - x1) + (x3 - x4));   ejy = 0.5*((y2 - y1) + (y3 - y4));
eix = 0.5*((x4 - x1) + (x3 - x2));   eiy = 0.5*((y4 - y1) + (y3 - y2));
lj  = hypot(ejx, ejy);               li  = hypot(eix, eiy);

aspect = max(lj, li) ./ min(lj, li);
skew   = abs(90 - acosd((ejx.*eix + ejy.*eiy) ./ (lj.*li)));
gj     = lj(:,2:end) ./ lj(:,1:end-1);                    % growth along j
gi     = li(2:end,:) ./ li(1:end-1,:);                    % growth along i
gj     = max(gj, 1./gj);   gi = max(gi, 1./gi);           % make it symmetric: always >= 1
growth = max(max(gj(:)), max(gi(:)));                     % worst case over the whole grid

Q = struct('area', A, 'aspect', aspect, 'skew', skew, 'growth', growth, 'folded', nnz(A <= 0));

fprintf('Mesh: %d x %d nodes, %d cells\n', size(X,1), size(X,2), numel(A));
fprintf('  Folded cells          : %d\n', Q.folded);
fprintf('  Cell area             : min %.2e   max %.2e\n', min(A(:)), max(A(:)));
fprintf('  Aspect ratio          : mean %6.1f   95%% %6.1f   max %6.1f\n', mean(aspect(:)), pct(aspect, 95), max(aspect(:)));
fprintf('  Skewness [deg]        : mean %6.1f   95%% %6.1f   max %6.1f\n', mean(skew(:)),   pct(skew, 95),   max(skew(:)));
fprintf('  Neighbour growth ratio: max %.2f\n', growth);

if show
    figure('Name', 'Mesh quality');
    subplot(1,2,1);  cellmap(X, Y, skew,         'Skewness [deg]');
    subplot(1,2,2);  cellmap(X, Y, log10(aspect), 'log_{10}(aspect ratio)');
end
end


function cellmap(X, Y, C, name)
% Colour each cell by its value. pcolor drops the last row and column, hence the padding.
C = [C, nan(size(C,1),1); nan(1,size(C,2)+1)];
pcolor(X, Y, C);  shading flat;  axis equal tight;  colorbar;  title(name);
end


function p = pct(v, q)
% q-th percentile without needing the Statistics Toolbox
v = sort(v(:));
p = v(max(1, ceil(q/100*numel(v))));
end
