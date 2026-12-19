function [Xu, Yu, Xl, Yl, i_surface, j_surface] = HGrid(afoil_x, afoil_y, xmax, ymax, xmin, ymin, dx, dy, r)
% Aerofoil Meshing
arguments
    afoil_x (1,:) double
    afoil_y (1,:) double
    xmax (1,1) double
    ymax (1,1) double
    xmin (1,1) double
    ymin (1,1) double
    dx (1,1) double 
    dy (1,1) double
    r (1,1) double
end

C = max(afoil_x);
afoil_yu = flip(afoil_y(1:find(afoil_x==0)));
afoil_xu = flip(afoil_x(1:find(afoil_x==0)));
afoil_yl = afoil_y(find(afoil_x==0):end);
afoil_xl = afoil_x(find(afoil_x==0):end);

n = ceil(C/(dx/2))-1; % points per surface (I use half dx for mesh around aerofoil)
theta = linspace(0, pi, n);
afoilX = 1/2*C*(1-cos(theta));
afoil_yu = interp1(afoil_xu,  afoil_yu,  afoilX, 'spline');
afoil_yl = interp1(afoil_xl, afoil_yl, afoilX, 'spline');

xu = [xmin:dx:0-dx, afoilX, C+dx:dx:xmax];
xl = [xmin:dx:0-dx, afoilX, C+dx:dx:xmax];
yu = ymax:-dy:0;
yl = 0:-dy:ymin;

% Final Mesh
[Xu, Yu] = meshgrid(xu, yu);
[Xl, Yl] = meshgrid(xl, yl);

Yu(end, xu<=C & xu>=0) = afoil_yu;
Yl(1, xl<=C & xl>=0) = afoil_yl;

% Aerofoil Surface Indices
j_surface = find(Xu(end,:)==min(afoil_x)):find(Xu(end,:)==max(afoil_x));
i_surface = size(Yu,1);
i_surface = [i_surface, i_surface+1];
% Yu = flip(Yu,1); % This is crucial, to start with the freestream field in the first rows, and end with the surface of the aerofoil

% Refine grid
dyc_dx_lead = 15.957 / 6 * 0.2025^2 * (3-0.2025); % derivative of camber line at leading edge (hardcoded)
dyc_dx_trail = -15.957 / 6 * 0.2025^3; % derivative of camber line at trailing edge (hardcoded)
len_slope_lead = j_surface(1) - 1;
len_slope_trail = size(Xu,2) - j_surface(end);
slope_lead = linspace(dyc_dx_lead,0,len_slope_lead);
slope_trail = linspace(dyc_dx_trail,0,len_slope_trail);
% this should be done in a for loop, because each node value depends on the new value of the previous node
cnt = 0;
for j = j_surface(end)+1:size(Xu,2)
    cnt = cnt + 1;
    Yu(end,j) = slope_trail(cnt)*(Xu(end,j) - Xu(end,j-1)) + Yu(end,j-1);
    Yl(1,j) = slope_trail(cnt)*(Xl(1,j) - Xl(1,j-1)) + Yl(1,j-1);
end
cnt = 0;
for j = j_surface(1)-1:-1:1
    cnt = cnt + 1;
    Yu(end,j) = slope_lead(cnt)*(Xu(end,j) - Xu(end,j+1)) + Yu(end,j+1);
    Yl(1,j) = slope_lead(cnt)*(Xl(1,j) - Xl(1,j+1)) + Yl(1,j+1);
end

% Expansion Layers
eta_u = (r.^(0:length(yu)-1)' - 1) / (r^(length(yu)-1) - 1);
for j=1:length(xu)
    Yu(:, j) = eta_u*ymax + (1-eta_u)*Yu(end,j);
end
eta_l = (r.^(0:length(yl)-1)' - 1) / (r^(length(yl)-1) - 1);
for j=1:length(xu)
    Yl(:, j) = eta_l*ymin + (1-eta_l)*Yl(1,j);
end

Yu = flip(Yu,1);

end
