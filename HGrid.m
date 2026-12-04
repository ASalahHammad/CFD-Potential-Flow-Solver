function [Xu, Yu, Xl, Yl] = HGrid(afoil_xl, afoil_yl, afoil_xu, afoil_yu, xmax, ymax, xmin, ymin, dx, dy, r)
% Aerofoil Meshing
arguments
    afoil_xl (:,1) double
    afoil_yl (:,1) double
    afoil_xu (:,1) double
    afoil_yu (:,1) double
    xmax (1,1) double
    ymax (1,1) double
    xmin (1,1) double
    ymin (1,1) double
    dx (1,1) double 
    dy (1,1) double
    r (1,1) double
end

xu = [xmin:dx:0-dx, afoil_xu.', 1+dx:dx:xmax];
xl = [xmin:dx:0-dx, afoil_xl.', 1+dx:dx:xmax];
yu = 0:dy:ymax;
yl = 0:-dy:ymin;

% Final Mesh
[Xu, Yu] = meshgrid(xu, yu);
[Xl, Yl] = meshgrid(xl, yl);

Yu(1, xu<=1 & xu>=0) = afoil_yu;
Yl(1, xl<=1 & xl>=0) = afoil_yl;

% Expansion Layers
eta_u = (r.^(0:length(yu)-1)' - 1) / (r^(length(yu)-1) - 1);
eta_l = (r.^(0:length(yl)-1)' - 1) / (r^(length(yl)-1) - 1);
for j=1:length(xu)
    Yu(:, j) = eta_u*ymax + (1-eta_u)*Yu(1, j);
    Yl(:, j) = eta_l*ymin + (1-eta_l)*Yl(1, j);
end

end