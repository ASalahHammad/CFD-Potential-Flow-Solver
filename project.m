clear
close all
clc

%% Problem Definition
C = 1.5; % Chord Length (m)
Vinf = 10; % (m/s)
ALPHA = 8; % (deg)
uinf = Vinf*cosd(ALPHA);
vinf = Vinf*sind(ALPHA);

%% Read Aerofoil Data
foil = readtable("naca23012.dat");
x = foil.x.'*C;
y = foil.y.'*C;
y(x==C) = 0;

f1 = figure;
plot(x, y, 'k', LineWidth=2);
xlabel('X (m)');
ylabel('Y (m)');
title('Aerofoil NACA 23012');
grid on;
pbaspect([max(x) max(y-flip(y)) 1]);

%% Mesh Generation
dx = 0.05;
dy = 0.05;
xmin = -4*C;
xmax = 6*C;
ymin = -3*C;
ymax = 3*C;

[Xu, Yu, Xl, Yl, i_surface, j_surface] = HGrid(x, y, xmax, ymax, xmin, ymin, dx, dy, 1.05);

X = [Xu; Xl];
Y = [Yu; Yl];

f2 = figure;
plot(Xu, Yu, 'k');
hold on;
plot(Xu.', Yu.', 'k');
plot(Xl, Yl, 'k');
plot(Xl.', Yl.', 'k');
axis equal
xlabel('X (m)');
ylabel('Y (m)');
title('Mesh');
pbaspect([xmax-xmin ymax-ymin 1]);

%% Boundary Conditions
psi = zeros(size(X));
% psi(1,1) = 0;
psi(2:end,1) = psi(1,1) + uinf*(Y(2:end,1)-Y(1,1));
psi(1,2:end) = psi(1,1) - vinf*(X(1,2:end)-X(1,1));
psi(2:end,end) = psi(1,end) + uinf*(Y(2:end,end)-Y(1,end));
psi(end,2:end) = psi(end,1) - vinf*(X(end,2:end)-X(end,1));

%% Initial Guess
psi(2:end-1,2:end-1) = interp2(X([1,end],:), Y([1,end],:), psi([1,end],:), X(2:end-1,2:end-1), Y(2:end-1,2:end-1));
psi(i_surface,j_surface) = psi(i_surface(1),j_surface(1));

f4 = figure;
contourf(X, Y, psi, 100);
hold on;
plot(x, y, 'k', LineWidth=2);
title("Streamlines Initial Guess", "Interpreter", "latex");
xlabel('x (m)', 'Interpreter', 'latex');
ylabel('y (m)', 'Interpreter', 'latex');
colorbar;

%% Solver
N = 30000; % No. of iterations
w = 1.5;
tic;
[psi, RMS] = PSOR(psi, X, Y, i_surface, j_surface, N, w);
toc;
f5 = figure;
plot(log10(RMS), LineWidth=2);
xlabel("Iterations");
ylabel("Logarithmic Root Mean Squared Error");
title("Residuals");
grid on;

f6 = figure;
contourf(X, Y, psi, 100);
hold on;
plot(x, y, 'k', LineWidth=2);
title("Streamlines Final Solution", "Interpreter", "latex");
xlabel('x (m)', 'Interpreter', 'latex');
ylabel('y (m)', 'Interpreter', 'latex');
colorbar;

%% Mathematical Domain (Generalised Curvilinear Coordinates)
eta1 = linspace(0,1,size(X,2));
eta2 = linspace(0,1,size(X,1));
[ETA1, ETA2] = meshgrid(eta1, eta2);

beta = (eta1(2)-eta1(1)) / (eta2(2)-eta2(1));
[X_ETA1, X_ETA2] = centralGrad(X, eta1, eta2);
[Y_ETA1, Y_ETA2] = centralGrad(Y, eta1, eta2);
J = X_ETA1.*Y_ETA2 - X_ETA2.*Y_ETA1; % Jacobian Matrix
C11 =  (X_ETA2.*X_ETA2 + Y_ETA2.*Y_ETA2) ./ J;
C12 = -(X_ETA1.*X_ETA2 + Y_ETA1.*Y_ETA2) ./ J;
C22 =  (X_ETA1.*X_ETA1 + Y_ETA1.*Y_ETA1) ./ J;

%% Velocity & Pressure
nu = size(Xu,1);
blocks = {1:nu, nu+1:size(X,1)};   % upper block, lower block
u = zeros(size(X));
v = zeros(size(X));

h1 = eta1(2) - eta1(1);      % assumes uniform spacing in eta1
h2 = eta2(2) - eta2(1);      % and in eta2

for k = 1:2
    r = blocks{k};
    [X_ETA1, X_ETA2]       = centralGrad(X(r,:),   h1, h2);
    [Y_ETA1, Y_ETA2]       = centralGrad(Y(r,:),   h1, h2);
    [dpsi_eta1, dpsi_eta2] = centralGrad(psi(r,:), h1, h2);

    J = X_ETA1.*Y_ETA2 - X_ETA2.*Y_ETA1;
    ETA1_X =  Y_ETA2./J;
    ETA1_Y = -X_ETA2./J;
    ETA2_X = -Y_ETA1./J;
    ETA2_Y =  X_ETA1./J;

    u(r,:) =  dpsi_eta1.*ETA1_Y + dpsi_eta2.*ETA2_Y;
    v(r,:) = -dpsi_eta1.*ETA1_X - dpsi_eta2.*ETA2_X;
end

V = sqrt(u.^2 + v.^2);
cp = 1 - (V/Vinf).^2;

f7 = figure;
contourf(X, Y, V/Vinf, 80);
hold on;
fill(x, y, 'k', LineWidth=2);
title("Relative Velocity $V/V_\infty$", "Interpreter", "latex");
colorbar;

f8 = figure;
quiver(X, Y, u, v);
hold on;
fill(x, y, 'k', LineWidth=2);
title("Velocity Vector Field", "Interpreter", "latex");

f9 = figure;
contourf(X, Y, cp, 100);
hold on;
fill(x, y, 'k', LineWidth=2);
title("Coefficient of Pressure Contours", "Interpreter", "latex");
colorbar;

%% Aerodynamic Coefficients
cn = 1/C*(trapz(X(i_surface(2),j_surface),cp(i_surface(2),j_surface)) - trapz(X(i_surface(1),j_surface),cp(i_surface(1),j_surface)));
cl = cn*cosd(ALPHA);
cm = 1/C*(trapz(X(i_surface(1),j_surface),cp(i_surface(1),j_surface).*(X(i_surface(1),j_surface)/C-0.25)) - trapz(X(i_surface(2),j_surface),cp(i_surface(2),j_surface).*(X(i_surface(2),j_surface)/C-0.25)));

% Reference values
cl_xfoil = 1.10;   cm_xfoil = -0.0241;
cl_exp   = 0.98;   cm_exp   = -0.33;
cl_ansys = NaN;    cm_ansys = NaN;      % fill in when available

% Percentage error of x against reference r
pcterr = @(x, r) 100 * abs(x - r) / abs(r);

fprintf('Computed:   Cl = %.4f   Cm = %.4f\n\n', cl, cm);
fprintf('XFOIL:      Cl = %.4f (%.1f%% error)   Cm = %.4f (%.1f%% error)\n', ...
    cl_xfoil, pcterr(cl, cl_xfoil), cm_xfoil, pcterr(cm, cm_xfoil));
fprintf('ANSYS:      Cl = %.4f (%.1f%% error)   Cm = %.4f (%.1f%% error)\n', ...
    cl_ansys, pcterr(cl, cl_ansys), cm_ansys, pcterr(cm, cm_ansys));
fprintf('Experiment: Cl = %.4f (%.1f%% error)   Cm = %.4f (%.1f%% error)\n', ...
    cl_exp, pcterr(cl, cl_exp), cm_exp, pcterr(cm, cm_exp));
