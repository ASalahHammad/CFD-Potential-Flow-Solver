clear
close all
clc

%% Read Aerofoil Data
foil = readtable("naca23012.dat");
x = foil.x;
y = foil.y;
y(x==1) = 0;
yu = flip(y(1:find(x==0)));
xu = flip(x(1:find(x==0)));
yl = y(find(x==0):end);
xl = x(find(x==0):end);

f1 = figure;
plot(x, y, 'k', LineWidth=2);
xlabel('X (m)');
ylabel('Y (m)');
title('Aerofoil NACA 23012');
grid on;
pbaspect([max(x) max(y-flip(y)) 1]);
 
%% Problem Definition
C = 1; % Chord Length (m)
Vinf = 1; % (m/s)
ALPHA = 8; % (deg)
uinf = Vinf*cosd(ALPHA);
vinf = Vinf*sind(ALPHA);

%% Mesh Generation
dx = 0.1;
dy = 0.1;
xmin = -1*C;
xmax = 2*C;
ymin = -1*C;
ymax = 1*C;

[Xu, Yu, Xl, Yl] = HGrid(xl, yl, xu, yu, xmax, ymax, xmin, ymin, dx, dy, 1.2);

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
grid on;

%% Coordinate Transformation
eta1 = linspace(0,1,size(X,2));
eta2 = linspace(0,1,size(X,1));



