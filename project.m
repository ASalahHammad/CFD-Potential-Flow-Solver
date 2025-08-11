clear
clc
close all

%% Problem Setup
Nmax = 2000; % No. of Iterations
ALPHA = 8*pi/180; % [rad]
chord = 1; % [m]
V_inf = 1; % [m/s]
u_inf = V_inf * cos(ALPHA);
v_inf = V_inf * sin(ALPHA);
x_min = -1*chord;
x_max = 2*chord;
y_min = -1*chord;
y_max = 1*chord;

%% Airfoil naca 23012
AIRFOIL = readmatrix('naca23012.csv');
X_geom = AIRFOIL(:,1) * chord;
Y_geom = AIRFOIL(:,2) * chord;
x_geom_upper = flip(X_geom(Y_geom>=0)).'; % 0...1
x_geom_lower = X_geom(Y_geom<=0).';
y_geom_upper = flip(Y_geom(Y_geom>=0)).';
y_geom_lower = Y_geom(Y_geom<=0).';

%% Close Trailing Edge
% % this should be done in this order, because you need the edges not equal to zero for the previous code to work
Y_geom(1) = 0;
Y_geom(end) = 0;
y_geom_lower(1) = 0;
y_geom_lower(end) = 0;
y_geom_upper(1) = 0;
y_geom_upper(end) = 0;

%% Discretization
% % The solution is very sensitive to the quality of mesh, values of dx and
% dy are very critical
dx = 0.02;
dx_airfoil = 0.04; % Refinement at the airfoil region
dy = 0.04;
x_left_vec = x_min:dx:0;
x_left_vec = x_left_vec(x_left_vec~=0);
% % the cosine distribution models the airfoil in a better way, but take care for the nodes very close to the start and end of airfoil, they might cause a big numerical error
theta = linspace(0, pi, int16(floor(chord/dx_airfoil+1)));
x_airfoil_vec = 0.5 * (1 - cos(theta)); % cosine distribution
% x_airfoil_vec = 0:dx_airfoil:1; % linear distribution
x_right_vec = chord:dx:x_max;
x_right_vec = x_right_vec(x_right_vec~=chord);
len_x_left = length(x_left_vec);
len_x_airfoil = length(x_airfoil_vec);
len_x_right = length(x_right_vec);
ind_x_start_airfoil = len_x_left + 1; % airfoil starts at x = x_mat(:, len_x_left+1) = 0
ind_x_end_airfoil = len_x_airfoil + len_x_left; % airfoil ends at x = x_mat(:, len_x_airfoil+len_x_left) = chord

y_lower_vec = y_min:dy:0;
y_upper_vec = 0:dy:y_max;

x_vec = [x_left_vec, x_airfoil_vec, x_right_vec];
Nx = length(x_vec);
Ny = length(y_lower_vec); % Ny is the number of nodes at the lower part only

%% Impose Airfoil Geometry
[x_mat, y_lower_mat] = meshgrid(x_vec, y_lower_vec);
[~, y_upper_mat] = meshgrid(x_vec, y_upper_vec);

y_lower_mat(end, ind_x_start_airfoil:ind_x_end_airfoil) = interp1(x_geom_lower, y_geom_lower, x_mat(end, ind_x_start_airfoil:ind_x_end_airfoil));
y_upper_mat(1, ind_x_start_airfoil:ind_x_end_airfoil) = interp1(x_geom_upper, y_geom_upper, x_mat(1, ind_x_start_airfoil:ind_x_end_airfoil));

%% Refine grid
dyc_dx_lead = 15.957 / 6 * 0.2025^2 * (3-0.2025); % derivative of camber line at leading edge
dyc_dx_trail = -15.957 / 6 * 0.2025^3; % derivative of camber line at trailing edge
len_slope_lead = ind_x_start_airfoil - 1;
len_slope_trail = Nx - ind_x_end_airfoil;
slope_lead = linspace(dyc_dx_lead,0,len_slope_lead);
slope_trail = linspace(dyc_dx_trail,0,len_slope_trail);
% % this should be done in a for loop, because each node value depends on the new value of the previous node
cnt = 0;
for i = ind_x_end_airfoil+1:Nx
  cnt = cnt + 1;
  y_lower_mat(end, i) = slope_trail(cnt)*(x_mat(end, i) - x_mat(end, i-1)) + y_lower_mat(end, i-1);
  y_upper_mat(1, i) = y_lower_mat(end, i);
end
cnt = 0;
for i = ind_x_start_airfoil-1:-1:1
    cnt = cnt + 1;
    y_lower_mat(end, i) = slope_lead(cnt)*(x_mat(end, i) - x_mat(end, i+1)) + y_lower_mat(end, i+1);
    y_upper_mat(1, i) = y_lower_mat(end, i);
end

%% Interpolate y values
growth_ratio = 1.02; % Growth Factor

if(growth_ratio==1) % Linear Spacing
    for j = 1:Nx
        y_lower_mat(:, j) = linspace(y_lower_mat(1, j), y_lower_mat(end, j), Ny);
        y_upper_mat(:, j) = linspace(y_upper_mat(1, j), y_upper_mat(end, j), Ny);
    end
else % use growth ratio
    warning("Problem with Growth Layers");
    for j=1:Nx
        % Step 1: Get the range of y-values
        y_range = y_lower_mat(1, j) - y_lower_mat(end, j);
        % Step 2: Generate non-uniform spacing using geometric progression
        s = zeros(Ny, 1);
        % Compute the first spacing (scale factor for geometric series)
        a = y_range / sum(growth_ratio.^(0:Ny-2)); % Normalize to span y_range
        for i = 2:Ny
            s(i) = s(i-1) + a * growth_ratio^(Ny-i);
        end
        % Step 3: Scale to the original y-range
        y_lower_mat(:,j) = y_lower_mat(end, j) + (1 - s / s(end)) * y_range;
    end
    % repeat for upper matrix
    for j=1:Nx
        y_range = y_upper_mat(end, j) - y_upper_mat(1, j);
        s = zeros(Ny, 1);
        a = y_range / sum(growth_ratio.^(0:Ny-2)); % Normalize to span y_range
        for i = 2:Ny
            s(i) = s(i-1) + a * growth_ratio^(i-2);
        end
        y_upper_mat(:,j) = y_upper_mat(1, j) + s * (y_range / s(end));
    end
end

%% Interpolating at half way
x_halved_vec = sort([x_vec, (x_vec(1:end-1)+x_vec(2:end))/2]);

x_halved_mat = nan(2*Ny-1, 2*Nx-1);
y_lower_halved_mat = nan(2*Ny-1, 2*Nx-1);
y_upper_halved_mat = nan(2*Ny-1, 2*Nx-1);

for j = 1:2*Ny-1
    x_halved_mat(j, :) = x_halved_vec;
end

for j = 1:2:2*Nx-1
    jj = (j+1)/2;
    y_lower_halved_mat(:, j) = sort([y_lower_mat(:, jj); (y_lower_mat(1:end-1, jj)+y_lower_mat(2:end, jj))/2]);
    y_upper_halved_mat(:, j) = sort([y_upper_mat(:, jj); (y_upper_mat(1:end-1, jj)+y_upper_mat(2:end, jj))/2]);
end
for j = 2:2:2*Nx-1
    y_lower_halved_mat(:, j) = (y_lower_halved_mat(:, j-1) + y_lower_halved_mat(:, j+1)) / 2;
    y_upper_halved_mat(:, j) = (y_upper_halved_mat(:, j-1) + y_upper_halved_mat(:, j+1)) / 2;
end

%% Plot Grid
fig_mesh = figure;
subplot(1,2,1); hold on;
pbaspect([1,1,1]);
plot(x_mat, y_upper_mat, 'k');
plot(x_mat, y_lower_mat, 'k');
plot(x_mat.', y_upper_mat.', 'k');
plot(x_mat.', y_lower_mat.', 'k');
xlim([x_min,x_max]); ylim([y_min,y_max]);
xlabel("$x$ $[m]$",'Interpreter','latex','FontSize',14); ylabel("$y$ $[m]$",'Interpreter','latex','FontSize',14);
title("Main Grid",'Interpreter','latex','FontSize',14);

subplot(1,2,2); hold on;
pbaspect([1,1,1]);
plot(x_halved_mat, y_lower_halved_mat, 'k');
plot(x_halved_mat, y_upper_halved_mat, 'k');
plot(x_halved_mat.', y_lower_halved_mat.', 'k');
plot(x_halved_mat.', y_upper_halved_mat.', 'k');
xlim([x_min,x_max]); ylim([y_min,y_max]);
xlabel("$x$ $[m]$",'Interpreter','latex','FontSize',14); ylabel("$y$ $[m]$",'Interpreter','latex','FontSize',14);
title("Secondary Grid",'Interpreter','latex','FontSize',14);

fprintf("No. of nodes = %i\n", Nx*Ny*2);

%% BCs & ICs
psi_lower_mat = nan(Ny,Nx);
psi_upper_mat = nan(Ny,Nx);

psi_lower_mat(1,1) = 0;

% BC of Lower Part
for j=2:Nx % Lower Freestream BC
    psi_lower_mat(1,j) = psi_lower_mat(1,j-1)-v_inf*(x_mat(1,j)-x_mat(1,j-1));
end
% IC of Lower Part
for i=2:Ny
        psi_lower_mat(i,:) = psi_lower_mat(i-1,:)+u_inf*(y_lower_mat(i,:)-y_lower_mat(i-1,:));
end

% BC of Upper Part
psi_upper_mat(1,1) = psi_lower_mat(end,1);
for i=2:Ny % Inlet BC
        psi_upper_mat(i,1) = psi_upper_mat(i-1,1)+u_inf*(y_upper_mat(i,1)-y_upper_mat(i-1,1));
end
for j=2:Nx % Upper Freestream BC
    psi_upper_mat(end,j) = psi_upper_mat(end,j-1)-v_inf*(x_mat(end,j)-x_mat(end,j-1));
end
% IC of Upper Part
for j=2:Nx
    for i=Ny-1:-1:1
        psi_upper_mat(i,j) = psi_upper_mat(i+1,j)+u_inf*(y_upper_mat(i,j)-y_upper_mat(i+1,j));
    end
end

%% Plot Initial Solution
y_mat = [y_lower_mat;y_upper_mat];
psi_mat = [psi_lower_mat;psi_upper_mat];

psi_fig = figure; subplot(1,2,1); hold on; grid on;
title("Stream Function $\psi$ Initial Solution Contours",'Interpreter','latex','FontSize',14);
xlabel("$x$ $[m]$",'Interpreter','latex','FontSize',14); ylabel("$y$ $[m]$",'Interpreter','latex','FontSize',14);
contourf([x_mat;x_mat],y_mat,psi_mat,50)
colorbar;

%% Mathematical Domain (Generalized Coordinates)
eta1_halved_vec = linspace(0, 1, 2*Nx-1); % half means at halved distances between eta1(j+1) and eta1(j)
eta2_lower_halved_vec = linspace(0, 0.5, 2*Ny-1);
eta2_upper_halved_vec = linspace(0.5, 1, 2*Ny-1);
[eta1_halved_mat, eta2_lower_halved_mat] = meshgrid(eta1_halved_vec, eta2_lower_halved_vec);
[~, eta2_upper_halved_mat] = meshgrid(eta1_halved_vec, eta2_upper_halved_vec);

eta1_vec = linspace(0, 1, Nx);
eta2_vec = linspace(0, 1, 2*Ny-1);
eta2_lower_vec = eta2_vec(1:Ny);
eta2_upper_vec = eta2_vec(Ny:2*Ny-1);

d_eta1 = 1/(Nx-1);
d_eta2 = 1/(Ny-1);
r_eta = d_eta1/d_eta2;

[eta1_mat, eta2_lower_mat] = meshgrid(eta1_vec, eta2_lower_vec);
[~, eta2_upper_mat] = meshgrid(eta1_vec, eta2_upper_vec);

%% Derivatives (Derivatives shouldn't be with respect to the x and y axes, because they are not modified)
[X_eta1_lower_halved, X_eta2_lower_halved] = gradient(x_halved_mat, eta1_halved_vec, eta2_lower_halved_vec);
[X_eta1_upper_halved, X_eta2_upper_halved] = gradient(x_halved_mat, eta1_halved_vec, eta2_upper_halved_vec);
[Y_eta1_lower_halved, Y_eta2_lower_halved] = gradient(y_lower_halved_mat, eta1_halved_vec, eta2_lower_halved_vec);
[Y_eta1_upper_halved, Y_eta2_upper_halved] = gradient(y_upper_halved_mat, eta1_halved_vec, eta2_upper_halved_vec);

%% jacobian
J_lower = X_eta1_lower_halved .* Y_eta2_lower_halved - X_eta2_lower_halved .* Y_eta1_lower_halved;
J_upper = X_eta1_upper_halved .* Y_eta2_upper_halved - X_eta2_upper_halved .* Y_eta1_upper_halved;

%% Metric Coefficients
C11_lower = (X_eta2_lower_halved.^2 + Y_eta2_lower_halved.^2) ./ J_lower;
C11_upper = (X_eta2_upper_halved.^2 + Y_eta2_upper_halved.^2) ./ J_upper;
C12_lower = -(X_eta1_lower_halved .* X_eta2_lower_halved + Y_eta1_lower_halved .* Y_eta2_lower_halved) ./ J_lower;
C12_upper = -(X_eta1_upper_halved .* X_eta2_upper_halved + Y_eta1_upper_halved .* Y_eta2_upper_halved) ./ J_upper;
C22_lower = (X_eta1_lower_halved.^2 + Y_eta1_lower_halved.^2) ./ J_lower;
C22_upper = (X_eta1_upper_halved.^2 + Y_eta1_upper_halved.^2) ./ J_upper;

%% Solve using PSOR
psi_lower_new_mat = psi_lower_mat;
psi_upper_new_mat = psi_upper_mat;
Error_vec = NaN(1, Nmax);
tic;
% I reversed my convention of i and j
for n=1:Nmax
    for i=2:Nx-1
        ii = 2*i-1;
        for j=2:Ny-1
            jj = 2*j-1;
            Sim = C11_lower(jj,ii-1)-r_eta^2/4*(C12_lower(jj+1,ii)-C12_lower(jj-1,ii));
            Sip = C11_lower(jj,ii+1)+r_eta^2/4*(C12_lower(jj+1,ii)-C12_lower(jj-1,ii));
            Sjm = r_eta^2*C22_lower(jj-1,ii)-r_eta/4*(C12_lower(jj,ii+1)-C12_lower(jj,ii-1));
            Sjp = r_eta^2*C22_lower(jj+1,ii)+r_eta/4*(C12_lower(jj,ii+1)-C12_lower(jj,ii-1));
            Sij = C11_lower(jj,ii+1)+C11_lower(jj,ii-1)+r_eta^2*(C22_lower(jj+1,ii)+C22_lower(jj-1,ii));
            Smm = r_eta/4*(C12_lower(jj,ii-1)+C12_lower(jj-1,ii));
            Smp = -r_eta/4*(C12_lower(jj,ii-1)+C12_lower(jj+1,ii));
            Spm = -r_eta/4*(C12_lower(jj,ii+1)+C12_lower(jj-1,ii));
            Spp = r_eta/4*(C12_lower(jj,ii+1)+C12_lower(jj+1,ii));

            psi_lower_new_mat(j,i) = 1/Sij*(Sim*psi_lower_mat(j,i-1)+Sip*psi_lower_mat(j,i+1)+Sjp*psi_lower_mat(j+1,i)+Sjm*psi_lower_mat(j-1,i)+Smm*psi_lower_mat(j-1,i-1)+Smp*psi_lower_mat(j+1,i-1)+Spm*psi_lower_mat(j-1,i+1)+Spp*psi_lower_mat(j+1,i+1));
        end


        if(~ismember(i, ind_x_start_airfoil:ind_x_end_airfoil)) % j=Ny (line at which airfoil exists)
            j = Ny;
            jj = 2*j-1;
            Sim = C11_lower(jj,ii-1)-r_eta^2/4*(C12_upper(2,ii)-C12_lower(jj-1,ii));
            Sip = C11_lower(jj,ii+1)+r_eta^2/4*(C12_lower(2,ii)-C12_lower(jj-1,ii));
            Sjm = r_eta^2*C22_lower(jj-1,ii)-r_eta/4*(C12_lower(jj,ii+1)-C12_lower(jj,ii-1));
            Sjp = r_eta^2*C22_upper(2,ii)+r_eta/4*(C12_lower(jj,ii+1)-C12_lower(jj,ii-1));
            Sij = C11_lower(jj,ii+1)+C11_lower(jj,ii-1)+r_eta^2*(C22_upper(2,ii)+C22_lower(jj-1,ii));
            Smm = r_eta/4*(C12_lower(jj,ii-1)+C12_lower(jj-1,ii));
            Smp = -r_eta/4*(C12_lower(jj,ii-1)+C12_upper(2,ii));
            Spm = -r_eta/4*(C12_lower(jj,ii+1)+C12_lower(jj-1,ii));
            Spp = r_eta/4*(C12_lower(jj,ii+1)+C12_upper(2,ii));
    
            psi_lower_new_mat(j,i) = 1/Sij*(Sim*psi_lower_mat(j,i-1)+Sip*psi_lower_mat(j,i+1)+Sjp*psi_upper_mat(2,i)+Sjm*psi_lower_mat(j-1,i)+Smm*psi_lower_mat(j-1,i-1)+Smp*psi_upper_mat(2,i-1)+Spm*psi_lower_mat(j-1,i+1)+Spp*psi_upper_mat(2,i+1));
        end
    end
    psi_lower_new_mat(j,ind_x_start_airfoil:ind_x_end_airfoil) = psi_lower_new_mat(j,ind_x_end_airfoil+1); % kutta condition

    psi_upper_new_mat(1,:) = psi_lower_new_mat(j,:); % j==end
    for i=2:Nx-1
        ii=2*i-1;
        for j=2:Ny-1
            jj = 2*j-1;
            Sim = C11_upper(jj,ii-1)-r_eta^2/4*(C12_upper(jj+1,ii)-C12_upper(jj-1,ii));
            Sip = C11_upper(jj,ii+1)+r_eta^2/4*(C12_upper(jj+1,ii)-C12_upper(jj-1,ii));
            Sjm = r_eta^2*C22_upper(jj-1,ii)-r_eta/4*(C12_upper(jj,ii+1)-C12_upper(jj,ii-1));
            Sjp = r_eta^2*C22_upper(jj+1,ii)+r_eta/4*(C12_upper(jj,ii+1)-C12_upper(jj,ii-1));
            Sij = C11_upper(jj,ii+1)+C11_upper(jj,ii-1)+r_eta^2*(C22_upper(jj+1,ii)+C22_upper(jj-1,ii));
            Smm = r_eta/4*(C12_upper(jj,ii-1)+C12_upper(jj-1,ii));
            Smp = -r_eta/4*(C12_upper(jj,ii-1)+C12_upper(jj+1,ii));
            Spm = -r_eta/4*(C12_upper(jj,ii+1)+C12_upper(jj-1,ii));
            Spp = r_eta/4*(C12_upper(jj,ii+1)+C12_upper(jj+1,ii));

            psi_upper_new_mat(j,i) = 1/Sij*(Sim*psi_upper_mat(j,i-1)+Sip*psi_upper_mat(j,i+1)+Sjp*psi_upper_mat(j+1,i)+Sjm*psi_upper_mat(j-1,i)+Smm*psi_upper_mat(j-1,i-1)+Smp*psi_upper_mat(j+1,i-1)+Spm*psi_upper_mat(j-1,i+1)+Spp*psi_upper_mat(j+1,i+1));
        end
    end
    Error_vec(n) = rmse([psi_lower_mat(:);psi_upper_mat(:)],[psi_lower_new_mat(:);psi_upper_new_mat(:)]);
    % fprintf(strcat("Iteration: ", num2str(n), ", Error: ", num2str(Error_vec(n)), "\n"));
    psi_lower_mat = psi_lower_new_mat;
    psi_upper_mat = psi_upper_new_mat;
end
toc;

%% Plot Results
psi_mat = [psi_lower_new_mat;psi_upper_new_mat];

figure; hold on; grid on;
title("Logarithmic Error Convergence",'Interpreter','latex','FontSize',14);
xlabel("Iterations",'Interpreter','latex','FontSize',14); ylabel("$log\left(error\right)$",'Interpreter','latex','FontSize',14);
semilogy(1:Nmax, log10(Error_vec));

figure(psi_fig); subplot(1,2,2); hold on; grid on;
    title("Stream Function $\psi$ Contours",'Interpreter','latex','FontSize',14);
xlabel("$x$ $[m]$",'Interpreter','latex','FontSize',14); ylabel("$y$ $[m]$",'Interpreter','latex','FontSize',14);
contourf([x_mat;x_mat],y_mat,psi_mat,50);
colorbar;

%% Velocities
[dPsi_eta1,dPsi_eta2] = gradient(psi_mat, eta1_vec, [eta2_lower_vec, eta2_upper_vec]);

% derivatives
eta2_mat = [eta2_lower_mat; eta2_upper_mat];
y_vec = [y_lower_vec, y_upper_vec];
[eta1_x, eta1_y] = gradient([eta1_mat;eta1_mat], x_vec, y_vec);
[eta2_x, eta2_y] = gradient(eta2_mat, x_vec, y_vec);

u = dPsi_eta1.*eta1_y + dPsi_eta2.*eta2_y;
v = -dPsi_eta1.*eta1_x - dPsi_eta2.*eta2_x;
V = sqrt(u.^2+v.^2);

figure; hold on; grid on;
title("Velocity Contours $[m.s^{-1}]$",'Interpreter','latex','FontSize',14);
xlabel("$x$ $[m]$",'Interpreter','latex','FontSize',14); ylabel("$y$ $[m]$",'Interpreter','latex','FontSize',14);
contourf([x_mat;x_mat],y_mat,V,20);
colorbar;

%% Pressure
cp_mat = 1-(V/V_inf).^2;
cp_airfoil_lower = cp_mat(Ny,ind_x_start_airfoil:ind_x_end_airfoil);
cp_airfoil_upper = cp_mat(Ny+1,ind_x_start_airfoil:ind_x_end_airfoil);

figure; hold on; grid on;
title("Pressure Coefficient Contours",'Interpreter','latex','FontSize',14);
xlabel("$x$ $[m]$",'Interpreter','latex','FontSize',14); ylabel("$y$ $[m]$",'Interpreter','latex','FontSize',14);
contourf([x_mat;x_mat],y_mat,cp_mat,20);
colorbar;

%% Aerodynamic Coefficients
x_airfoil = x_mat(end,ind_x_start_airfoil:ind_x_end_airfoil);
cn = trapz(x_airfoil,cp_airfoil_lower) - trapz(x_airfoil,cp_airfoil_upper);
cl = cn*cos(ALPHA);
cm = trapz(x_airfoil,cp_airfoil_upper.*(x_airfoil-0.25)) - trapz(x_airfoil,cp_airfoil_lower.*(x_airfoil-0.25));

cl_ref = 1.1001;
cm_ref = -0.0241;
fprintf("Cl = %f, Cm = %f\n",cl,cm);
fprintf("Reference Cl = %f, Reference Cm = %f\n",cl_ref,cm_ref);
fprintf("Error in Cl = %f%%, Error in Cm = %f%%\n",(cl_ref-cl)/cl_ref*100,(cm_ref-cm)/cm_ref*100);
