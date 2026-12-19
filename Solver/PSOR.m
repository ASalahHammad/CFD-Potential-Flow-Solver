function [psi, RMSE] = PSOR(psi, X, Y, i_surface, j_surface, N, w)

%% Mesh with Intermediate Points
Xu = X(1:i_surface(1),:);
Yu = Y(1:i_surface(1),:);
Xl = X(i_surface(2):end,:);
Yl = Y(i_surface(2):end,:);

[nr, nc] = size(Xu);
[xq, yq] = meshgrid(1:0.5:nc, 1:0.5:nr);
Xuh = interp2(Xu, xq, yq, 'linear');
Yuh = interp2(Yu, xq, yq, 'linear');
[nr, nc] = size(Xl);
[xq, yq] = meshgrid(1:0.5:nc, 1:0.5:nr);
Xlh = interp2(Xl, xq, yq, 'linear');
Ylh = interp2(Yl, xq, yq, 'linear');

Xh = [Xuh; Xlh];
Yh = [Yuh; Ylh];

% This takes time to render; comment it out if not necessary:
% f3 = figure;
% plot(Xuh, Yuh, 'k');
% hold on;
% plot(Xuh.', Yuh.', 'k');
% plot(Xlh, Ylh, 'k');
% plot(Xlh.', Ylh.', 'k');
% axis equal
% xlabel('X (m)');
% ylabel('Y (m)');
% title('Mesh');

eta1h = linspace(0,1,size(Xh,2)); % columns = eta1 (x-like)
h1 = eta1h(2)-eta1h(1);
eta2h = linspace(0,1,size(Xh,1)); % rows    = eta2 (y-like)
h2 = eta2h(2)-eta2h(1);
[X_ETA1h, X_ETA2h] = centralGrad(Xh, h1, h2);
[Y_ETA1h, Y_ETA2h] = centralGrad(Yh, h1, h2);
Jh = X_ETA1h.*Y_ETA2h - X_ETA2h.*Y_ETA1h; % Jacobian Matrix
C11h =  (X_ETA2h.*X_ETA2h + Y_ETA2h.*Y_ETA2h) ./ Jh;
C12h = -(X_ETA1h.*X_ETA2h + Y_ETA1h.*Y_ETA2h) ./ Jh;
C22h =  (X_ETA1h.*X_ETA1h + Y_ETA1h.*Y_ETA1h) ./ Jh;
beta = h1 / h2;

%% Stencil Coefficients
[Sim,Sip,Sjm,Sjp,Sij,Smm,Smp,Spm,Spp] = deal(nan(size(X)));
for i=2:size(X,1)-1
    if i <= size(Xu,1)
        ii = 2*i-1;
    else
        ii = 2*i-2;
    end
    for j=2:size(Y,2)-1
        jj = 2*j-1;
        if(i==i_surface(1))
            % column neighbors (j-1, j+1): eta1 direction -> C11
            Sjm(i,j) = C11h(ii,jj-1)-beta^2/4*(C12h(ii+2,jj)-C12h(ii-1,jj));
            Sjp(i,j) = C11h(ii,jj+1)+beta^2/4*(C12h(ii+2,jj)-C12h(ii-1,jj));
            % row neighbors (i-1, i+1): eta2 direction -> C22
            Sim(i,j) = beta^2*C22h(ii-1,jj)-beta/4*(C12h(ii,jj+1)-C12h(ii,jj-1));
            Sip(i,j) = beta^2*C22h(ii+2,jj)+beta/4*(C12h(ii,jj+1)-C12h(ii,jj-1));
            % corner coefficients
            Smm(i,j) = beta/4*(C12h(ii-1,jj)+C12h(ii,jj-1));
            Smp(i,j) = -beta/4*(C12h(ii-1,jj)+C12h(ii,jj+1));
            Spm(i,j) = -beta/4*(C12h(ii+2,jj)+C12h(ii,jj-1));
            Spp(i,j) = beta/4*(C12h(ii+2,jj)+C12h(ii,jj+1));
            % center coefficient
            Sij(i,j) = C11h(ii,jj+1)+C11h(ii,jj-1)+beta^2*(C22h(ii+2,jj)+C22h(ii-1,jj));
        elseif(i==i_surface(2))
            Sim(i,j) = Sim(i_surface(1),j);
            Sip(i,j) = Sip(i_surface(1),j);
            Sjm(i,j) = Sjm(i_surface(1),j);
            Sjp(i,j) = Sjp(i_surface(1),j);
            Smm(i,j) = Smm(i_surface(1),j);
            Smp(i,j) = Smp(i_surface(1),j);
            Spm(i,j) = Spm(i_surface(1),j);
            Spp(i,j) = Spp(i_surface(1),j);
            Sij(i,j) = Sij(i_surface(1),j);
        else
            % column neighbors (j-1, j+1): eta1 direction -> C11
            Sjm(i,j) = C11h(ii,jj-1)-beta^2/4*(C12h(ii+1,jj)-C12h(ii-1,jj));
            Sjp(i,j) = C11h(ii,jj+1)+beta^2/4*(C12h(ii+1,jj)-C12h(ii-1,jj));
            % row neighbors (i-1, i+1): eta2 direction -> C22
            Sim(i,j) = beta^2*C22h(ii-1,jj)-beta/4*(C12h(ii,jj+1)-C12h(ii,jj-1));
            Sip(i,j) = beta^2*C22h(ii+1,jj)+beta/4*(C12h(ii,jj+1)-C12h(ii,jj-1));
            % corner coefficients
            Smm(i,j) = beta/4*(C12h(ii-1,jj)+C12h(ii,jj-1));
            Smp(i,j) = -beta/4*(C12h(ii-1,jj)+C12h(ii,jj+1));
            Spm(i,j) = -beta/4*(C12h(ii+1,jj)+C12h(ii,jj-1));
            Spp(i,j) = beta/4*(C12h(ii+1,jj)+C12h(ii,jj+1));
            % center coefficient
            Sij(i,j) = C11h(ii,jj+1)+C11h(ii,jj-1)+beta^2*(C22h(ii+1,jj)+C22h(ii-1,jj));
        end
    end
end

%% Solver
psi_new = psi;
RMSE = nan(N,1);
msg = 'Solver Initiated Successfully\n';
fprintf(msg);

for n=1:N
    for i=2:size(Y,1)-1
        for j=2:size(X,2)-1
            if(ismembc(i,i_surface))
                if(ismembc(j,j_surface))
                    continue;
                elseif(i==i_surface(1))
                    psi_new(i,j) = (1-w)*psi(i,j) + w/Sij(i,j)*(...
                        Sim(i,j)*psi_new(i-1,j)+Sip(i,j)*psi(i+2,j)+...
                        Sjm(i,j)*psi(i,j-1)+Sjp(i,j)*psi_new(i,j+1)+...
                        Smm(i,j)*psi_new(i-1,j-1)+Smp(i,j)*psi(i-1,j+1)+...
                        Spm(i,j)*psi(i+2,j-1)+Spp(i,j)*psi(i+2,j+1));
                elseif(i==i_surface(2))
                    psi_new(i,j) = psi_new(i-1,j);
                end
            else
                psi_new(i,j) = (1-w)*psi(i,j) + w/Sij(i,j)*(...
                    Sim(i,j)*psi_new(i-1,j)+Sip(i,j)*psi(i+1,j)+...
                    Sjm(i,j)*psi_new(i,j-1)+Sjp(i,j)*psi(i,j+1)+...
                    Smm(i,j)*psi_new(i-1,j-1)+Smp(i,j)*psi(i-1,j+1)+...
                    Spm(i,j)*psi(i+1,j-1)+Spp(i,j)*psi(i+1,j+1));
            end
        end
    end
    psi_new(i_surface, j_surface) = psi(i_surface(1), j_surface(end)+1); % Impose Kutta condition
    RMSE(n) = sqrt(mean((psi_new-psi).^2,"all"));
    psi = psi_new;
    if(~mod(n,int16(N/100)))
        fprintf(repmat('\b', 1, strlength(msg)));
        msg = ['Iteration ', num2str(n), ': RMSE = ', num2str(RMSE(n)), '\n'];
        fprintf(msg);
    end
    if(RMSE(n)<=eps)
        return;
    end
end
end
