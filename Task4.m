%Task T4: effect of Peclet number (grid from T2, time step from T3)
clear;
clc;

%specified parameters
Lx    = 5;            % length, x*= x/W
Ly    = 1;            % width, y*=y/W
Nx    = 200;          % grid intervals in x
Ny    = 40;           % grid intervals in y
dt    = 0.0025;       % time step
t_end = 1.0;          % total time
tol   = 1e-6;         % Gauss-Seidel convergence criterion
Ome   = 1.0;          % relaxation factor
t_out = [0.25 0.50 1.00];    % times at which the field is stored
Pe_all = [1 5 10];           % Peclet numbers

n_Pe = length(Pe_all);
n_t  = length(t_out);

% Grid

nx = Nx + 1;
ny = Ny + 1;
dx = Lx/Nx;
dy = Ly/Ny;
assert(abs(dx - dy) < 1e-12, 'The scheme assumes square cells (dx = dy)')
x  = linspace(0,Lx,nx);
y  = linspace(-Ly/2,Ly/2,ny);
N_unknown = nx*ny;
iy_mid    = Ny/2 + 1;            % row index of the centreline y = 0

% Trapezoidal weights, Eq. (16): 1/2 at the end points, 1 inside
wx = ones(nx,1);  wx([1 end]) = 0.5;
wy = ones(ny,1);  wy([1 end]) = 0.5;
W  = dx*dy*reshape(wx*wy',N_unknown,1);    % one weight per node, same order as C

% Initial condition: circular cosine cloud

C_initial = zeros(N_unknown,1);
for iy = 1:ny
    for ix = 1:nx
        ic  = (iy - 1)*nx + ix;
        rad = sqrt((x(ix) - 0.9)^2 + y(iy)^2);
        if rad <= 0.2
            C_initial(ic) = 0.5*(1 + cos(pi*rad/0.2));
        end
    end
end
M0 = sum(W.*C_initial);

% Storage for the results

nt      = round(t_end/dt);
k_out   = round(t_out/dt);
t       = (0:nt)*dt;
M_ratio = ones(n_Pe,nt+1);       % M*(t)/M*(0)
C_field = cell(n_Pe,n_t);        % fields at the output times (rows = y, columns = x)

for p = 1:n_Pe

    Pe = Pe_all(p);
    u  = 1.5*Pe*(1 - 4*y.^2);    % Poiseuille profile
    r  = dt/dx^2;                % diffusion number
    c  = u*dt/dx;                % Courant number in each row

    % Matrix [A] (depends on Pe, so it is rebuilt for each case)
    % A(ic,1) south, A(ic,2) west, A(ic,3) centre, A(ic,4) east, A(ic,5) north
    A    = zeros(N_unknown,5);
    B_on = ones(N_unknown,1);

    % 1. Inner nodes
    for iy = 2:ny-1
        for ix = 2:nx-1
            ic = (iy - 1)*nx + ix;
            A(ic,:) = [-r, -(r + c(iy)/2), 1 + 4*r, -(r - c(iy)/2), -r];
        end
    end

    % 2. Inlet nodes: C = 0
    for iy = 1:ny
        ic = (iy - 1)*nx + 1;
        A(ic,:)  = [0 0 1 0 0];
        B_on(ic) = 0;
    end

    % 3. Outlet nodes: dC/dx = 0
    for iy = 2:ny-1
        ic = (iy - 1)*nx + nx;
        A(ic,:) = [-r, -(r + c(iy)/2), 1 + 4*r - (r - c(iy)/2), 0, -r];
    end

    % 4 and 5. Lower and upper walls: dC/dy = 0
    for ix = 2:nx-1
        A(ix,:)             = [0, -r, 1 + 3*r, -r, -r];
        A((ny-1)*nx + ix,:) = [-r, -r, 1 + 3*r, -r, 0];
    end

    % 6 and 7. Outlet corners
    A(nx,:)    = [0, -r, 1 + 2*r, 0, -r];
    A(ny*nx,:) = [-r, -r, 1 + 2*r, 0, 0];

    % Time loop

    C_previous = C_initial;
    tic
    for timestep = 1:nt

        B   = B_on.*C_previous;
        C   = C_previous;        % initial guess: previous time level
        err_GS = 1;

        while err_GS >= tol
            C_old = C;

            for iy = 1:ny
                for ix = 1:nx
                    ic = (iy - 1)*nx + ix;
                    sum1 = A(ic,1)*C(max(ic-nx,1)) + A(ic,2)*C(max(ic-1,1));
                    sum2 = A(ic,4)*C(min(ic+1,N_unknown)) + A(ic,5)*C(min(ic+nx,N_unknown));
                    C_GS  = (B(ic) - sum1 - sum2)/A(ic,3);
                    C(ic) = Ome*C_GS + (1 - Ome)*C(ic);
                end
            end

            err_GS = max(abs(C - C_old))/max(abs(C));
        end

        M_ratio(p,timestep+1) = sum(W.*C)/M0;

        for k = 1:n_t
            if timestep == k_out(k)
                C_field{p,k} = reshape(C,nx,ny)';
            end
        end

        C_previous = C;
    end
    fprintf('Pe = %2g done in %.1f s\n',Pe,toc)
end

% Results table: peak value, peak position and remaining solute

fprintf('\n  Pe     t*     peak C*    x* of peak   M*/M*(0)\n')
for p = 1:n_Pe
    for k = 1:n_t
        [peak,i_max] = max(C_field{p,k}(:));
        [~,ix_max]   = ind2sub([ny nx],i_max);
        fprintf('%4g   %4.2f   %9.3e   %8.3f   %10.3e\n', ...
                Pe_all(p),t_out(k),peak,x(ix_max),M_ratio(p,k_out(k)+1))
    end
end

% Figures 1-3: contours, one figure per time, common colour scale for the three Pe

for k = 1:n_t
    c_max = max(cellfun(@(F) max(F(:)),C_field(:,k)));
    figure(k)
    for p = 1:n_Pe
        subplot(n_Pe,1,p)
        contourf(x,y,C_field{p,k},linspace(0,c_max,31),'LineColor','none');
        colormap(jet)
        caxis([0 c_max])
        colorbar
        axis equal tight
        xlabel('x^*')
        ylabel('y^*')
        title(sprintf('C^* at t^* = %.2f, Pe = %g',t_out(k),Pe_all(p)))
    end
end

% Figures 4-6: centreline profiles, one figure per time

styles = {'-','--','-.'};
labels = cell(1,n_Pe);
for p = 1:n_Pe
    labels{p} = sprintf('Pe = %g',Pe_all(p));
end

for k = 1:n_t
    figure(n_t + k)
    hold on
    for p = 1:n_Pe
        plot(x,C_field{p,k}(iy_mid,:),styles{p},'LineWidth',1.5)
    end
    hold off
    grid on
    box on
    xlabel('x^*')
    ylabel('C^* at y^* = 0')
    title(sprintf('Centreline profiles at t^* = %.2f',t_out(k)))
    legend(labels)
end

% Figure 7: fraction of solute remaining

figure(7)
hold on
for p = 1:n_Pe
    plot(t,M_ratio(p,:),styles{p},'LineWidth',1.5)
end
hold off
grid on
box on
xlabel('t^*')
ylabel('M^*(t^*) / M^*(0)')
title('Fraction of solute remaining')
legend(labels)