%Task T3: time step study on the grid selected in T2
clear;
clc;

%specified parameters
Lx    = 5;            % length, x*= x/W
Ly    = 1;            % width, y*=y/W
Nx    = 200;           % <-- SET TO YOUR T2 GRID
Ny    = 40;           % <-- SET TO YOUR T2 GRID (must be even, so y = 0 is a node)
Pe    = 1;            % Peclet number u_mean*W/D
t_end = 1.0;          % total time
tol   = 1e-6;         % Gauss-Seidel convergence criterion
Ome   = 1.0;          % relaxation factor
t_cmp = 0.25;         % time at which the solutions are compared
E_acc = 1.0;          % acceptable relative difference, percent

dt_all  = [0.005 0.0025 0.00125 0.000625];   % last entry is the reference
n_cases = length(dt_all);

% Grid

nx = Nx + 1;
ny = Ny + 1;
dx = Lx/Nx;
dy = Ly/Ny;
assert(abs(dx - dy) < 1e-12, 'The scheme assumes square cells (dx = dy)')
assert(mod(Ny,2) == 0, 'Ny must be even so that the centreline is a row of nodes')
x  = linspace(0,Lx,nx);
y  = linspace(-Ly/2,Ly/2,ny);
N_unknown = nx*ny;
iy_mid    = Ny/2 + 1;            % row index of the centreline y = 0

u = 1.5*Pe*(1 - 4*y.^2);         % Poiseuille profile

% Initial condition: circular cosine cloud (same for every case)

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

% Storage for the results

C_field  = cell(1,n_cases);      % field at t* = t_cmp (rows = y, columns = x)
C_line   = zeros(n_cases,nx);    % centreline profile at t* = t_cmp
cpu_time = zeros(1,n_cases);     % time to reach t* = t_end
iters    = zeros(1,n_cases);     % total Gauss-Seidel iterations

% Run all cases

for n = 1:n_cases

    dt = dt_all(n);
    r  = dt/dx^2;                % diffusion number
    c  = u*dt/dx;                % Courant number in each row

    % Matrix [A] (depends on dt, so it is rebuilt for each case)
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

    nt    = round(t_end/dt);
    k_cmp = round(t_cmp/dt);
    C_previous = C_initial;

    tic
    for timestep = 1:nt

        B   = B_on.*C_previous;
        C   = C_previous;        % initial guess: previous time level
        err_GS = 1;

        while err_GS >= tol
            iters(n) = iters(n) + 1;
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

        if timestep == k_cmp
            C_field{n} = reshape(C,nx,ny)';
            C_line(n,:) = C_field{n}(iy_mid,:);
        end

        C_previous = C;
    end
    cpu_time(n) = toc;

    fprintf('dt* = %-8g done: %4d steps, %6d GS iterations, %.2f s\n', ...
            dt,nt,iters(n),cpu_time(n))
end

% Relative difference, Eq. (15)

E_time = zeros(1,n_cases-1);
for n = 1:n_cases-1
    E_time(n) = sum(abs(C_line(n,:) - C_line(end,:))) / sum(abs(C_line(end,:))) * 100;
end

% Results table

fprintf('\nGrid %d x %d, Pe = %g\n',Nx,Ny,Pe)
fprintf('    dt*      CPU time (s)   E_time (%%)   peak centreline C* at t* = %g\n',t_cmp)
for n = 1:n_cases-1
    fprintf('%9g   %10.2f   %10.3f   %10.5f\n',dt_all(n),cpu_time(n),E_time(n),max(C_line(n,:)))
end
fprintf('%9g   %10.2f   %10s   %10.5f\n',dt_all(end),cpu_time(end),'reference',max(C_line(end,:)))

i_ok = find(E_time <= E_acc,1);      % first hit = largest acceptable time step
if isempty(i_ok)
    fprintf('\nNo coarser time step is within %.1f %% of the reference; use dt* = %g\n',E_acc,dt_all(end))
else
    fprintf('\nLargest time step within %.1f %% of the reference: dt* = %g\n',E_acc,dt_all(i_ok))
end

labels = cell(1,n_cases);
for n = 1:n_cases
    labels{n} = sprintf('\\Deltat^* = %g',dt_all(n));
end

% Figure 1: contours at t* = 0.25 (common colour scale)

c_max = max(cellfun(@(F) max(F(:)),C_field));
figure(1)
for n = 1:n_cases
    subplot(n_cases,1,n)
    contourf(x,y,C_field{n},30,'LineColor','none');
    colormap(jet)
    caxis([0 c_max])
    colorbar
    axis equal tight
    xlabel('x^*')
    ylabel('y^*')
    title(sprintf('C^* at t^* = %g, %s',t_cmp,labels{n}))
end

% Figure 2: centreline profiles

styles = {'-','--','-.',':'};
figure(2)
hold on
for n = 1:n_cases
    plot(x,C_line(n,:),styles{n},'LineWidth',1.5)
end
hold off
grid on
box on
xlabel('x^*')
ylabel('C^* at y^* = 0')
title(sprintf('Centreline profiles at t^* = %g',t_cmp))
legend(labels)

% Figure 3: relative difference against time step

figure(3)
plot(dt_all(1:end-1),E_time,'o-','LineWidth',1.5)
hold on
plot([0 dt_all(1)],[E_acc E_acc],'k--')
hold off
grid on
xlabel('\Deltat^*')
ylabel('E_{time} (%)')
title('Relative difference from the reference solution')
legend('E_{time}',sprintf('%g %% criterion',E_acc),'Location','northwest')

% Figure 4: computational time against time step

figure(4)
plot(dt_all,cpu_time,'s-','LineWidth',1.5)
grid on
xlabel('\Deltat^*')
ylabel('Computational time (s)')
title(sprintf('Time to reach t^* = %g',t_end))