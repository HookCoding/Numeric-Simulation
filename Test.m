%Task T1 only
clear;
clc;

%specified parameters
Lx    = 5;            % length, x*= x/W
Ly    = 1;            % width, y*=y/W
Nx    = 50;           % grid intervals in x 
Ny    = 10;           % grid intervals in y
Pe    = 1;            % Peclet number u_mean*W/D
dt    = 0.005;        % time step
t_end = 1.0;          % total time
tol   = 1e-6;         % Gauss-Seidel convergence criterion
Ome   = 1.0;          % relaxation factor
t_out = [0.25 1.0];   % times at which the concentration field is stored

% Grid (square cells: dx = dy = h)

nx = Nx + 1;                     % number of nodes in x
ny = Ny + 1;                     % number of nodes in y
dx = Lx/Nx;                      % grid spacing in x
dy = Ly/Ny;                      % grid spacing in y (equal to dx)
x  = linspace(0,Lx,nx);          % node positions in x
y  = linspace(-Ly/2,Ly/2,ny);    % node positions in y (centreline at y = 0)
N_unknown = nx*ny;               % total number of nodes (unknowns)

% Node numbering, as in the MATLAB sessions:
%    ic = (iy-1)*nx + ix
% Neighbours: west ic-1, east ic+1, south ic-nx, north ic+nx

% Dimensionless velocity profile and coefficients

u = 1.5*Pe*(1 - 4*y.^2);         % Poiseuille profile; u = 0 at the walls
r = dt/dx^2;                     % diffusion number
c = u*dt/dx;                     % Courant number in each row iy

% Construction of matrix [A]
% Fully implicit equation at node (i,j):
% (1+4r)C(i,j) - (r+c/2)C(i-1,j) - (r-c/2)C(i+1,j) - r C(i,j-1) - r C(i,j+1) = C_previous(i,j)
% Only the five non-zero coefficients of each row are stored:
% A(ic,1) south, A(ic,2) west, A(ic,3) centre, A(ic,4) east, A(ic,5) north

A    = zeros(N_unknown,5);
B_on = ones(N_unknown,1);        % 1 where B = previous concentration, 0 at the inlet

% 1. Inner nodes
for iy = 2:ny-1
    for ix = 2:nx-1
        ic = (iy - 1)*nx + ix;
        A(ic,1) = -r;                        % C(i,j-1)
        A(ic,2) = -(r + c(iy)/2);            % C(i-1,j)
        A(ic,3) = 1 + 4*r;                   % C(i,j)
        A(ic,4) = -(r - c(iy)/2);            % C(i+1,j)
        A(ic,5) = -r;                        % C(i,j+1)
    end
end

% 2. Inlet nodes (x = 0), including the two inlet corners: C = 0
ix = 1;
for iy = 1:ny
    ic = (iy - 1)*nx + ix;
    A(ic,3)  = 1;                            % C(i,j) = 0
    B_on(ic) = 0;                            % right-hand side is zero
end

% 3. Outlet nodes (x = 5): dC/dx = 0
% Ghost node C(nx+1,j). First-order one-sided difference:
% (C(nx+1,j) - C(nx,j))/dx = 0, so C(nx+1,j) = C(nx,j)
% and the east coefficient moves onto the diagonal.
ix = nx;
for iy = 2:ny-1
    ic = (iy - 1)*nx + ix;
    A(ic,1) = -r;                            % C(i,j-1)
    A(ic,2) = -(r + c(iy)/2);                % C(i-1,j)
    A(ic,3) = 1 + 4*r - (r - c(iy)/2);       % C(i,j) (+ ghost node)
    A(ic,5) = -r;                            % C(i,j+1)
end

% 4. Lower wall (y = -0.5): dC/dy = 0
% Ghost node C(i,0) = C(i,1); u = 0 on the wall, so c = 0.
iy = 1;
for ix = 2:nx-1
    ic = (iy - 1)*nx + ix;
    A(ic,2) = -r;                            % C(i-1,j)
    A(ic,3) = 1 + 3*r;                       % C(i,j) (+ ghost node)
    A(ic,4) = -r;                            % C(i+1,j)
    A(ic,5) = -r;                            % C(i,j+1)
end

% 5. Upper wall (y = +0.5): dC/dy = 0
% Ghost node C(i,ny+1) = C(i,ny); u = 0 on the wall, so c = 0.
iy = ny;
for ix = 2:nx-1
    ic = (iy - 1)*nx + ix;
    A(ic,1) = -r;                            % C(i,j-1)
    A(ic,2) = -r;                            % C(i-1,j)
    A(ic,3) = 1 + 3*r;                       % C(i,j) (+ ghost node)
    A(ic,4) = -r;                            % C(i+1,j)
end

% 6. Outlet corner on the lower wall: two ghost nodes (east and south)
ic = nx;                                     % (ix,iy) = (nx,1)
A(ic,2) = -r;                                % C(i-1,j)
A(ic,3) = 1 + 2*r;                           % C(i,j) (+ two ghost nodes)
A(ic,5) = -r;                                % C(i,j+1)

% 7. Outlet corner on the upper wall: two ghost nodes (east and north)
ic = ny*nx;                                  % (ix,iy) = (nx,ny)
A(ic,1) = -r;                                % C(i,j-1)
A(ic,2) = -r;                                % C(i-1,j)
A(ic,3) = 1 + 2*r;                           % C(i,j) (+ two ghost nodes)

% Initial condition: circular cosine cloud

C_initial = zeros(N_unknown,1);
for iy = 1:ny
    for ix = 1:nx
        ic  = (iy - 1)*nx + ix;
        rad = sqrt((x(ix) - 0.9)^2 + y(iy)^2);     % distance from the cloud centre
        if rad <= 0.2
            C_initial(ic) = 0.5*(1 + cos(pi*rad/0.2));
        end
    end
end

% Time loop

nt        = round(t_end/dt);      % number of time steps
k_out     = round(t_out/dt);      % time steps at which the field is stored
C_out     = cell(1,length(t_out));
iter_step = zeros(nt,1);          % Gauss-Seidel iterations used in each step

C_previous = C_initial;
tic
timestep = 0;
while timestep < nt

    timestep = timestep + 1;

    % Build RHS vector B (previous concentrations; zero at the inlet)
    B = B_on.*C_previous;

    % Solve [A][C] = [B] with Gauss-Seidel (initial guess: previous time level)
    C          = C_previous;
    err_GS     = 1;
    iterations = 0;

    while err_GS >= tol

        iterations = iterations + 1;
        C_old = C;

        % iterating through all the equations
        for iy = 1:ny
            for ix = 1:nx
                ic = (iy - 1)*nx + ix;
                % sum the terms based on the updated concentration values
                % (south and west neighbours were already updated in this sweep)
                sum1 = A(ic,1)*C(max(ic-nx,1)) + A(ic,2)*C(max(ic-1,1));
                % sum the terms based on the not updated concentration values
                sum2 = A(ic,4)*C(min(ic+1,N_unknown)) + A(ic,5)*C(min(ic+nx,N_unknown));
                % (max/min only keep the index inside the vector on boundary
                %  rows, where the matching coefficient is zero)
                C_GS  = (B(ic) - sum1 - sum2)/A(ic,3);
                C(ic) = Ome*C_GS + (1 - Ome)*C(ic);
            end
        end

        % relative convergence criterion of the brief, Eq. (13)
        err_GS = max(abs(C - C_old))/max(abs(C));
    end

    iter_step(timestep) = iterations;

    % Store the field at the output times (rows = y, columns = x)
    for k = 1:length(t_out)
        if timestep == k_out(k)
            C_out{k} = reshape(C,nx,ny)';
        end
    end

    % Store for next step
    C_previous = C;
end
cpu_time = toc;

fprintf('T1 model: %d x %d grid, Pe = %g, dt = %g\n',Nx,Ny,Pe,dt)
fprintf('%d time steps, %d Gauss-Seidel iterations in total, %.2f s\n',nt,sum(iter_step),cpu_time)
for k = 1:length(t_out)
    fprintf('max C* at t* = %4.2f: %.5f\n',t_out(k),max(C_out{k}(:)))
end

% Plot the concentration field at t* = 0 and at the output times

C_plot = [{reshape(C_initial,nx,ny)'}, C_out];
t_plot = [0 t_out];

figure
for k = 1:length(C_plot)
    subplot(length(C_plot),1,k)
    contourf(x,y,C_plot{k},20,'LineColor','none');
    colormap(jet)
    colorbar
    axis equal tight
    xlabel('x^*')
    ylabel('y^*')
    title(sprintf('C^* at t^* = %g',t_plot(k)))
end
