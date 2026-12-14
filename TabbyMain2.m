% CHEN40451/60451 Group Project - Task 1
% 2D transient solute transport in a channel (all variables dimensionless)
% fully implicit finite differences, solved with Gauss-Seidel

clear all
close all
clc

% Parameters

Lx    = 5;             % length of the channel
Ly    = 1;             % width of the channel
Nx    = 50;            % number of intervals in x direction
Ny    = 10;            % number of intervals in y direction
Pe    = 1;             % Peclet number
dt    = 0.005;         % time step
t_end = 1.0;           % final time
tol   = 1e-6;          % tolerance of Gauss-Seidel
Ome   = 1.0;           % relaxation factor
t_out = [0.25 1.0];    % times at which the concentration is saved

% Grid

nx = Nx + 1;                     % number of nodes in x direction
ny = Ny + 1;                     % number of nodes in y direction
dx = Lx/Nx;                      % size of the interval in x direction
dy = Ly/Ny;                      % size of the interval in y direction
x  = linspace(0,Lx,nx);          % position of the nodes in x direction
y  = linspace(-Ly/2,Ly/2,ny);    % position of the nodes in y direction
N_unknown = nx*ny;               % total number of nodes

% node number: ic = (iy-1)*nx + ix

% Velocity and coefficients

u = 1.5*Pe*(1 - 4*y.^2);         % velocity of each row of nodes
r = dt/dx^2;                     % diffusion number
c = u*dt/dx;                     % Courant number of each row of nodes

% Construction of matrix [A]
% each row only has 5 values, so only these are stored:
% A(ic,1) south, A(ic,2) west, A(ic,3) centre, A(ic,4) east, A(ic,5) north

A    = zeros(N_unknown,5);
B_on = ones(N_unknown,1);        % 0 for the inlet nodes, where B = 0

% 1. Inner nodes
for iy = 2:ny-1
    for ix = 2:nx-1
        ic = (iy - 1)*nx + ix;
        A(ic,1) = -r;                    % C(i,j-1)
        A(ic,2) = -(r + c(iy)/2);        % C(i-1,j)
        A(ic,3) = 1 + 4*r;               % C(i,j)
        A(ic,4) = -(r - c(iy)/2);        % C(i+1,j)
        A(ic,5) = -r;                    % C(i,j+1)
    end
end

% 2. Nodes on the inlet: C = 0
ix = 1;
for iy = 1:ny
    ic = (iy - 1)*nx + ix;
    A(ic,3)  = 1;
    B_on(ic) = 0;
end

% 3. Nodes on the outlet: dC/dx = 0, ghost node C(nx+1,j) = C(nx,j)
ix = nx;
for iy = 2:ny-1
    ic = (iy - 1)*nx + ix;
    A(ic,1) = -r;                        % C(i,j-1)
    A(ic,2) = -(r + c(iy)/2);            % C(i-1,j)
    A(ic,3) = 1 + 4*r - (r - c(iy)/2);   % C(i,j) + ghost node
    A(ic,5) = -r;                        % C(i,j+1)
end

% 4. Nodes on the lower wall: dC/dy = 0, ghost node C(i,0) = C(i,1)
iy = 1;
for ix = 2:nx-1
    ic = (iy - 1)*nx + ix;
    A(ic,2) = -r;                        % C(i-1,j)
    A(ic,3) = 1 + 3*r;                   % C(i,j) + ghost node
    A(ic,4) = -r;                        % C(i+1,j)
    A(ic,5) = -r;                        % C(i,j+1)
end

% 5. Nodes on the upper wall: dC/dy = 0, ghost node C(i,ny+1) = C(i,ny)
iy = ny;
for ix = 2:nx-1
    ic = (iy - 1)*nx + ix;
    A(ic,1) = -r;                        % C(i,j-1)
    A(ic,2) = -r;                        % C(i-1,j)
    A(ic,3) = 1 + 3*r;                   % C(i,j) + ghost node
    A(ic,4) = -r;                        % C(i+1,j)
end

% 6. Node on the lower outlet corner (two ghost nodes)
ic = nx;
A(ic,2) = -r;                            % C(i-1,j)
A(ic,3) = 1 + 2*r;                       % C(i,j) + two ghost nodes
A(ic,5) = -r;                            % C(i,j+1)

% 7. Node on the upper outlet corner (two ghost nodes)
ic = ny*nx;
A(ic,1) = -r;                            % C(i,j-1)
A(ic,2) = -r;                            % C(i-1,j)
A(ic,3) = 1 + 2*r;                       % C(i,j) + two ghost nodes

% Initial condition

C_initial = zeros(N_unknown,1);
for iy = 1:ny
    for ix = 1:nx
        ic  = (iy - 1)*nx + ix;
        rad = sqrt((x(ix) - 0.9)^2 + y(iy)^2);    % distance from the centre of the cloud
        if rad <= 0.2
            C_initial(ic) = 0.5*(1 + cos(pi*rad/0.2));
        end
    end
end

% Time loop

nt        = round(t_end/dt);      % number of time steps
k_out     = round(t_out/dt);      % time steps at which the concentration is saved
C_out     = cell(1,length(t_out));
iter_step = zeros(nt,1);          % number of Gauss-Seidel iterations in each time step

C_previous = C_initial;
t_start  = cputime;               % CPU time at the start
timestep = 0;
while timestep < nt

    timestep = timestep + 1;

    % right-hand side vector
    B = B_on.*C_previous;

    % solve [A][C] = [B] with Gauss-Seidel
    C          = C_previous;
    err_GS     = 1;
    iterations = 0;

    while err_GS >= tol

        iterations = iterations + 1;
        C_old = C;

        for iy = 1:ny
            for ix = 1:nx
                ic = (iy - 1)*nx + ix;
                % sum the terms based on the updated values (south and west)
                sum1 = A(ic,1)*C(max(ic-nx,1)) + A(ic,2)*C(max(ic-1,1));
                % sum the terms based on the not updated values (east and north)
                sum2 = A(ic,4)*C(min(ic+1,N_unknown)) + A(ic,5)*C(min(ic+nx,N_unknown));
                % (max and min only stop the index going outside the vector)
                C_GS  = (B(ic) - sum1 - sum2)/A(ic,3);
                C(ic) = Ome*C_GS + (1 - Ome)*C(ic);
            end
        end

        % relative error
        err_GS = max(abs(C - C_old))/max(abs(C));
    end

    iter_step(timestep) = iterations;

    % save the concentration at the output times
    for k = 1:length(t_out)
        if timestep == k_out(k)
            C_out{k} = reshape(C,nx,ny)';
        end
    end

    C_previous = C;
end
cpu_time = cputime - t_start;     % CPU time used to reach t_end

fprintf('%d x %d grid, Pe = %g, dt = %g\n',Nx,Ny,Pe,dt)
fprintf('%d time steps, %d Gauss-Seidel iterations, CPU time = %.2f s\n',nt,sum(iter_step),cpu_time)
for k = 1:length(t_out)
    fprintf('max C at t = %4.2f: %.5f\n',t_out(k),max(C_out{k}(:)))
end

% Plot the concentration

C_plot = [{reshape(C_initial,nx,ny)'}, C_out];
t_plot = [0 t_out];

figure
for k = 1:length(C_plot)
    subplot(length(C_plot),1,k)
    contourf(x,y,C_plot{k},30,'LineColor','none');
    colormap(jet)
    colorbar
    axis equal tight
    xlabel('x')
    ylabel('y')
    title(sprintf('Concentration at t = %g',t_plot(k)))
end
