clear ;
clc;
% Members: Tabarak Mohammed, Andrea Tamang, Nicholas Reeves
% parameters
Lx    = 5;                 % dimensionless length of the channel
Ly    = 1;                 % dimensionless width of the channel
t_end = 1.0;               % final time
tol   = 1e-6;              % tolerance of gauss-seidel
t_out = [0.25 0.5 1.0];    % times at which the concentration is varied


% wall rule: 1 = task 1 (ghost node, 1st order), 2 = task 6 option 1 (ghost node, 2nd order),
%            3 = task 6 option 2 (wall node, 1st order)
runs = [ 50 10 0.005     1  1.0  1;                  % number of x intervals, number of y intervals, time step delta T,
        100 20 0.005     1  1.0  1;                  %PE number, relaxation number, wall rule to use each run within if statement
        200 40 0.005     1  1.0  1;
        400 80 0.005     1  1.0  1;
        200 40 0.0025    1  1.0  1;
        200 40 0.00125   1  1.0  1;
        200 40 0.000625  1  1.0  1;
        200 40 0.00125   5  1.0  1;
        200 40 0.00125  10  1.0  1;
        200 40 0.00125   1  0.9  1;
        200 40 0.00125   1  0.8  1;
         50 10 0.00125   1  1.0  1;
         50 10 0.00125   1  1.0  2;
         50 10 0.00125   1  1.0  3;
        200 40 0.00125   1  1.0  2;
        200 40 0.00125   1  1.0  3];
n_run = size(runs,1);      % number of runs

T2_runs = [1 2 3 4];       % Task 2: the four grids, dt = 0.005
T3_runs = [3 5 6 7];       % Task 3: the 200 x 40 grid, dt = 0.005, 0.0025, 0.00125, 0.000625
T4_runs = [6 8 9];         % Task 4: the 200 x 40 grid, dt = 0.00125, Pe = 1, 5, 10
T5_runs = [6 10 11];       % Task 5: the 200 x 40 grid, dt = 0.00125, Pe = 1, relaxation = 1.0, 0.9, 0.8
T6_runs = [12 13 14;       % Task 6: rows = 50 x 10 and 200 x 40 grids, columns = wall rules 1, 2, 3
            6 15 16];

% results of each run
x_all    = cell(n_run,1);                 % position of the nodes in x direction
y_all    = cell(n_run,1);                 % position of the nodes in y direction
C_all    = cell(n_run,length(t_out));     % concentration at t = 0.25, 0.5 and 1.0
mass_all = cell(n_run,1);                 % mass in the channel at every time step
tvec_all = cell(n_run,1);                 % time of every time step
iters_all = cell(n_run,1);                % gauss-seidel iterations in each time step
iter_all = zeros(n_run,1);                % total number of Gauss-Seidel iterations
time_all = zeros(n_run,1);                % computational time to reach t_end

% Task 1 model, run for each run

for k = 1:n_run

    tic                              % start the timer

    Nx = runs(k,1);                  % no. intervals in x direction
    Ny = runs(k,2);                  % no. intervals in y direction
    dt = runs(k,3);                  % time step
    Pe = runs(k,4);                  % Peclet number
    Ome = runs(k,5);                 % relaxation factor
    wall_bc = runs(k,6);             % wall rule used for T6

    % Grid
    nx = Nx + 1;                     % no. nodes in x direction
    ny = Ny + 1;                     % number of nodes in y direction
    dx = Lx/Nx;                      % size of the interval in x direction
    dy = Ly/Ny;                      % size of the interval in y direction
    x  = linspace(0,Lx,nx);          % position of the nodes in x direction
    y  = linspace(-Ly/2,Ly/2,ny);    % position of the nodes in y direction
    N_unknown = nx*ny;               % total number of nodes

    % node number: ic = (iy-1)*nx + ix

    % velocity and coefficients
    u = 1.5*Pe*(1 - 4*y.^2);         % velocity of each row of nodes
    r = dt/dx^2;                     % diffusion number
    c = u*dt/dx;                     % courant number of each row of nodes

    % construction of matrix [A]
    % each row only has 5 values, so only these are put into the matrix:
    % A(ic,1) south, A(ic,2) west, A(ic,3) centre, A(ic,4) east, A(ic,5) north
    A    = zeros(N_unknown,5);
    B_on = ones(N_unknown,1);        % 0 for the inlet nodes, where B = 0

    % 1) inner nodes
    for iy = 2:ny-1
        for ix = 2:nx-1
            ic = (iy - 1)*nx + ix;
            A(ic,1) = -r;                    % coefficient for C(i,j-1)
            A(ic,2) = -(r + c(iy)/2);        % coefficient for C(i-1,j)
            A(ic,3) = 1 + 4*r;               % coefficient for C(i,j)
            A(ic,4) = -(r - c(iy)/2);        % coefficient for C(i+1,j)
            A(ic,5) = -r;                    % coefficient for C(i,j+1)
        end
    end

    % 2) nodes on the inlet where C = 0
    ix = 1;
    for iy = 1:ny
        ic = (iy - 1)*nx + ix;
        A(ic,3)  = 1;                      % coefficient for C(i,j)                    
        B_on(ic) = 0;
    end

    % 3) nodes on the outlet where dC/dx = 0, its a ghost node where C(nx+1,j) = C(nx,j)
    ix = nx;
    for iy = 2:ny-1
        ic = (iy - 1)*nx + ix;
        A(ic,1) = -r;                        % C(i,j-1)
        A(ic,2) = -(r + c(iy)/2);            % C(i-1,j)
        A(ic,3) = 1 + 4*r - (r - c(iy)/2);   % C(i,j) + accounts for ghost node
        A(ic,5) = -r;                        % C(i,j+1)
    end

    % 4) nodes on the lower wall where dC/dy = 0, velocity = 0 at the the wall
    iy = 1;
    for ix = 2:nx-1
        ic = (iy - 1)*nx + ix;
        if wall_bc == 1                          % ghost node C(i,0) = C(i,1) (Task 1)
            A(ic,2) = -r;                        % C(i-1,j)
            A(ic,3) = 1 + 3*r;                   % C(i,j) + ghost node
            A(ic,4) = -r;                        % C(i+1,j)
            A(ic,5) = -r;                        % C(i,j+1)
        elseif wall_bc == 2                      % used in task 6 option 1: ghost node C(i,0) = C(i,2) (Task 6)
            A(ic,2) = -r;                        % C(i-1,j)
            A(ic,3) = 1 + 4*r;                   % C(i,j)
            A(ic,4) = -r;                        % C(i+1,j)
            A(ic,5) = -2*r;                      % C(i,j+1) + ghost node
        elseif wall_bc == 3                      % used in task 6 option 2: C(i,1) - C(i,2) = 0 
            A(ic,3)  = 1;                        % C(i,j)
            A(ic,5)  = -1;                       % C(i,j+1)
            B_on(ic) = 0;
        end
    end

    % 5) nodes on the upper wall: dC/dy = 0 (u = 0 on the wall)
    iy = ny;
    for ix = 2:nx-1
        ic = (iy - 1)*nx + ix;
        if wall_bc == 1                          % Task 1: ghost node C(i,ny+1) = C(i,ny)  (T1)
            A(ic,1) = -r;                        % C(i,j-1)
            A(ic,2) = -r;                        % C(i-1,j)
            A(ic,3) = 1 + 3*r;                   % C(i,j) + ghost node
            A(ic,4) = -r;                        % C(i+1,j)
        elseif wall_bc == 2                      % used in task 6 option 1: ghost node C(i,ny+1) = C(i,ny-1) 
            A(ic,1) = -2*r;                      % C(i,j-1) + ghost node
            A(ic,2) = -r;                        % C(i-1,j)
            A(ic,3) = 1 + 4*r;                   % C(i,j)
            A(ic,4) = -r;                        % C(i+1,j)
        elseif wall_bc == 3                      % used in task 6 option 2: C(i,ny) - C(i,ny-1) = 0 
            A(ic,1)  = -1;                       % C(i,j-1)
            A(ic,3)  = 1;                        % C(i,j)
            B_on(ic) = 0;
        end
    end

    % 6) node on the lower outlet corner (outlet ghost node + lower wall)
    ic = nx;
    if wall_bc == 1
        A(ic,2) = -r;                            % C(i-1,j)
        A(ic,3) = 1 + 2*r;                       % C(i,j) + two ghost nodes
        A(ic,5) = -r;                            % C(i,j+1)
    elseif wall_bc == 2                          % used in task 6 option 1: ghost node C(i,ny+1) = C(i,ny-1) 
        A(ic,2) = -r;                            % C(i-1,j)
        A(ic,3) = 1 + 3*r;                       % C(i,j) + outlet ghost node
        A(ic,5) = -2*r;                          % C(i,j+1) + wall ghost node
    elseif wall_bc == 3                          % used in task 6 option 2: C(i,ny) - C(i,ny-1) = 0 
        A(ic,3)  = 1;                            % C(i,j)
        A(ic,5)  = -1;                           % C(i,j+1)
        B_on(ic) = 0;
    end

    % 7) node on the upper outlet corner (outlet ghost node + upper wall)
    ic = ny*nx;
    if wall_bc == 1
        A(ic,1) = -r;                            % C(i,j-1)
        A(ic,2) = -r;                            % C(i-1,j)
        A(ic,3) = 1 + 2*r;                       % C(i,j) + two ghost nodes
    elseif wall_bc == 2                          % used in task 6 option 1: ghost node C(i,ny+1) = C(i,ny-1)
        A(ic,1) = -2*r;                          % C(i,j-1) + wall ghost node
        A(ic,2) = -r;                            % C(i-1,j)
        A(ic,3) = 1 + 3*r;                       % C(i,j) + outlet ghost node
    elseif wall_bc == 3                          % used in task 6 option 2: C(i,ny) - C(i,ny-1) = 0
        A(ic,1)  = -1;                           % C(i,j-1)
        A(ic,3)  = 1;                            % C(i,j)
        B_on(ic) = 0;
    end

    % initial condition of solute concentration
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

    % weights of the 2D trapezoidal rule for the mass
    w_x = ones(1,nx);  w_x([1 nx]) = 0.5;    % 1/2 on the first and last node in x
    w_y = ones(ny,1);  w_y([1 ny]) = 0.5;    % 1/2 on the first and last node in y
    W   = w_y*w_x;                           % weight of every node

    % time loop
    nt        = round(t_end/dt);      % number of time steps
    k_out     = round(t_out/dt);      % time steps at which the concentration is saved
    iter_step = zeros(nt,1);          % number of gauss-seidel iterations in each time step
    mass      = zeros(nt+1,1);        % mass in the channel at every time step

    C_previous = C_initial;
    mass(1)    = dx*dy*sum(sum(W.*reshape(C_initial,nx,ny)'));   % mass at t = 0
    timestep   = 0;
    while timestep < nt

        timestep = timestep + 1;

        % right-hand side vector
        B = B_on.*C_previous;

        % solve [A][C] = [B] with gauss-seidel
        C          = C_previous;
        err_GS     = 1;
        iterations = 0;

        while err_GS >= tol

            iterations = iterations + 1;
            C_old = C;

            for iy = 1:ny
                for ix = 1:nx
                    ic = (iy - 1)*nx + ix;
                    % sum of terms based on newly solveed values (south and west)
                    sum1 = A(ic,1)*C(max(ic-nx,1)) + A(ic,2)*C(max(ic-1,1));
                    % sum the terms based on previous iteration runs (east and north)
                    sum2 = A(ic,4)*C(min(ic+1,N_unknown)) + A(ic,5)*C(min(ic+nx,N_unknown));
                    % max and min to prevent index going outside the vector
                    C_GS  = (B(ic) - sum1 - sum2)/A(ic,3);
                    C(ic) = Ome*C_GS + (1 - Ome)*C(ic);
                end
            end

            % relative error calculation
            err_GS = max(abs(C - C_old))/max(abs(C));
        end

        iter_step(timestep) = iterations;

        % mass in the channel at this time step
        C_field = reshape(C,nx,ny)';
        mass(timestep+1) = dx*dy*sum(sum(W.*C_field));

        % storing the concentration at t = 0.25, 0.5 and 1.0
        for j = 1:length(t_out)
            if timestep == k_out(j)
                C_all{k,j} = C_field;
            end
        end

        C_previous = C;
    end

    % save the results of this run
    time_all(k) = toc;                % time taken to reach t_end
    x_all{k}    = x;
    y_all{k}    = y;
    mass_all{k} = mass;
    tvec_all{k} = (0:nt)'*dt;
    iters_all{k} = iter_step;
    iter_all(k) = sum(iter_step);

    fprintf('Run %d: %d x %d grid, dt = %g, Pe = %g, Ome = %g, wall rule %d: %d Gauss-Seidel iterations, computational time = %.2f s\n', ...
            k,Nx,Ny,dt,Pe,Ome,wall_bc,iter_all(k),time_all(k))  %outputs values after each run
end

% PLOTS AND TABLES
% After one full run, use "Run Section" here to redraw without re-solving.

close all;
output_folder = 'Task Figures';
if ~exist(output_folder,'dir'), mkdir(output_folder); end
styles = {'-','--','-.',':'};            % so that overlapping lines stay visible

% colours used for the Task 5 and Task 6 line plots (same colour = same case in every plot)
% line styles for the centreline plots, where curves overlap: different colour,
% dashing and width, with the thickest line drawn first so the thinner ones show on top
ov_col = {[0 0.447 0.741],[0.85 0.325 0.098],[0 0 0],[0.466 0.674 0.188]};
ov_sty = {'-','--',':','-.'};
ov_lw  = [4 2.5 1.8 1.2];

% Task 2: contour plots at t = 0.25 (2 x 2 grid, stretched to fit the page)
fig = new_fig(17,11.5);
tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for g = 1:length(T2_runs)
    k = T2_runs(g);
    nexttile
    contour_panel(x_all{k},y_all{k},C_all{k,1},[0 0.021])
    axis tight
    xticks(0:1:5); yticks([-0.5 0 0.5])
    title(sprintf('%d \\times %d Grid',runs(k,1),runs(k,2)))
    if g <= 2, xticklabels([]); end          % x labels only on the bottom row
    if mod(g,2) == 0, yticklabels([]); end   % y labels only on the left column
end
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = 'C^*';
cb.Ticks = 0:0.007:0.021;
title(tl,{'T2: Concentration (C^*) Contour Plots','for Varying Grid Sizes'})
xlabel(tl,'x^*'); ylabel(tl,'y^*')
save_fig(fig,output_folder,'Task 2 - Concentration Contours at t 0.25',12)

% Task 2: centreline profiles at t = 0.25
grid_name = cell(length(T2_runs),1);
grid_leg  = cell(length(T2_runs),1);
fig = new_fig(12,8);
hold on
for g = 1:length(T2_runs)
    k  = T2_runs(g);
    jc = runs(k,2)/2 + 1;                   % centreline row (y = 0)
    plot(x_all{k},C_all{k,1}(jc,:),styles{g},'LineWidth',1.5);
    grid_name{g} = sprintf('%d x %d',runs(k,1),runs(k,2));
    grid_leg{g}  = sprintf('%d \\times %d',runs(k,1),runs(k,2));
end
hold off; grid on; box on
xlabel('x^*'); ylabel('C^*(x^*, 0, 0.25)')
legend(grid_leg,'Location','northeast')
save_fig(fig,output_folder,'Task 2 - Centreline Concentration Profiles')

% Task 2: relative difference E between successive grids
% both profiles are compared at the centreline nodes of the coarser grid
E      = zeros(length(T2_runs)-1,1);
h_fine = zeros(length(T2_runs)-1,1);
for g = 1:length(T2_runs)-1
    kc = T2_runs(g);                               % coarser grid
    kf = T2_runs(g+1);                             % finer grid
    C_coarse  = C_all{kc,1}(runs(kc,2)/2 + 1,:);
    C_fine    = C_all{kf,1}(runs(kf,2)/2 + 1,1:2:end);
    E(g)      = sum(abs(C_fine - C_coarse))/sum(abs(C_fine))*100;
    h_fine(g) = Lx/runs(kf,1);
    fprintf('E (%s -> %s) = %.3f %%\n',grid_name{g},grid_name{g+1},E(g))
end

fig = new_fig(16,7);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile
loglog(h_fine,E,'o-','LineWidth',1.5)
grid on
xlabel('h of the finer grid'); ylabel('E (%)')
title('(a) Difference between successive grids')
nexttile
loglog(Lx./runs(T2_runs,1),time_all(T2_runs),'s-','LineWidth',1.5)
grid on
xlabel('h'); ylabel('Computational time (s)')
title('(b) Time to reach t^* = 1')
save_fig(fig,output_folder,'Task 2 - Grid Independence and Computational Time')

% Task 3: contour plots at t = 0.25
fig = new_fig(16,13);
tl = tiledlayout(length(T3_runs),1,'TileSpacing','compact','Padding','compact');
for g = 1:length(T3_runs)
    k = T3_runs(g);
    nexttile
    contour_panel(x_all{k},y_all{k},C_all{k,1},[0 0.021])
    axis equal tight
    title(sprintf('\\Delta t^* = %g',runs(k,3)))
end
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = 'C^*';
xlabel(tl,'x^*'); ylabel(tl,'y^*')
save_fig(fig,output_folder,'Task 3 - Concentration Contours for Different Time Steps')

% Task 3: centreline profiles at t = 0.25
dt_name = cell(length(T3_runs),1);
fig = new_fig(12,8);
hold on
for g = 1:length(T3_runs)
    k  = T3_runs(g);
    jc = runs(k,2)/2 + 1;
    plot(x_all{k},C_all{k,1}(jc,:),styles{g},'LineWidth',1.5);
    dt_name{g} = sprintf('\\Delta t^* = %g',runs(k,3));
end
hold off; grid on; box on
xlabel('x^*'); ylabel('C^*(x^*, 0, 0.25)')
legend(dt_name,'Location','northeast')
save_fig(fig,output_folder,'Task 3 - Centreline Concentration Profiles for Different Time Steps')

% Task 3: relative difference E_time against the smallest time step
k_ref = T3_runs(end);                              % reference: dt = 0.000625
jc    = runs(k_ref,2)/2 + 1;
C_ref = C_all{k_ref,1}(jc,:);
E_time = zeros(length(T3_runs)-1,1);
for g = 1:length(T3_runs)-1
    k = T3_runs(g);
    E_time(g) = sum(abs(C_all{k,1}(jc,:) - C_ref))/sum(abs(C_ref))*100;
    fprintf('E_time (dt = %g) = %.3f %%\n',runs(k,3),E_time(g))
end

dt_T3 = runs(T3_runs,3);
fig = new_fig(16,7);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile
loglog(dt_T3(1:end-1),E_time,'o-','LineWidth',1.5)
grid on
xlabel('\Delta t^*'); ylabel('E_{time} (%)')
title('(a) Difference from \Delta t^* = 0.000625')
nexttile
semilogx(dt_T3,time_all(T3_runs),'s-','LineWidth',1.5)
grid on
xlabel('\Delta t^*'); ylabel('Computational time (s)')
title('(b) Time to reach t^* = 1')
save_fig(fig,output_folder,'Task 3 - Time Step Independence and Computational Time')

% Task 4: contour plots (rows: Pe, columns: t), one colour scale for all panels
% y is stretched (no "axis equal") so that the panels are readable
c_lim = [0 0.021];                        % same colour scale in every panel
fig = new_fig(17,12);
tl = tiledlayout(length(T4_runs),length(t_out),'TileSpacing','compact','Padding','compact');
for g = 1:length(T4_runs)
    k = T4_runs(g);
    for j = 1:length(t_out)
        nexttile
        contour_panel(x_all{k},y_all{k},C_all{k,j},c_lim)
        axis tight
        xticks(0:1:5); yticks([-0.5 0 0.5])
        title(sprintf('Pe = %g, t^* = %.2f',runs(k,4),t_out(j)))
        if g < length(T4_runs), xticklabels([]); end
        if j > 1, yticklabels([]); end
    end
end
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = 'C^*';
cb.Ticks = 0:0.007:0.021;
title(tl,'Simulations for Varying Peclet Numbers')
xlabel(tl,'x^*'); ylabel(tl,'y^*')
save_fig(fig,output_folder,'Task 4 - Concentration Contours for Different Peclet Numbers')

% Task 4: centreline profiles of the three Pe at each time
Pe_name = cell(length(T4_runs),1);
for g = 1:length(T4_runs)
    Pe_name{g} = sprintf('Pe = %g',runs(T4_runs(g),4));
end

fig = new_fig(17,7);
tl = tiledlayout(1,length(t_out),'TileSpacing','compact','Padding','compact');
for j = 1:length(t_out)
    nexttile
    hold on
    for g = 1:length(T4_runs)
        k  = T4_runs(g);
        jc = runs(k,2)/2 + 1;
        plot(x_all{k},C_all{k,j}(jc,:),styles{g},'LineWidth',1.5);
    end
    hold off; grid on; box on
    title(sprintf('t^* = %.2f',t_out(j)))
end
lgd = legend(Pe_name,'Orientation','horizontal'); lgd.Layout.Tile = 'north';
xlabel(tl,'x^*'); ylabel(tl,'C^*(x^*, 0)')
save_fig(fig,output_folder,'Task 4 - Centreline Concentration Profiles')

% Task 4: fraction of solute remaining in the channel
fig = new_fig(12,8);
hold on
for g = 1:length(T4_runs)
    k = T4_runs(g);
    plot(tvec_all{k},mass_all{k}/mass_all{k}(1),styles{g},'LineWidth',1.5);
end
hold off; grid on; box on
xlabel('t^*'); ylabel('M^*(t^*) / M^*(0)')
legend(Pe_name,'Location','southwest')
save_fig(fig,output_folder,'Task 4 - Fraction of Solute Remaining')

% Task 4: centroid, spread, peak concentration and mass remaining of the cloud
fprintf('\nTask 4:  Pe    t    centroid   spread   peak C    M/M0\n')
for g = 1:length(T4_runs)
    k  = T4_runs(g);
    x  = x_all{k};
    y  = y_all{k};
    nx = length(x);
    ny = length(y);
    dx = x(2) - x(1);
    dy = y(2) - y(1);
    w_x = ones(1,nx);  w_x([1 nx]) = 0.5;
    w_y = ones(ny,1);  w_y([1 ny]) = 0.5;
    W   = w_y*w_x;
    X   = ones(ny,1)*x;
    for j = 1:length(t_out)
        Cf = C_all{k,j};
        M  = dx*dy*sum(sum(W.*Cf));
        xc = dx*dy*sum(sum(W.*Cf.*X))/M;
        sx = sqrt(dx*dy*sum(sum(W.*Cf.*(X - xc).^2))/M);
        if M/mass_all{k}(1) < 0.01
            fprintf('        %3g  %4.2f   (almost all solute has left the channel)    %6.4f\n',runs(k,4),t_out(j),M/mass_all{k}(1))
        else
            fprintf('        %3g  %4.2f   %6.2f   %6.2f   %7.4f   %6.4f\n',runs(k,4),t_out(j),xc,sx,max(Cf(:)),M/mass_all{k}(1))
        end
    end
end

% Task 5: contour plots at t = 0.25 (one shared colour key)
fig = new_fig(17,14.5);
tl = tiledlayout(length(T5_runs),1,'TileSpacing','compact','Padding','compact');
for g = 1:length(T5_runs)
    k = T5_runs(g);
    nexttile
    contour_panel(x_all{k},y_all{k},C_all{k,1},[0 0.021])
    axis tight
    xticks(0:1:5); yticks([-0.5 0 0.5])
    title(sprintf('Relaxation Factor \\omega = %.1f',runs(k,5)))
    if g < length(T5_runs), xticklabels([]); end
end
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = 'C^*';
cb.Ticks = 0:0.007:0.021;
title(tl,{'T5: Concentration (C^*) Contour Plots at t^*=0.25','for Varying Relaxation Factors (\omega)'})
xlabel(tl,'x^*'); ylabel(tl,'y^*')
save_fig(fig,output_folder,'Task 5 - Concentration Contours for Different Relaxation Factors',12)

% Task 5: centreline profiles at t = 0.25 (overlap line styles)
Ome_name = cell(length(T5_runs),1);
fig = new_fig(17,11);
hold on
for g = 1:length(T5_runs)
    k  = T5_runs(g);
    jc = runs(k,2)/2 + 1;
    plot(x_all{k},C_all{k,1}(jc,:),'Color',ov_col{g},'LineStyle',ov_sty{g},'LineWidth',ov_lw(g));
    Ome_name{g} = sprintf('\\omega = %.1f',runs(k,5));
end
hold off; grid on; box on
xlabel('x^*'); ylabel('C^*(x^*, 0, 0.25)')
title({'T5: Centreline Profiles at t^*=0.25','for Varying Relaxation Factor (\omega)'})
legend(Ome_name,'Location','northeast')
save_fig(fig,output_folder,'Task 5 - Centreline Concentration Profiles',12)

% Task 5: Gauss-Seidel iterations per time step (normal solid lines, same colours as the centreline plot)
fig = new_fig(17,11);
hold on
for g = 1:length(T5_runs)
    k = T5_runs(g);
    plot(tvec_all{k}(2:end),iters_all{k},'-','Color',ov_col{g},'LineWidth',1.5);
end
hold off; grid on; box on
xlabel('t^*'); ylabel('Gauss–Seidel Iterations per Time Step')
title({'T5: Number of Gauss–Seidel Iterations','per Time Step Against t^*'})
legend(Ome_name,'Location','northeast')
save_fig(fig,output_folder,'Task 5 - Gauss-Seidel Iterations per Time Step',12)

% Task 5: total iterations, computational time and difference from Ome = 1.0
k1 = T5_runs(1);
jc = runs(k1,2)/2 + 1;
C1 = C_all{k1,1}(jc,:);
fprintf('\nTask 5:  Ome   total iterations   comp time (s)   difference from Ome = 1.0\n')
for g = 1:length(T5_runs)
    k    = T5_runs(g);
    diff = sum(abs(C_all{k,1}(jc,:) - C1))/sum(abs(C1))*100;
    fprintf('         %3.1f   %14d   %13.2f   %10.4f %%\n',runs(k,5),iter_all(k),time_all(k),diff)
end

% Task 6: centreline and lower wall profiles (overlap line styles)
% rows: (grid, location), columns: t = 0.25 and t = 1.0
% the x* label is put on the bottom-row graphs so that it sits above the legend
wall_name = {'Task 1: ghost node, 1st order','Option 1: ghost node, 2nd order','Option 2: wall node, 1st order'};
wall_leg  = {'Task 1 (ghost, 1st)','Option 1 (ghost, 2nd)','Option 2 (wall, 1st)'};   % short names for legends
j_plot    = [1 3];
place     = {'Centreline','Lower Wall'};
fig = new_fig(17,20);
tl = tiledlayout(2*size(T6_runs,1),length(j_plot),'TileSpacing','compact','Padding','compact');
for g = 1:size(T6_runs,1)
    for p = 1:2
        for j = 1:length(j_plot)
            ax = nexttile;
            hold on
            for b = 1:3
                k = T6_runs(g,b);
                if p == 1
                    row = runs(k,2)/2 + 1;      % centreline
                else
                    row = 1;                    % lower wall
                end
                plot(x_all{k},C_all{k,j_plot(j)}(row,:),'Color',ov_col{b},'LineStyle',ov_sty{b},'LineWidth',ov_lw(b));
            end
            hold off; grid on; box on
            title(sprintf('%d \\times %d, %s, t^* = %.2f',runs(k,1),runs(k,2),place{p},t_out(j_plot(j))))
            if g == size(T6_runs,1) && p == 2   % bottom row of graphs
                xlabel(ax,'x^*')
            end
        end
    end
end
lgd = legend(wall_leg,'NumColumns',3); lgd.Layout.Tile = 'south';
title(tl,{'T6: Centreline and Lower Wall Profiles','for Varying Wall Conditions'})
ylabel(tl,'C^*')
save_fig(fig,output_folder,'Task 6 - Centreline and Lower Wall Concentration Profiles',10)

% Task 6: fraction of solute remaining (solid lines, same colours as the T6 centreline plots)
fig = new_fig(17,10);
tl = tiledlayout(1,size(T6_runs,1),'TileSpacing','compact','Padding','compact');
for g = 1:size(T6_runs,1)
    ax = nexttile;
    hold on
    for b = 1:3
        k = T6_runs(g,b);
        plot(tvec_all{k},mass_all{k}/mass_all{k}(1),'-','Color',ov_col{b},'LineWidth',1.5);
    end
    hold off; grid on; box on
    ylim([0.6 1.1])                             % same scale on both grids
    title(sprintf('%d \\times %d Grid',runs(T6_runs(g,1),1),runs(T6_runs(g,1),2)))
    xlabel(ax,'t^*')                            % on each graph so it sits above the legend
end
lgd = legend(wall_leg,'NumColumns',3); lgd.Layout.Tile = 'south';
title(tl,{'T6: Fraction of Solute Remaining','for Varying Wall Conditions'})
ylabel(tl,'M^*(t^*) / M^*(0)')
save_fig(fig,output_folder,'Task 6 - Fraction of Solute Remaining for Different Wall Conditions',10)

% Task 6: computational time and solute remaining at t = 1.0
fprintf('\nTask 6:  grid      wall rule                          comp time (s)   M(1)/M(0)\n')
for g = 1:size(T6_runs,1)
    for b = 1:3
        k = T6_runs(g,b);
        fprintf('        %3d x %2d   %-33s   %10.2f   %8.4f\n',runs(k,1),runs(k,2),wall_name{b},time_all(k),mass_all{k}(end)/mass_all{k}(1))
    end
end

% Plotting functions (must stay at the end of the file)

function fig = new_fig(width_cm,height_cm)
    % figure at its final printed size, white even if MATLAB is in dark mode
    % 'Visible','off' means the figure is saved without being shown on screen
    fig = figure('Color','w','Units','centimeters','Position',[1 1 width_cm height_cm],'Visible','off');
    try
        theme(fig,'light')
    catch
    end
end

function contour_panel(x,y,C,lims)
    contourf(x,y,C,linspace(lims(1),lims(2),22),'LineColor','none');
    colormap(gca,jet)
    clim(lims)
end

function save_fig(fig,folder,name,fs)
    font = 'Times New Roman';
    if nargin < 4, fs = 11; end      % tick label text size
    fs_title = fs + 2;               % main titles are bigger than the tick labels
    fs_panel = fs*1.1;               % titles of the individual graphs

    set(findall(fig,'-property','FontName'),'FontName',font)
    set(findall(fig,'-property','FontSize'),'FontSize',fs)

    % axes: bigger bold axis labels (x*, y*, ...), bigger titles, no scientific notation
    for ax = findall(fig,'Type','axes')'
        ax.LabelFontSizeMultiplier = 1.2;
        ax.XLabel.FontWeight = 'bold';
        ax.YLabel.FontWeight = 'bold';
        ax.TitleFontWeight = 'bold';
        if isa(ax.Parent,'matlab.graphics.layout.TiledChartLayout')
            ax.TitleFontSizeMultiplier = fs_panel/fs;        % titles of the tiles
        else
            ax.TitleFontSizeMultiplier = fs_title/fs;        % title of a single plot
        end
        rulers = [ax.XAxis; ax.YAxis];
        scales = {ax.XScale, ax.YScale};
        for a = 1:2
            if strcmp(scales{a},'linear')
                rulers(a).Exponent = 0;
            else
                rulers(a).TickLabelFormat = '%g';
            end
        end
    end

    % colour bars
    for cb = findall(fig,'Type','colorbar')'
        cb.Ruler.Exponent = 0;
        cb.Label.FontName = font;
        cb.Label.FontSize = fs*1.2;
        cb.Label.FontWeight = 'bold';
    end

    % shared x* and y* labels and title of the tiled layouts (title centred)
    for tl = findall(fig,'Type','tiledlayout')'
        set([tl.XLabel tl.YLabel],'FontName',font,'FontSize',fs*1.2,'FontWeight','bold')
        set(tl.Title,'FontName',font,'FontSize',fs_title,'FontWeight','bold','HorizontalAlignment','center')
    end

    drawnow
    exportgraphics(fig,fullfile(folder,[name '.png']),'Resolution',600,'BackgroundColor','white')
    fprintf('Saved: %s\n',name)
    close(fig)
end