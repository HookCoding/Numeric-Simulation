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

% Relaxation factor study at Pe = 1 (same grid, time step and tolerance)
% Uses the grid, initial condition and settings defined above.
% Initial guess, node ordering and stopping criterion are unchanged.

Pe_om  = 1;
Om_all = [1.0 0.9 0.8];          % relaxation factors
t_cmp  = 0.25;                   % time at which the fields are compared
n_Om   = length(Om_all);
k_cmp  = round(t_cmp/dt);

% Matrix [A] for Pe = 1 (the same for all three relaxation factors)

u = 1.5*Pe_om*(1 - 4*y.^2);
r = dt/dx^2;
c = u*dt/dx;

A    = zeros(N_unknown,5);
B_on = ones(N_unknown,1);
for iy = 2:ny-1                  % inner nodes
    for ix = 2:nx-1
        ic = (iy - 1)*nx + ix;
        A(ic,:) = [-r, -(r + c(iy)/2), 1 + 4*r, -(r - c(iy)/2), -r];
    end
end
for iy = 1:ny                    % inlet: C = 0
    ic = (iy - 1)*nx + 1;
    A(ic,:)  = [0 0 1 0 0];
    B_on(ic) = 0;
end
for iy = 2:ny-1                  % outlet: dC/dx = 0
    ic = (iy - 1)*nx + nx;
    A(ic,:) = [-r, -(r + c(iy)/2), 1 + 4*r - (r - c(iy)/2), 0, -r];
end
for ix = 2:nx-1                  % walls: dC/dy = 0
    A(ix,:)             = [0, -r, 1 + 3*r, -r, -r];
    A((ny-1)*nx + ix,:) = [-r, -r, 1 + 3*r, -r, 0];
end
A(nx,:)    = [0, -r, 1 + 2*r, 0, -r];     % outlet corners
A(ny*nx,:) = [-r, -r, 1 + 2*r, 0, 0];

% Storage

iter_step = zeros(n_Om,nt);      % Gauss-Seidel iterations in each time step
cpu_om    = zeros(1,n_Om);       % time to reach t* = t_end
C_om      = cell(1,n_Om);        % field at t* = t_cmp

for m = 1:n_Om

    Om = Om_all(m);
    C_previous = C_initial;

    tic
    for timestep = 1:nt

        B   = B_on.*C_previous;
        C   = C_previous;        % initial guess: previous time level
        err_GS     = 1;
        iterations = 0;

        while err_GS >= tol
            iterations = iterations + 1;
            C_old = C;

            for iy = 1:ny
                for ix = 1:nx
                    ic = (iy - 1)*nx + ix;
                    sum1 = A(ic,1)*C(max(ic-nx,1)) + A(ic,2)*C(max(ic-1,1));
                    sum2 = A(ic,4)*C(min(ic+1,N_unknown)) + A(ic,5)*C(min(ic+nx,N_unknown));
                    C_GS  = (B(ic) - sum1 - sum2)/A(ic,3);
                    C(ic) = Om*C_GS + (1 - Om)*C(ic);
                end
            end

            err_GS = max(abs(C - C_old))/max(abs(C));
        end

        iter_step(m,timestep) = iterations;

        if timestep == k_cmp
            C_om{m} = reshape(C,nx,ny)';
        end

        C_previous = C;
    end
    cpu_om(m) = toc;
    fprintf('omega = %.1f done in %.1f s\n',Om,cpu_om(m))
end

% Results table (difference is relative to omega = 1.0 along the centreline)

fprintf('\n omega   total iterations   CPU time (s)   peak centreline C*   difference (%%)\n')
ref_line = C_om{1}(iy_mid,:);
for m = 1:n_Om
    line_m = C_om{m}(iy_mid,:);
    diff_m = sum(abs(line_m - ref_line))/sum(abs(ref_line))*100;
    fprintf('%5.1f   %16d   %12.2f   %18.6f   %14.4f\n', ...
            Om_all(m),sum(iter_step(m,:)),cpu_om(m),max(line_m),diff_m)
end

om_labels = cell(1,n_Om);
for m = 1:n_Om
    om_labels{m} = sprintf('\\omega = %.1f',Om_all(m));
end

% Figure 8: contours at t* = 0.25, common colour scale

c_max = max(cellfun(@(F) max(F(:)),C_om));
figure(8)
for m = 1:n_Om
    subplot(n_Om,1,m)
    contourf(x,y,C_om{m},linspace(0,c_max,31),'LineColor','none');
    colormap(jet)
    caxis([0 c_max])
    colorbar
    axis equal tight
    xlabel('x^*')
    ylabel('y^*')
    title(sprintf('C^* at t^* = %.2f, %s',t_cmp,om_labels{m}))
end

% Figure 9: centreline profiles at t* = 0.25

figure(9)
hold on
for m = 1:n_Om
    plot(x,C_om{m}(iy_mid,:),styles{m},'LineWidth',1.5)
end
hold off
grid on
box on
xlabel('x^*')
ylabel('C^* at y^* = 0')
title(sprintf('Centreline profiles at t^* = %.2f, Pe = 1',t_cmp))
legend(om_labels)

% Figure 10: Gauss-Seidel iterations per time step

figure(10)
hold on
for m = 1:n_Om
    plot(t(2:end),iter_step(m,:),styles{m},'LineWidth',1.5)
end
hold off
grid on
box on
xlabel('t^*')
ylabel('Gauss-Seidel iterations per time step')
title('Iterations per time step, Pe = 1')
legend(om_labels)

% Wall boundary condition study at Pe = 1
% Treatment 1 (T1): ghost node, first-order difference: C_ghost = C_wall
% Treatment 2: ghost node, second-order central difference: C_ghost = C_adjacent
% Treatment 3: no ghost node, one-sided difference: C_wall = C_adjacent
% The T1 outlet treatment is used in all three cases. In treatment 3 the two
% outlet corner nodes take the wall condition.
% Uses Lx, Ly, dt, t_end and tol from the top of the script.

Pe_w    = 1;
grids   = [50 10; 200 40];       % [Nx Ny]: original grid and T2 grid
t_w     = [0.25 1.0];            % times for the profiles
w_names = {'T1 ghost (1st order)','Ghost (central)','Direct one-sided'};
w_style = {'-','--','-.'};
n_g = size(grids,1);
n_w = length(w_names);
nt  = round(t_end/dt);
t   = (0:nt)*dt;
k_w = round(t_w/dt);

x_w    = cell(1,n_g);
C_mid  = cell(n_g,n_w);          % centreline values, one row per output time
C_wall = cell(n_g,n_w);          % lower wall values (y = -0.5), one row per time
M_w    = ones(n_g,n_w,nt+1);     % M*(t)/M*(0)
cpu_w  = zeros(n_g,n_w);
it_w   = zeros(n_g,n_w);

for g = 1:n_g

    Nxg = grids(g,1);   Nyg = grids(g,2);
    nxg = Nxg + 1;      nyg = Nyg + 1;
    h   = Lx/Nxg;
    assert(abs(h - Ly/Nyg) < 1e-12, 'Square cells are required')
    x_w{g} = linspace(0,Lx,nxg);
    yg     = linspace(-Ly/2,Ly/2,nyg);
    N      = nxg*nyg;
    mid    = Nyg/2 + 1;

    % Initial condition and trapezoidal weights on this grid
    C0 = zeros(N,1);
    for iy = 1:nyg
        for ix = 1:nxg
            rad = sqrt((x_w{g}(ix) - 0.9)^2 + yg(iy)^2);
            if rad <= 0.2
                C0((iy-1)*nxg + ix) = 0.5*(1 + cos(pi*rad/0.2));
            end
        end
    end
    wx = ones(nxg,1);  wx([1 end]) = 0.5;
    wy = ones(nyg,1);  wy([1 end]) = 0.5;
    Wg = h*h*reshape(wx*wy',N,1);

    r = dt/h^2;
    c = 1.5*Pe_w*(1 - 4*yg.^2)*dt/h;

    for w = 1:n_w

        % Inner, inlet and outlet nodes (identical for all three treatments)
        A    = zeros(N,5);
        B_on = ones(N,1);
        for iy = 2:nyg-1
            for ix = 2:nxg-1
                A((iy-1)*nxg + ix,:) = [-r, -(r + c(iy)/2), 1 + 4*r, -(r - c(iy)/2), -r];
            end
            A((iy-1)*nxg + nxg,:) = [-r, -(r + c(iy)/2), 1 + 4*r - (r - c(iy)/2), 0, -r];
        end
        for iy = 1:nyg
            ic = (iy-1)*nxg + 1;
            A(ic,:)  = [0 0 1 0 0];
            B_on(ic) = 0;
        end

        % Wall nodes (u = 0). Lower wall: ic = ix. Upper wall: ic = top + ix.
        top = (nyg-1)*nxg;
        for ix = 2:nxg
            east = -r;   diag_add = 0;
            if ix == nxg                 % outlet corner: east ghost node
                east = 0;    diag_add = -r;
            end
            switch w
                case 1                   % C_ghost = C_wall
                    A(ix,:)       = [0, -r, 1 + 3*r + diag_add, east, -r];
                    A(top + ix,:) = [-r, -r, 1 + 3*r + diag_add, east, 0];
                case 2                   % C_ghost = C_adjacent
                    A(ix,:)       = [0, -r, 1 + 4*r + diag_add, east, -2*r];
                    A(top + ix,:) = [-2*r, -r, 1 + 4*r + diag_add, east, 0];
                case 3                   % C_wall - C_adjacent = 0
                    A(ix,:)       = [0, 0, 1, 0, -1];
                    A(top + ix,:) = [-1, 0, 1, 0, 0];
                    B_on([ix, top + ix]) = 0;
            end
        end

        % Time loop
        C_previous = C0;
        C_mid{g,w}  = zeros(length(t_w),nxg);
        C_wall{g,w} = zeros(length(t_w),nxg);
        M0 = sum(Wg.*C0);

        tic
        for timestep = 1:nt

            B   = B_on.*C_previous;
            C   = C_previous;
            err_GS = 1;

            while err_GS >= tol
                it_w(g,w) = it_w(g,w) + 1;
                C_old = C;

                for iy = 1:nyg
                    for ix = 1:nxg
                        ic = (iy - 1)*nxg + ix;
                        sum1 = A(ic,1)*C(max(ic-nxg,1)) + A(ic,2)*C(max(ic-1,1));
                        sum2 = A(ic,4)*C(min(ic+1,N)) + A(ic,5)*C(min(ic+nxg,N));
                        C(ic) = (B(ic) - sum1 - sum2)/A(ic,3);
                    end
                end

                err_GS = max(abs(C - C_old))/max(abs(C));
            end

            M_w(g,w,timestep+1) = sum(Wg.*C)/M0;
            for k = 1:length(t_w)
                if timestep == k_w(k)
                    F = reshape(C,nxg,nyg)';
                    C_mid{g,w}(k,:)  = F(mid,:);
                    C_wall{g,w}(k,:) = F(1,:);
                end
            end

            C_previous = C;
        end
        cpu_w(g,w) = toc;
        fprintf('%d x %d, %s done in %.1f s\n',Nxg,Nyg,w_names{w},cpu_w(g,w))
    end
end

% Results table. Differences are relative to the central-difference treatment.

rel = @(a,b) 100*sum(abs(a - b))/sum(abs(b));
for g = 1:n_g
    fprintf('\nGrid %d x %d\n',grids(g,1),grids(g,2))
    fprintf('%-22s %9s %8s %8s %8s %8s %9s %9s %8s\n','treatment', ...
            'mid.25','wall.25','mid 1.0','wall1.0','M .25','M 1.0','GS iter','CPU (s)')
    for w = 1:n_w
        fprintf('%-22s %8.3f%% %7.3f%% %7.3f%% %7.3f%% %8.4f %9.4f %9d %8.2f\n',w_names{w}, ...
                rel(C_mid{g,w}(1,:),C_mid{g,2}(1,:)), rel(C_wall{g,w}(1,:),C_wall{g,2}(1,:)), ...
                rel(C_mid{g,w}(2,:),C_mid{g,2}(2,:)), rel(C_wall{g,w}(2,:),C_wall{g,2}(2,:)), ...
                M_w(g,w,k_w(1)+1), M_w(g,w,end), it_w(g,w), cpu_w(g,w))
    end
end

% Figures 11 and 12: centreline and wall profiles, one figure per grid

for g = 1:n_g
    figure(10 + g)
    set(gcf,'Position',[100 100 1200 800])
    for k = 1:length(t_w)
        subplot(2,2,k)
        hold on
        for w = 1:n_w
            plot(x_w{g},C_mid{g,w}(k,:),w_style{w},'LineWidth',1.5)
        end
        hold off; grid on; box on
        xlabel('x^*'); ylabel('C^*')
        title(sprintf('Centreline, t^* = %.2f, %d x %d',t_w(k),grids(g,1),grids(g,2)))
        legend(w_names,'Location','northeast')

        subplot(2,2,k+2)
        hold on
        for w = 1:n_w
            plot(x_w{g},C_wall{g,w}(k,:),w_style{w},'LineWidth',1.5)
        end
        hold off; grid on; box on
        xlabel('x^*'); ylabel('C^*')
        title(sprintf('Lower wall, t^* = %.2f, %d x %d',t_w(k),grids(g,1),grids(g,2)))
        legend(w_names,'Location','northeast')
    end
end

% Figures 13 and 14: fraction of solute remaining, one figure per grid

for g = 1:n_g
    figure(12 + g)
    hold on
    for w = 1:n_w
        plot(t,squeeze(M_w(g,w,:)),w_style{w},'LineWidth',1.5)
    end
    hold off; grid on; box on
    xlabel('t^*'); ylabel('M^*(t^*) / M^*(0)')
    title(sprintf('Fraction of solute remaining, %d x %d',grids(g,1),grids(g,2)))
    legend(w_names)
end

% Figure 15: computational times

figure(15)
bar(cpu_w')
set(gca,'XTickLabel',w_names)
ylabel('Computational time to t^* = 1.0 (s)')
legend(sprintf('%d x %d',grids(1,:)),sprintf('%d x %d',grids(2,:)),'Location','northwest')
grid on