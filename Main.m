Nx = 50;
Ny = 10;

Lx = 5;
Ly = 1;

hx = Lx/Nx;
hy = Ly/Ny;

Pe = 1;
dt = 0.005;
t_end = 1;

Nt = t_end/dt;

x = linspace(0,Lx, Nx + 1);
y = linspace(-0.5, 0.5, Ny + 1);

[X,Y] = meshgrid(x,y);

u = (3/2)*Pe*(1 - 4*y.^2);

figure;

plot(u,y,'Linewidth',2);

xlabel('Dimensionless velocity, u^*');
ylabel('Dimensionless position, y^*');

title('Poiseuille Velocity Profile');

grid on;


R = 0.2;
xc = 0.9;
yc = 0;

radial_distance = sqrt((X-xc).^2 + (Y-yc).^2);

C = zeros(Ny + 1, Nx + 1);

inside = radial_distance <= R;

C(inside) = 0.5*(1 + cos(pi * radial_distance(inside) / R));

C(:,1) = 0;

figure;

contour(X,Y,C);

colorbar;

xlabel('Dimensionless x^*');
ylabel('Dimensionless y^*');

title('Initial Solute Concentration');

axis equal tight;
colormap(jet);

r = dt/hx^2;
a = u*dt/(2*hx);

omega = 1;
tolerance = 1e-6;
maxIter = 10000;

iteration_count = zeros(Nt,1);

time = 0;

for n = 1:Nt
    
    C_old = C;
    C_new = C_old;

    C_new(:,1) = 0;

    error = 1;
    k = 0;

    while error > tolerance && k < maxIter

        k = k + 1;

        C_previous = C_new;

        for j = 2:Ny

            for i = 2:Nx

                C_calculated = (C_old(j,i)+(r-a(j))*C_new(j,i+1)+(r+a(j))*C_new(j,i-1)+r*C_new(j+1,i)+r*C_new(j-1,i))/(1+4*r);
                
                C_new(j,i) = omega * C_calculated + (1-omega)*C_previous(j,i);

            end

        end

        for i = 2:Nx

            j = 1;

            C_calculated = (C_old(j,i)+(r-a(j))*C_new(j,i+1)+(r+a(j))*C_new(j,i-1)+r*C_new(j+1,i))/(1+3*r);

            C_new(j,i) = omega*C_calculated + (1-omega)*C_previous(j,i);
        end

        for i = 2:Nx

            j = Ny + 1;

            C_calculated = (C_old(j,i)+(r-a(j))*C_new(j,i+1)+(r+a(j))*C_new(j,i-1)+ r*C_new(j-1,i))/(1+3*r);

            C_new(j,i) = omega*C_calculated+(1-omega)*C_previous(j,i);
        end

        i = Nx + 1;

        for j = 2:Ny

            C_calculated = (C_old(j,i)+(r+a(j))*C_new(j,i-1)+r*C_new(j+1,i)+r*C_new(j-1,i))/(1+3*r+a(j));

            C_new(j,i) = omega*C_calculated+(1-omega)*C_previous(j,i);

        end

        i = Nx + 1;
        j = 1;

        C_calculated = (C_old(j,i)+(r+a(j))*C_new(j,i-1)+r*C_new(j+1,i))/(1+2*r+a(j));

        C_new(j,i) = omega*C_calculated+(1-omega)*C_previous(j,i);

        j = Ny + 1;

        C_calculated = (C_old(j,i)+(r+a(j))*C_new(j,i-1)+r*C_new(j-1,i))/(1+2*r+a(j));

        C_new(j,i) = omega*C_calculated+(1-omega)*C_previous(j,i);

        C_new(:,1) = 0;

        error = max(abs(C_new(:) - C_previous(:))) / max(abs(C_new(:)));
        
        %if mod(k,10) == 0
        %    fprintf('Iteration %d: Error = %.8e\n',k,error);
        %end
    end    

    iteration_count(n) = k;

    C = C_new;

    time = time + dt;

    
end

fprintf('\nSimulation completed.\n');
fprintf('Final time: %.4f\n',time);
fprintf('Average Gauss-Seidel iterations: %.2f\n', mean(iteration_count));
fprintf('Maximum Gauss-Seidel iterations: %d\n', max(iteration_count));

figure;

contourf(X,Y,C,500,'LineColor','none');

colorbar;

xlabel('Dimensionless x^*');
ylabel('Dimensionless y^*');

title('Solute Concentration at t^* = 1');

axis equal tight;
colormap(jet);