clear;
clc ;

%dimensionless x and y lengths with nodes amount
xl=5 ;
yl=1 ;
nx=50 ;
ny=10 ;
dx=0.1 ;
dy=0.1 ;
nxx=nx+1 ;
nyy=ny+1 ;
x=linspace(0,xl,nxx);          
y=linspace(-yl/2,yl/2,nyy);
solving=nxx*nyy
% peclet number, time step, tolerance, relaxation

Pe=1 ;
dt=0.005 ;
tol=1e-06 ;
rel=1 ;
ic=[nxx,nyy];
u = 1.5*Pe*(1 - 4*y.^2);         % Poiseuille profile; u = 0 at the walls
r = dt/dx^2;                     % diffusion number
c = u*dt/dx;

%inner nodes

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

%dicheman condition x*=0
for iy = 1:nx
    ic = (iy - 1)*nx + ix;
    A(ic,3)  = 1;                            % C(i,j) = 0
    B_on(ic) = 0; 
end
