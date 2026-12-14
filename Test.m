%dimensionless x and y lengths with nodes amount
xl=5 ;
yl=1 ;
nx=50 ;
ny=10 ;
nxx=nx+1 ;
nyy=ny+1 ;
ntx=linspace(0,xl,nxx);          
nty=linspace(-yl/2,yl/2,nyy);
solving=nxx*nyy
% peclet number, time step, tolerance, relaxation

Pe=1 ;
dt=0.005 ;
tol=1e-06 ;
rel=1 ;
ic=[nxx,nyy];
%inner nodes

%outlet nodes