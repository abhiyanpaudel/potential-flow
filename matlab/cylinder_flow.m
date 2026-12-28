function [phi,psi,u,v] = cylinder_flow(x,y,U,R,Gamma,alpha)
if nargin < 6, alpha = 0; end
if nargin < 5, Gamma = 0; end
validateattributes(R,{'numeric'},{'real','scalar','positive','finite'})
validateattributes(U,{'numeric'},{'real','scalar','positive','finite'})
mu = 2*pi*U*R^2;
[phi,psi,u,v] = flowfield(x,y,U,alpha,[],[0 0 Gamma],[0 0 mu alpha]);
inside = hypot(x,y) < R*(1-1e-12);
phi(inside) = NaN;
psi(inside) = NaN;
u(inside) = NaN;
v(inside) = NaN;
end
