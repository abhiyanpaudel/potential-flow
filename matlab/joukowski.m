function [Z,F,q,Gamma] = joukowski(z,U,alpha,z0,b)
% q = u - i*v in the mapped plane. The circle passes through z = b.
if nargin < 5, b = 1; end
validateattributes(U,{'numeric'},{'real','scalar','positive','finite'})
validateattributes(alpha,{'numeric'},{'real','scalar','finite'})
validateattributes(b,{'numeric'},{'real','scalar','positive','finite'})
validateattributes(z0,{'numeric'},{'scalar','finite'})
if real(z0) >= 0, error('Choose a center to the left of the imaginary axis.'), end

s_te = b-z0;
R = abs(s_te);
a = alpha*pi/180;
Gamma = 4*pi*U*R*sin(a-angle(s_te));
z(abs(z-z0)<R*(1-1e-12)) = NaN;
s = z-z0;
Z = z + b^2./z;
F = U*(exp(-1i*a)*s + exp(1i*a)*R^2./s) + 1i*Gamma/(2*pi)*log(s/R);

% Cancel the common factor (z-b) before evaluating at the trailing edge.
s2 = -R^2*exp(2i*a)/s_te;
q = U*exp(-1i*a)*(s-s2).*(z./s).^2./(z+b);
end
