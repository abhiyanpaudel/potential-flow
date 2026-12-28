function [phi,psi,u,v] = flowfield(x,y,U,alpha,sources,vortices,doublets)
% Rows are [x0 y0 Q], [x0 y0 Gamma] and [x0 y0 mu beta]. Angles in degrees.
if nargin < 5, sources = []; end
if nargin < 6, vortices = []; end
if nargin < 7, doublets = []; end
validateattributes(U,{'numeric'},{'real','scalar','finite','nonnegative'})
validateattributes(alpha,{'numeric'},{'real','scalar','finite'})
check_rows(sources,3)
check_rows(vortices,3)
check_rows(doublets,4)

u = U*cosd(alpha) + zeros(size(x+y));
v = U*sind(alpha) + zeros(size(x+y));
phi = u.*x + v.*y;
psi = u.*y - v.*x;

for i = 1:size(sources,1)
    Q = sources(i,3);
    if Q == 0, continue, end
    [X,Y,r2] = local(x,y,sources(i,:));
    phi = phi + Q/(4*pi)*log(r2);
    psi = psi + Q/(2*pi)*atan2(Y,X);
    u = u + Q/(2*pi)*X./r2;
    v = v + Q/(2*pi)*Y./r2;
end

for i = 1:size(vortices,1)
    Gamma = vortices(i,3);
    if Gamma == 0, continue, end
    [X,Y,r2] = local(x,y,vortices(i,:));
    phi = phi - Gamma/(2*pi)*atan2(Y,X);
    psi = psi + Gamma/(4*pi)*log(r2);
    u = u + Gamma/(2*pi)*Y./r2;
    v = v - Gamma/(2*pi)*X./r2;
end

for i = 1:size(doublets,1)
    mu = doublets(i,3);
    if mu == 0, continue, end
    [X,Y,r2] = local(x,y,doublets(i,:));
    a = cosd(doublets(i,4));
    b = sind(doublets(i,4));
    s = a*X + b*Y;
    phi = phi + mu/(2*pi)*s./r2;
    psi = psi - mu/(2*pi)*(a*Y-b*X)./r2;
    u = u + mu/(2*pi)*(a-2*s.*X./r2)./r2;
    v = v + mu/(2*pi)*(b-2*s.*Y./r2)./r2;
end
end

function [X,Y,r2] = local(x,y,row)
X = x-row(1) + zeros(size(x+y));
Y = y-row(2) + zeros(size(x+y));
r2 = X.^2 + Y.^2;
X(r2==0) = NaN;
Y(r2==0) = NaN;
r2(r2==0) = NaN;
end

function check_rows(A,n)
if ~isempty(A) && (~isnumeric(A) || ~isreal(A) || ~ismatrix(A) || size(A,2)~=n || any(~isfinite(A(:))))
    error('Expected finite real rows of length %d.',n)
end
end
