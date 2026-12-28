theta = (0:719)*pi/360;
x = cos(theta);
y = sin(theta);
[~,~,u,v] = flowfield(x,y,0,0,[0 0 -3],[0 0 5]);
assert(max(abs(2*pi*(u.*x+v.*y)+3)) < 1e-12)
assert(max(abs(2*pi*(u.*y-v.*x)-5)) < 1e-12)

U = 1.8;
R = 0.7;
for Gamma = [-4 0 4]
    [~,psi,u,v] = cylinder_flow(R*x,R*y,U,R,Gamma);
    assert(max(abs(psi-psi(1))) < 1e-12)
    assert(max(abs(x.*u+y.*v)) < 1e-12)
    cp = 1-(u.^2+v.^2)/U^2;
    assert(abs(-pi*mean(cp.*y)-Gamma/(U*R)) < 1e-12)
    assert(abs(pi*mean(cp.*x)) < 1e-12)
end

z0 = -0.1+0.08i;
z = z0+(1-z0)*exp(1i*theta);
[Z,F,q] = joukowski(z,1,4,z0);
assert(abs(Z(1)-2) < 1e-12)
assert(max(abs(imag(F))) < 1e-12)
assert(all(isfinite(q)))
disp('Potential flow checks passed.')
