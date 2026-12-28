clear
close all

[x,y] = meshgrid(-4:0.025:4,-2.5:0.025:2.5);
U = 1;

figure
subplot(2,2,1)
[~,~,u,v] = flowfield(x,y,U,0,[-1 0 3; 1 0 -3]);
streamslice(x,y,u,v)
axis equal tight
title('Rankine oval')

subplot(2,2,2)
[~,~,u,v] = flowfield(x,y,0,0,[0 0 -2],[0 0 5]);
streamslice(x,y,u,v)
axis equal tight
title('Sink and vortex')

for k = 1:2
    Gamma = (k-1)*5*pi;
    subplot(2,2,2+k)
    [~,psi,~,~] = cylinder_flow(x,y,U,1,Gamma);
    contour(x,y,psi,-6:0.15:6,'k')
    hold on
    theta = linspace(0,2*pi,361);
    plot(cos(theta),sin(theta),'k')
    axis equal tight
    title(sprintf('Cylinder, Gamma = %.2f',Gamma))
end

figure
z0 = -0.10+0.08i;
z = z0 + abs(1-z0)*exp(1i*theta);
[Z,~,q] = joukowski(z,U,4,z0);
subplot(2,1,1)
plot(real(Z),1-abs(q/U).^2,'k')
set(gca,'YDir','reverse')
ylabel('C_p')
subplot(2,1,2)
plot(real(Z),imag(Z),'k')
axis equal
xlabel('x')
ylabel('y')
