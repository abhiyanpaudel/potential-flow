# Two-dimensional potential flow

For steady, incompressible, inviscid flow, the elementary solutions below are irrotational away from their singularities. Add their velocity potentials $\phi$ and stream functions $\psi$, or add the velocity components directly.

$$
u=\frac{\partial\phi}{\partial x}=\frac{\partial\psi}{\partial y},
\qquad
v=\frac{\partial\phi}{\partial y}=-\frac{\partial\psi}{\partial x}.
$$

Write $X=x-x_0$, $Y=y-y_0$, $r^2=X^2+Y^2$ and $\theta=\operatorname{atan2}(Y,X)$. Distances in the logarithms are relative to a unit reference length. The input angles $\alpha$ and $\beta$ are in degrees. The polar angle $\theta$ is in radians.

| Element | Input | $\phi$ | $\psi$ |
|---|---|---|---|
| Uniform | $U,\alpha$ | $U(x\cos\alpha+y\sin\alpha)$ | $U(y\cos\alpha-x\sin\alpha)$ |
| Source or sink | $x_0,y_0,Q$ | $Q\ln r/(2\pi)$ | $Q\theta/(2\pi)$ |
| Vortex | $x_0,y_0,\Gamma$ | $-\Gamma\theta/(2\pi)$ | $\Gamma\ln r/(2\pi)$ |
| Doublet | $x_0,y_0,\mu,\beta$ | $\mu(X\cos\beta+Y\sin\beta)/(2\pi r^2)$ | $-\mu(Y\cos\beta-X\sin\beta)/(2\pi r^2)$ |

$Q>0$ is a source and $Q<0$ is a sink. Positive $\Gamma$ gives clockwise motion. Both implementations return NaN at active singularities. The jump in an angle across its branch cut can introduce false contour lines. Trace the velocity field to avoid them.

For a source of strength $Q$ at $(-a,0)$ and a sink of strength $-Q$ at $(a,0)$ in a uniform stream along $+x$, the stagnation points satisfy $x^2=a^2+Qa/(\pi U)$. The dividing streamlines form a Rankine oval.

## Circular cylinder

Align a doublet with the uniform stream and set $\mu=2\pi U R^2$. Adding a vortex at the center preserves zero normal velocity on the circle of radius $R$.

$$
v_\theta(R)=-2U\sin(\theta-\alpha)-\frac{\Gamma}{2\pi R},
\qquad
C_p=1-\frac{v_\theta^2}{U^2}.
$$

Using diameter $2R$ as the reference length gives $c_l=\Gamma/(UR)$ and $c_d=0$. The example with $U=R=1$ and $\Gamma=5\pi$ exceeds the surface stagnation limit $4\pi UR$. One stagnation point is then outside the cylinder. This is an ideal flow model without viscous separation.

## Joukowski transformation

Let $s=z-z_0$. Choose $b>0$, a center with $\operatorname{Re}(z_0)<0$ and $R=|b-z_0|$. The circle passes through $z=b$, which maps to the trailing edge.

$$
Z=z+\frac{b^2}{z},\qquad
F=U\left(e^{-i\alpha}s+e^{i\alpha}\frac{R^2}{s}\right)
+\frac{i\Gamma}{2\pi}\log(s/R).
$$

The Kutta condition gives $\Gamma=4\pi UR\sin(\alpha-\arg(b-z_0))$ with angles in radians in this expression. Cancel the common factor $z-b$ in $(dF/dz)/(dZ/dz)$ before evaluating $u-iv$ at the trailing edge.

## Reading

- [Intermediate Fluid Mechanics, chapter 5, Oregon State University](https://open.oregonstate.education/intermediate-fluid-mechanics/open/download?type=pdf#page=41)
- [Joukowski Airfoils, Christopher E. Brennen, Caltech](https://brennen.caltech.edu/fluidbook/basicfluiddynamics/potentialflow/Complexvariables/joukowskiairfoils.pdf)
