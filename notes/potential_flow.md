# Two-dimensional potential flow

These notes follow the revised [MATLAB](../matlab/flowfield.m) and [Python](../python/potential_flow/flow.py) versions of my potential flow exercises. Each example assumes steady, incompressible, inviscid flow, irrotational away from the singularities.

## Elementary flows

Add the velocity potentials $\phi$ and stream functions $\psi$, or add their velocity components directly.

$$
u=\frac{\partial\phi}{\partial x}=\frac{\partial\psi}{\partial y},
\qquad
v=\frac{\partial\phi}{\partial y}=-\frac{\partial\psi}{\partial x}.
$$

Write $X=x-x_0$, $Y=y-y_0$, $r^2=X^2+Y^2$ and $\theta=\operatorname{atan2}(Y,X)$. The code takes $\alpha$ and $\beta$ in degrees. Use radians throughout the equations below. Logarithms use a unit reference length.

| Element | Input | $\phi$ | $\psi$ |
|---|---|---|---|
| Uniform | $U,\alpha$ | $U(x\cos\alpha+y\sin\alpha)$ | $U(y\cos\alpha-x\sin\alpha)$ |
| Source or sink | $x_0,y_0,Q$ | $Q\ln r/(2\pi)$ | $Q\theta/(2\pi)$ |
| Vortex | $x_0,y_0,\Gamma$ | $-\Gamma\theta/(2\pi)$ | $\Gamma\ln r/(2\pi)$ |
| Doublet | $x_0,y_0,\mu,\beta$ | $\mu(X\cos\beta+Y\sin\beta)/(2\pi r^2)$ | $-\mu(Y\cos\beta-X\sin\beta)/(2\pi r^2)$ |

$Q>0$ gives a source and $Q<0$ gives a sink. Positive $\Gamma$ is clockwise. Both implementations return NaN at active singularities. The angle jumps across its branch cut, which can introduce false contour lines. Trace the velocity field to avoid them.

See Anderson, [*Fundamentals of Aerodynamics*](https://books.google.com/books/about/Fundamentals_of_Aerodynamics.html?id=_7VLjwEACAAJ), 6th ed., ch. 3, p. 310. For a doublet with $\beta=0$, the sign here matches the cylinder construction in Katz & Plotkin, [*Low-Speed Aerodynamics*](https://doi.org/10.1017/CBO9780511810329.005), 2nd ed., §3.11. In their vector convention, Eq. (3.66), this corresponds to a doublet vector $(-\mu,0)$.

## Source and vortex at the same point

With no freestream, superposition gives

$$
(u,v)=\frac{Q(X,Y)+\Gamma(Y,-X)}{2\pi r^2},
\qquad
v_r=\frac{Q}{2\pi r},\quad v_\theta=-\frac{\Gamma}{2\pi r}.
$$

Try $Q=2$ and $\Gamma=7$ in the [notebook](../notebooks/potential_flow.ipynb). The fluid spirals outward. Changing the sign of $Q$ reverses the radial motion while preserving the sense of rotation.

The same point potentials enter my panel-method notes. In [*Source Panel Method*, Eq. (1), p. 1](https://github.com/abhiyanpaudel/panel-methods/blob/651e80efef82b8f50965a262c67a062b7a9eadce/notes/source_panel_method.pdf#page=1), the elemental source strength is $dQ=\lambda\,ds$. In [*Combination of Source and Vortex Panels*, Eq. (2.1), p. 2](https://github.com/abhiyanpaudel/panel-methods/blob/651e80efef82b8f50965a262c67a062b7a9eadce/notes/source_vortex_combination.pdf#page=2), $d\Gamma=\gamma\,ds$ contributes the negative angle term. The [airfoil solver](https://github.com/abhiyanpaudel/panel-methods/blob/651e80efef82b8f50965a262c67a062b7a9eadce/matlab/source_vortex_combination/source_vortex_combination.m#L123-L151) solves for the panel source strengths and a common vortex sheet strength.

## Rankine oval

Place a source of strength $Q>0$ at $(-a,0)$ and a sink of strength $-Q$ at $(a,0)$ in a stream of speed $U>0$ along $+x$. The dividing streamline passes through two stagnation points on the x-axis.

$$
x_s=\pm\sqrt{a^2+\frac{Qa}{\pi U}}.
$$

See Katz & Plotkin, [§3.10, pp. 60–62, Eqs. (3.88)–(3.92)](https://doi.org/10.1017/CBO9780511810329.005). Their half-spacing $x_0$ is $a$ here.

## Circular cylinder

Align the doublet with the freestream and set $\mu=2\pi U R^2$. Adding a vortex at the center preserves zero normal velocity on the circle of radius $R$. The surface velocity and pressure coefficient are

$$
v_\theta(R)=-2U\sin(\theta-\alpha)-\frac{\Gamma}{2\pi R},
\qquad C_p=1-\frac{v_\theta^2}{U^2}.
$$

Surface stagnation requires $|\Gamma|\leq 4\pi UR$. In the lifting-cylinder example $U=R=1$, $\Gamma=5\pi$ and $\alpha=0$. The exterior stagnation point is at $(0,-2)$.

See Katz & Plotkin, [§3.11, Eqs. (3.93)–(3.100)](https://doi.org/10.1017/CBO9780511810329.005), and Anderson, Fig. 3.33 and Eqs. (3.123)–(3.125), pp. 271–272.

### Lift versus flow angle

A circle has no preferred chord direction. Here $\alpha$ measures the freestream direction from $+x$. Resolve the pressure force perpendicular to the freestream, using the diameter $2R$ as reference length.

$$
c_l=-\frac12\int_0^{2\pi} C_p(\theta)\sin(\theta-\alpha)\,d\theta
=\frac{\Gamma}{UR},\qquad c_d=0.
$$

For fixed $U$, $R$ and $\Gamma$, the lift vector rotates with the flow and the **lift curve is horizontal**. Its slope is zero. Without circulation, $c_l=0$ at every angle. The [notebook](../notebooks/potential_flow.ipynb) compares the closed form with pressure integration over the full angular sweep. This ideal model excludes viscous separation and vortex shedding.

See Anderson, Eq. (3.140), p. 311 (summary), and Katz & Plotkin, [§6.4, p. 128](https://doi.org/10.1017/CBO9780511810329.008), for lift per unit span $L'=\rho U\Gamma$.

## Joukowski transformation

Let $s=z-z_0$. Choose $b>0$, a center with $\operatorname{Re}(z_0)<0$ and $R=|b-z_0|$. The circle passes through $z=b$, which maps to the trailing edge.

$$
Z=z+\frac{b^2}{z},\qquad
F=U\left(e^{-i\alpha}s+e^{i\alpha}\frac{R^2}{s}\right)
+\frac{i\Gamma}{2\pi}\log(s/R).
$$

The mapped airfoil has a sharp trailing edge. The Kutta condition now selects an angle-dependent circulation,

$$
\Gamma(\alpha)=4\pi UR\sin\big(\alpha-\arg(b-z_0)\big).
$$

The [MATLAB](../matlab/joukowski.m) and [Python](../python/potential_flow/joukowski.py) functions cancel the common factor $z-b$ in $(dF/dz)/(dZ/dz)$ before evaluating $u-iv$ at the trailing edge.

See Katz & Plotkin, [§6.5, pp. 128–130, Eqs. (6.23)–(6.32)](https://doi.org/10.1017/CBO9780511810329.008). Their $C/4$ is $b$ here.

## Further reading

- [Intermediate Fluid Mechanics, chapter 5, Oregon State University](https://open.oregonstate.education/intermediate-fluid-mechanics/chapter/potential-flows/)
- [Joukowski Airfoils, Christopher E. Brennen, Caltech](https://brennen.caltech.edu/fluidbook/basicfluiddynamics/potentialflow/Complexvariables/joukowskiairfoils.pdf)
