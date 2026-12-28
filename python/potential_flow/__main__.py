import numpy as np
import matplotlib.pyplot as plt

from . import cylinder, flowfield, joukowski


def main():
    x, y = np.meshgrid(np.linspace(-4, 4, 321), np.linspace(-2.5, 2.5, 201))
    U = 1.
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")

    _, _, u, v = flowfield(x, y, U, 0, [[-1, 0, 3], [1, 0, -3]])
    axes[0, 0].streamplot(x, y, u, v)
    axes[0, 0].set_title("Rankine oval")

    _, _, u, v = flowfield(x, y, 0, 0, [[0, 0, -2]], [[0, 0, 5]])
    axes[0, 1].streamplot(x, y, u, v)
    axes[0, 1].set_title("Sink and vortex")

    theta = np.linspace(0, 2*np.pi, 361)
    for ax, Gamma in zip(axes[1], [0, 5*np.pi]):
        _, psi, _, _ = cylinder(x, y, U, 1, Gamma)
        ax.contour(x, y, psi, np.arange(-6, 6.01, .15), colors="k", linewidths=.7)
        ax.plot(np.cos(theta), np.sin(theta), "k")
        ax.set_title(f"Cylinder, Gamma = {Gamma:.2f}")
    for ax in axes.flat:
        ax.set_aspect("equal")

    z0 = -.10 + .08j
    z = z0 + abs(1-z0)*np.exp(1j*theta)
    Z, _, q, _ = joukowski(z, U, 4, z0)
    fig, (pressure, foil) = plt.subplots(2, 1, sharex=True)
    pressure.plot(Z.real, 1 - abs(q/U)**2, "k")
    pressure.invert_yaxis()
    pressure.set_ylabel(r"$C_p$")
    foil.plot(Z.real, Z.imag, "k")
    foil.set_aspect("equal")
    foil.set(xlabel="x", ylabel="y")
    plt.show()


if __name__ == "__main__":
    main()
