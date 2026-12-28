import numpy as np

pi = np.pi


def _rows(data, n):
    rows = np.asarray(data, dtype=float)
    if not rows.size:
        return ()
    rows = np.atleast_2d(rows)
    if rows.ndim != 2 or rows.shape[1] != n or not np.isfinite(rows).all():
        raise ValueError(f"Expected finite real rows of length {n}.")
    return rows


def _local(x, y, row):
    X, Y = x - row[0], y - row[1]
    r2 = X**2 + Y**2
    return tuple(np.where(r2 == 0, np.nan, f) for f in (X, Y, r2))


def flowfield(x, y, U=1., alpha=0., sources=(), vortices=(), doublets=()):
    """Return phi, psi, u, v. Angles in degrees, positive circulation clockwise."""
    if not np.isfinite(U) or U < 0 or not np.isfinite(alpha):
        raise ValueError("Use a nonnegative speed and finite angle.")
    x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
    u = np.full(x.shape, U * np.cos(np.deg2rad(alpha)))
    v = np.full(y.shape, U * np.sin(np.deg2rad(alpha)))
    phi = u*x + v*y
    psi = u*y - v*x

    for row in _rows(sources, 3):
        Q = row[2]
        if Q == 0:
            continue
        X, Y, r2 = _local(x, y, row)
        phi = phi + Q/(4*pi) * np.log(r2)
        psi = psi + Q/(2*pi) * np.arctan2(Y, X)
        u = u + Q/(2*pi) * X/r2
        v = v + Q/(2*pi) * Y/r2

    for row in _rows(vortices, 3):
        Gamma = row[2]
        if Gamma == 0:
            continue
        X, Y, r2 = _local(x, y, row)
        phi = phi - Gamma/(2*pi) * np.arctan2(Y, X)
        psi = psi + Gamma/(4*pi) * np.log(r2)
        u = u + Gamma/(2*pi) * Y/r2
        v = v - Gamma/(2*pi) * X/r2

    for row in _rows(doublets, 4):
        mu, beta = row[2:]
        if mu == 0:
            continue
        X, Y, r2 = _local(x, y, row)
        a, b = np.cos(np.deg2rad(beta)), np.sin(np.deg2rad(beta))
        s = a*X + b*Y
        phi = phi + mu/(2*pi) * s/r2
        psi = psi - mu/(2*pi) * (a*Y - b*X)/r2
        u = u + mu/(2*pi) * (a - 2*s*X/r2)/r2
        v = v + mu/(2*pi) * (b - 2*s*Y/r2)/r2

    return phi, psi, u, v


def cylinder(x, y, U=1., R=1., Gamma=0., alpha=0.):
    """Exterior of a circular cylinder centered at the origin."""
    if not np.isfinite(R) or R <= 0 or U <= 0:
        raise ValueError("Use a positive radius and freestream speed.")
    mu = 2*pi*U*R**2
    field = flowfield(x, y, U, alpha, vortices=[0, 0, Gamma],
                      doublets=[0, 0, mu, alpha])
    inside = np.hypot(x, y) < R*(1 - 1e-12)
    return tuple(np.where(inside, np.nan, f) for f in field)
