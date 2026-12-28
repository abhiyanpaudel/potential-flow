import numpy as np


def joukowski(z, U, alpha, z0, b=1.):
    """Map the exterior of the circle through b. Return Z, F, u-iv and Gamma."""
    if not np.isfinite([U, alpha, z0, b]).all() or U <= 0 or b <= 0 or z0.real >= 0:
        raise ValueError("Use U > 0, b > 0 and a center with negative real part.")

    s_te = b - z0
    R = abs(s_te)
    a = np.deg2rad(alpha)
    Gamma = 4*np.pi*U*R*np.sin(a - np.angle(s_te))
    z = np.asarray(z, complex)
    keep = np.abs(z - z0) >= R*(1 - 1e-12)
    z = np.where(keep, z, b)
    s = z - z0
    Z = z + b**2/z
    F = U*(np.exp(-1j*a)*s + np.exp(1j*a)*R**2/s) + 1j*Gamma/(2*np.pi)*np.log(s/R)

    # Cancel (z-b) before evaluating the trailing edge.
    s2 = -R**2*np.exp(2j*a)/s_te
    q = U*np.exp(-1j*a)*(s - s2)*(z/s)**2/(z + b)
    return np.where(keep, Z, np.nan), np.where(keep, F, np.nan), np.where(keep, q, np.nan), Gamma
