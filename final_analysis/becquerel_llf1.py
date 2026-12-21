"""
Becquerel estimate of the Verdet constant of Schott LLF1
=========================================================
    V_B = (e / 2 m_e c) * lambda * |dn/dlambda|
with n(lambda) from the Schott Sellmeier coefficients (lambda in um).
The laser is specified as 520 +- 10 nm, so V_B is also given at 510 and 530 nm.
"""
import numpy as np

E, ME, C = 1.602176634e-19, 9.1093837015e-31, 299792458.0
B = (1.216401250, 0.133664540, 0.883399468)          # Schott LLF1
Cc = (0.008578072, 0.0420143003, 107.59306000)       # um^2


def n(lam_um):
    return np.sqrt(1 + sum(b * lam_um**2 / (lam_um**2 - c) for b, c in zip(B, Cc)))


def dn_dlam(lam_um):
    """analytic derivative, 1/um"""
    return -(lam_um / n(lam_um)) * sum(b * c / (lam_um**2 - c) ** 2 for b, c in zip(B, Cc))


def verdet_becquerel(lam_um):
    """rad / (T m); lambda*dn/dlambda is dimensionless, so units of um cancel"""
    return E / (2 * ME * C) * lam_um * abs(dn_dlam(lam_um))


if __name__ == "__main__":
    print(f"check: n_d(587.56 nm) = {n(0.58756):.5f} (datasheet 1.54814), "
          f"n_e(546.07 nm) = {n(0.54607):.5f} (datasheet 1.55099)")
    for lam in (0.510, 0.520, 0.530):
        v = verdet_becquerel(lam)
        print(f"lambda = {lam * 1e3:.0f} nm: n = {n(lam):.5f}, dn/dl = {dn_dlam(lam):.5f} 1/um, "
              f"V_B = {v:.3f} rad/(T m) = {np.degrees(v):.1f} deg/(T m)")
