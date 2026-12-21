"""
Field integral of the final LLF1 solenoid
=========================================

Coil (as built):
  - 3D-printed PETG barrel, 28 mm bore, 34 mm outer diameter, 190 mm winding length
  - one layer of paper (~0.1 mm) between the barrel and the first layer, and between every two layers
  - 7 layers of 1.15 mm enamelled copper wire, about 135 turns per layer, N ~ 945
  - radial spacing between layers 1.3 mm (1.2 mm insulated wire + 0.1 mm paper)
Glass: LLF1, 184 mm long, centred in the coil.

For one layer of radius R, length l and turn density n_t, the on-axis field is
    B_z(z) = (mu0 n_t I / 2) [ z+/sqrt(z+^2+R^2) - z-/sqrt(z-^2+R^2) ],  z+- = z +- l/2
and its integral over -a..a has the closed form
    int B_z dz = mu0 n_t I [ sqrt((a+l/2)^2+R^2) - sqrt((a-l/2)^2+R^2) ].
The script sums this over the layers, checks it against a direct sum of the exact
single-loop field over all turns, and prints the sensitivity to the radii.
"""
import numpy as np

MU0 = 4e-7 * np.pi

N_TOTAL = 945            # total turns (130-140 per layer counted while winding)
LAYERS = 7
L_WIND = 0.190           # m, winding length
R_BARREL = 0.017         # m, barrel outer radius (34 mm OD)
PAPER = 0.0001           # m, one layer of paper
LAYER_PITCH = 0.0013     # m, radial spacing: 1.2 mm insulated wire + 0.1 mm paper between layers
L_GLASS = 0.184          # m


def layer_radii(r0=R_BARREL + PAPER, pitch=LAYER_PITCH, wire=0.0012):
    """centre radius of each layer: first layer sits on the paper, then one pitch per layer"""
    return r0 + wire / 2 + np.arange(LAYERS) * pitch


def integral_closed_form(radii, a=L_GLASS / 2, current=1.0):
    n_t = N_TOTAL / LAYERS / L_WIND
    return sum(MU0 * n_t * current * (np.hypot(a + L_WIND / 2, R) - np.hypot(a - L_WIND / 2, R))
               for R in radii)


def bz_loop_sum(z, radii, current=1.0):
    """Exact on-axis field: sum of single circular loops, mu0 I R^2 / (2 (R^2+dz^2)^1.5)."""
    per_layer = N_TOTAL // LAYERS
    zt = (np.arange(per_layer) + 0.5) / per_layer * L_WIND - L_WIND / 2
    b = np.zeros_like(z)
    for R in radii:
        dz = z[:, None] - zt[None, :]
        b += (MU0 * current * R**2 / (2 * (R**2 + dz**2) ** 1.5)).sum(axis=1)
    return b * N_TOTAL / (per_layer * LAYERS)     # rescale to exactly N_TOTAL turns


if __name__ == "__main__":
    R = layer_radii()
    I_int = integral_closed_form(R)
    z = np.linspace(-L_GLASS / 2, L_GLASS / 2, 20001)
    bz = bz_loop_sum(z, R)
    I_num = np.sum((bz[1:] + bz[:-1]) / 2 * np.diff(z))   # trapezoid rule
    print(f"layer radii (mm): {np.round(R * 1e3, 2)}")
    print(f"int B dz over glass, closed form : {I_int * 1e3:.4f} mT m / A")
    print(f"int B dz over glass, loop sum    : {I_num * 1e3:.4f} mT m / A")
    print(f"eta = int / (mu0 N)              : {I_int / (MU0 * N_TOTAL):.4f}")
    print(f"B at centre                      : {bz_loop_sum(np.array([0.0]), R)[0] * 1e3:.3f} mT / A")
    print(f"B at glass end (z = 92 mm)       : {bz[-1] * 1e3:.3f} mT / A")
    for d in (-0.001, 0.001):
        Rd = layer_radii(R_BARREL + PAPER + d)
        print(f"radii {d * 1e3:+.0f} mm -> {integral_closed_form(Rd) * 1e3:.4f} mT m / A "
              f"({100 * (integral_closed_form(Rd) / I_int - 1):+.2f} %)")
    for dn in (-35, 35):
        print(f"N {N_TOTAL + dn} -> {I_int * (N_TOTAL + dn) / N_TOTAL * 1e3:.4f} mT m / A")
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        zz = np.linspace(-0.15, 0.15, 1201)
        fig, ax = plt.subplots(figsize=(6.5, 3.8))
        ax.plot(zz * 1e3, bz_loop_sum(zz, R) * 1e3, color="#257de0", lw=2)
        ax.axvspan(-92, 92, color="#cce3fd", alpha=0.6, label="LLF1 glass")
        ax.set_xlabel("z (mm)"); ax.set_ylabel(r"$B_z$ per amp (mT/A)"); ax.legend(frameon=False)
        fig.savefig("figures/field_profile.png", dpi=200, bbox_inches="tight")
    except ImportError:
        pass
