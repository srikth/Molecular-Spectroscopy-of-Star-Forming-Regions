
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

rng = np.random.default_rng(2)
H, KB, C = 6.62607015e-34, 1.380649e-23, 2.99792458e8

# C18O molecular constants
B_ROT, D_ROT = 54.891421e9, 167e3          # Hz
MU = 0.11079 * 3.33564e-30                 # dipole moment, C m
EPS0 = 8.8541878e-12
T_BG = 2.725                               # cosmic microwave background, K

J = np.arange(1, 6)                        # upper levels
NU = 2 * B_ROT * J - 4 * D_ROT * J**3
A_UL = 16 * np.pi**3 * NU**3 * MU**2 * J / (3 * EPS0 * H * C**3 * (2 * J + 1))
G_U = 2 * J + 1


def energy_k(j):
    return H * (B_ROT * j * (j + 1) - D_ROT * j**2 * (j + 1)**2) / KB


def partition(t):
    j = np.arange(60)
    return np.sum((2 * j + 1) * np.exp(-energy_k(j) / t))


def radiation_temp(nu, t):
    return H * nu / KB / np.expm1(H * nu / (KB * t))


def spectrum(v, i, t, n_col, v0, fwhm):
    """Brightness temperature (K). n_col in m^-2, velocities in km/s."""
    sigma = fwhm / 2.3548
    profile = np.exp(-(v - v0)**2 / (2 * sigma**2)) / (sigma * 1e3 * np.sqrt(2 * np.pi))
    n_u = n_col * G_U[i] * np.exp(-energy_k(J[i]) / t) / partition(t)
    tau = C**3 * A_UL[i] * n_u * np.expm1(H * NU[i] / (KB * t)) * profile / (8 * np.pi * NU[i]**3)
    tb = (radiation_temp(NU[i], t) - radiation_temp(NU[i], T_BG)) * (1 - np.exp(-tau))
    return tb, tau


def gaussian(v, amp, v0, sigma):
    return amp * np.exp(-(v - v0)**2 / (2 * sigma**2))


def rotation_fit(area, correction):
    """area in K km/s. Returns (T_rot, N in m^-2, y, slope, intercept)."""
    n_u = 8 * np.pi * KB * NU**2 * area * 1e3 / (H * C**3 * A_UL) * correction
    y = np.log(n_u / G_U)
    slope, intercept = np.polyfit(energy_k(J), y, 1)
    t = -1 / slope
    return t, np.exp(intercept) * partition(t), y, slope, intercept


def main():
    t_true, n_true = 30.0, 3e19            # 30 K, 3e15 cm^-2
    v = np.linspace(-5, 20, 400)
    area = []
    fig, axes = plt.subplots(1, 6, figsize=(20, 3.5))

    for i, ax in enumerate(axes[:5]):
        data = spectrum(v, i, t_true, n_true, 8.0, 2.0)[0] + rng.normal(0, 0.1, v.size)
        guess = [data.max(), v[np.argmax(data)], 1.0]
        (amp, v0, sig), _ = curve_fit(gaussian, v, data, p0=guess)
        area.append(amp * abs(sig) * np.sqrt(2 * np.pi))
        ax.plot(v, data, lw=0.8)
        ax.plot(v, gaussian(v, amp, v0, sig))
        ax.set(title=f"J={J[i]}-{J[i]-1} ({NU[i]/1e9:.1f} GHz)", xlabel="km/s")

    area = np.array(area)
    t, n, *_ = rotation_fit(area, 1.0)
    print(f"True values:        T = {t_true:.1f} K, N = {n_true/1e4:.2e} cm^-2")
    print(f"Simple thin fit:    T = {t:.1f} K, N = {n/1e4:.2e} cm^-2")

    # iterate corrections for background and optical depth
    for _ in range(20):
        tau = np.array([spectrum(np.array([8.0]), i, t, n, 8.0, 2.0)[1][0]
                        for i in range(5)])
        bg = 1 - radiation_temp(NU, T_BG) / radiation_temp(NU, t)
        opacity = (tau / np.sqrt(2)) / (1 - np.exp(-tau / np.sqrt(2)))
        t, n, y, slope, intercept = rotation_fit(area, opacity / bg)
    print(f"Corrected fit:      T = {t:.1f} K, N = {n/1e4:.2e} cm^-2")

    e = energy_k(J)
    axes[5].plot(e, y, "o")
    axes[5].plot(e, slope * e + intercept)
    axes[5].set(title="Rotation diagram", xlabel="E_u / k (K)", ylabel="ln(N_u / g_u)")
    fig.tight_layout()
    fig.savefig("molecular_spectra.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()
