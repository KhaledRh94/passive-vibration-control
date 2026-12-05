"""Contrôle passif des vibrations : TMD (Den Hartog) et shunt piézoélectrique RL.

1. TMD accordé selon Den Hartog sur une structure à 1 DDL (M = 100 kg, K = 50 kN/m,
   µ = 3 %) : paramètres optimaux, fonction de réponse en fréquence (FRF), étude paramétrique.
2. Shunt piézoélectrique sur un mode : FRF en court-circuit, en circuit ouvert, avec shunt
   résistif et avec shunt RL optimal (Thomas et al., 2012), pour illustrer l'analogie avec le TMD.

Usage : python src/controle_passif.py
"""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

FIG = Path(__file__).resolve().parents[1] / "figures"
FIG.mkdir(exist_ok=True)
plt.rcParams.update({"axes.grid": True, "grid.alpha": 0.3})
BLEU, ORANGE, VERT, ROUGE = "#1f5fa8", "#e07b00", "#2a9d8f", "#9b2226"

# ---------------------------------------------------------------------------
# 1. TMD : optimisation de Den Hartog
# ---------------------------------------------------------------------------
M, K, F0, MU = 100.0, 50_000.0, 2.0, 0.03
ZETA_STRUCT = 0.0005          # amortissement structural g = 0,001 (ζ = g/2)
wn = np.sqrt(K / M)
x_st = F0 / K


def den_hartog(mu):
    """Accord et amortissement optimaux (critère minimax des points fixes)."""
    return 1 / (1 + mu), np.sqrt(3 * mu / (8 * (1 + mu) ** 3))


def frf_tmd(w, mu=MU, f=None, za=None):
    """Amplitude |x1| de la structure principale munie d'un TMD."""
    f_opt, z_opt = den_hartog(mu)
    f = f_opt if f is None else f
    za = z_opt if za is None else za
    m = mu * M
    wa = f * wn
    k, c = m * wa**2, 2 * m * wa * za
    c1 = 2 * ZETA_STRUCT * np.sqrt(K * M)
    z11 = K + k - M * w**2 + 1j * w * (c1 + c)
    z12 = -(k + 1j * w * c)
    z22 = k - m * w**2 + 1j * w * c
    return np.abs(F0 * z22 / (z11 * z22 - z12**2))


f_opt, z_opt = den_hartog(MU)
m = MU * M
wa = f_opt * wn
print("=== TMD optimisé (Den Hartog) ===")
print(f"Fréquence propre de la structure : {wn / (2 * np.pi):.4f} Hz")
print(f"Masse m = {m:.1f} kg | ωa = {wa:.2f} rad/s | k = {m * wa**2:.1f} N/m")
print(f"ζ_opt = {z_opt:.4f} | c = {2 * m * wa * z_opt:.3f} N·s/m")

freq = np.linspace(2.0, 5.0, 300_001)
w = 2 * np.pi * freq
x_sans = F0 / np.abs(K - M * w**2 + 2j * ZETA_STRUCT * np.sqrt(K * M) * w)
x_avec = frf_tmd(w)
pics = np.where((x_avec[1:-1] > x_avec[:-2]) & (x_avec[1:-1] > x_avec[2:]))[0] + 1
print(f"Pics résiduels : {', '.join(f'{freq[i]:.3f} Hz' for i in pics)}")
print(f"Amplitude max avec TMD : {x_avec.max():.3e} m "
      f"(théorie : x_st·√(1 + 2/µ) = {x_st * np.sqrt(1 + 2 / MU):.3e} m)")
print(f"Amplitude max sans TMD (ζ = {ZETA_STRUCT}) : {x_sans.max():.3e} m "
      f"-> réduction ×{x_sans.max() / x_avec.max():.0f} "
      f"({20 * np.log10(x_sans.max() / x_avec.max()):.1f} dB)")

fig, ax = plt.subplots(figsize=(7.5, 4.5))
ax.semilogy(freq, x_sans, "--", color=BLEU, label="Sans TMD")
ax.semilogy(freq, x_avec, color=ROUGE, label=f"TMD optimisé (µ = {MU:.0%})")
ax.set_xlabel("Fréquence (Hz)")
ax.set_ylabel("|x₁| (m)")
ax.set_title("Structure principale : sans TMD et avec TMD optimisé (Den Hartog)")
ax.legend()
fig.tight_layout()
fig.savefig(FIG / "tmd_frf.png", dpi=150)

# Étude paramétrique
fig, axes = plt.subplots(1, 3, figsize=(14, 4), sharey=True)
fz = np.linspace(2.8, 4.3, 20_001)
wz = 2 * np.pi * fz
for mu, col in zip([0.01, 0.03, 0.10], [BLEU, ROUGE, VERT]):
    axes[0].semilogy(fz, frf_tmd(wz, mu=mu), color=col, label=f"µ = {mu:.0%}")
for d, col in zip([-0.05, 0.0, 0.05], [BLEU, ROUGE, VERT]):
    axes[1].semilogy(fz, frf_tmd(wz, f=f_opt * (1 + d)), color=col,
                     label="accord optimal" if d == 0 else f"désaccord {d:+.0%}")
for zz, col in zip([0.02, z_opt, 0.4], [BLEU, ROUGE, VERT]):
    axes[2].semilogy(fz, frf_tmd(wz, za=zz), color=col, label=f"ζa = {zz:.3f}")
for ax, t in zip(axes, ["Rapport de masse µ", "Accord en fréquence f", "Amortissement ζa"]):
    ax.set_title(t)
    ax.set_xlabel("Fréquence (Hz)")
    ax.legend()
axes[0].set_ylabel("|x₁| (m)")
fig.tight_layout()
fig.savefig(FIG / "tmd_etude_parametrique.png", dpi=150)

# ---------------------------------------------------------------------------
# 2. Shunt piézoélectrique sur un mode (modèle adimensionnel)
# ---------------------------------------------------------------------------
# ω_sc = 1 (court-circuit), Cp = 1. k_eff = 10 % : valeur typique d'un patch PZT
# bien placé, retenue ici à titre d'illustration.
K_EFF2, ZETA, CP = 0.01, 0.001, 1.0
w_oc = np.sqrt(1 / (1 - K_EFF2))          # k_eff² = (ω_oc² - ω_sc²) / ω_oc²
theta2 = (w_oc**2 - 1) * CP                # couplage électromécanique θ²
k_c = np.sqrt(w_oc**2 - 1)                 # facteur de couplage modal

L_opt = 1 / (CP * w_oc**2)                 # accord électrique sur ω_oc
R_opt = np.sqrt(1.5) * k_c / (CP * w_oc)   # Thomas et al. (2012)
R_res = 1 / (CP * w_oc)                    # shunt purement résistif optimal


def frf_shunt(w, Z):
    """|X| pour un shunt d'impédance Z(ω) (Z = inf : circuit ouvert)."""
    meca = 1 - w**2 + 2j * ZETA * w
    with np.errstate(divide="ignore", invalid="ignore"):
        Y = np.where(np.isinf(Z), 0, 1 / Z)
    return np.abs(1 / (meca + theta2 * 1j * w / (1j * w * CP + Y)))


wr = np.linspace(0.8, 1.2, 40_001)
cas = {
    "Court-circuit": (np.zeros_like(wr), BLEU, "--"),
    "Circuit ouvert": (np.full_like(wr, np.inf), "gray", ":"),
    "Shunt R optimal": (np.full_like(wr, R_res, dtype=complex), VERT, "-"),
    "Shunt RL optimal": (R_opt + 1j * wr * L_opt, ROUGE, "-"),
}
fig, ax = plt.subplots(figsize=(7.5, 4.5))
ref = None
print("\n=== Shunt piézoélectrique (k_eff = 10 %) ===")
for nom, (Z, col, st) in cas.items():
    x = frf_shunt(wr, Z)
    ref = x.max() if ref is None else ref
    ax.semilogy(wr, x, st, color=col, label=nom)
    print(f"{nom:<17}: pic = {x.max():8.2f} | atténuation / court-circuit = "
          f"{20 * np.log10(ref / x.max()):5.1f} dB")
ax.set_xlabel("Pulsation réduite ω / ω_sc")
ax.set_ylabel("|X| adimensionnel")
ax.set_title("Shunt piézoélectrique sur un mode (k_eff = 10 %)")
ax.legend()
fig.tight_layout()
fig.savefig(FIG / "shunt_frf.png", dpi=150)
print(f"\nFigures enregistrées dans {FIG}")
