"""MetaSim CO2 - motor de calculo.
Equilibrio y reactor cinetico de la hidrogenacion de CO2 a metanol.
Especies (orden): CO2, H2, CO, CH3OH, H2O
"""
import math
import numpy as np
from scipy.optimize import least_squares
from scipy.integrate import solve_ivp

ESPECIES = ["CO2", "H2", "CO", "CH3OH", "H2O"]
R = 8.314
# Propiedades criticas (K, bar, factor acentrico)
TC = np.array([304.13, 33.19, 132.86, 512.60, 647.10])
PC = np.array([73.77, 13.13, 34.94, 80.97, 220.55])
OMEGA = np.array([0.2239, -0.216, 0.0482, 0.5650, 0.3450])
MW = np.array([44.01, 2.016, 28.01, 32.04, 18.015])  # g/mol
KIJ = np.zeros((5, 5))
for (i, j, v) in [(1, 2, 0.0919), (1, 0, -0.1622), (0, 3, 0.022), (0, 4, -0.12155), (3, 4, -0.0778)]:
    KIJ[i, j] = KIJ[j, i] = v
NU = np.array([[-1, -3, 0, 1, 1],    # R1: CO2 + 3H2 <=> CH3OH + H2O
               [-1, -1, 1, 0, 1]])   # R2: CO2 + H2 <=> CO + H2O
ATOMOS = np.array([[1, 0, 1, 1, 0],   # C
                   [0, 2, 0, 4, 2],   # H
                   [2, 0, 1, 1, 1]])  # O
S11 = {"T": 250.0, "P": 69.5,
       "F": [2249.1470, 13063.8202, 202.4590, 38.4376, 8.0921]}


# ---------------- Constantes de equilibrio ----------------
def k1_mbatha(T):
    """Sintesis desde CO2, bar^-2, T en K (Mbatha et al.)."""
    l = (15.0921 + 1581.7 / T - 8.7639 * math.log10(T)
         + 2.1105e-3 * T - 1.9303e-7 * T ** 2)
    return 10 ** l


def k2_mbatha(T):
    """RWGS, adimensional, T en K (ec. 37 de Mbatha)."""
    l = (1.2777 - 2167.0 / T + 0.5194 * math.log10(T)
         - 1.037e-3 * T + 2.331e-7 * T ** 2)
    return 10 ** l


def k1_graaf(T):
    """Sintesis desde CO2 (Graaf), bar^-2."""
    return 10 ** (3066.0 / T - 10.592)


# ---------------- Peng-Robinson ----------------
def phi_pr(y, T, P):
    """Coeficientes de fugacidad de la fase vapor (PR, mezcla vdW)."""
    y = np.asarray(y, float)
    Tr = T / TC
    kap = 0.37464 + 1.54226 * OMEGA - 0.26992 * OMEGA ** 2
    alfa = (1 + kap * (1 - np.sqrt(Tr))) ** 2
    a = 0.45724 * (R * TC) ** 2 / (PC * 1e5) * alfa
    b = 0.07780 * R * TC / (PC * 1e5)
    aij = np.sqrt(np.outer(a, a)) * (1 - KIJ)
    am = y @ aij @ y
    bm = y @ b
    Pp = P * 1e5
    A = am * Pp / (R * T) ** 2
    B = bm * Pp / (R * T)
    raices = np.roots([1, -(1 - B), A - 3 * B ** 2 - 2 * B, -(A * B - B ** 2 - B ** 3)])
    Z = max(r.real for r in raices if abs(r.imag) < 1e-10)
    s = aij @ y
    lnphi = (b / bm * (Z - 1) - math.log(Z - B)
             - A / (2 * math.sqrt(2) * B) * (2 * s / am - b / bm)
             * math.log((Z + (1 + math.sqrt(2)) * B) / (Z + (1 - math.sqrt(2)) * B)))
    return np.exp(lnphi)


# ---------------- Equilibrio ----------------
def flujos(F0, xi):
    return np.asarray(F0, float) + NU.T @ np.asarray(xi)


def cocientes(F, T, P, real=True):
    """Devuelve Q1, Q2 (con fugacidades si real=True)."""
    F = np.asarray(F, float)
    y = F / F.sum()
    phi = phi_pr(y, T, P) if real else np.ones(5)
    f = y * phi * P  # bar
    Q1 = f[3] * f[4] / (f[0] * f[1] ** 3)
    Q2 = f[2] * f[4] / (f[0] * f[1])
    return Q1, Q2, phi


def solve_case(F0, T_C, P, k1="mbatha", real=True):
    """Resuelve el equilibrio de las dos reacciones."""
    T = T_C + 273.15
    F0 = np.asarray(F0, float)
    K1 = k1_mbatha(T) if k1 == "mbatha" else (k1_graaf(T) if k1 == "graaf" else float(k1))
    K2 = k2_mbatha(T)

    def res(xi):
        F = flujos(F0, xi)
        if np.any(F <= 0):
            return np.array([1e3, 1e3])
        Q1, Q2, _ = cocientes(F, T, P, real)
        return np.array([math.log(Q1 / K1), math.log(Q2 / K2)])

    lim_sup = [min(F0[0], F0[1] / 3) * 0.999999, F0[0] * 0.999999]
    mejor = None
    for g in ([0.3, 0.01], [0.5, 0.0], [0.2, 0.05]):
        x0 = [g[0] * F0[0], g[1] * F0[0]]
        sol = least_squares(res, x0, bounds=([-F0[3] * 0.999999, -F0[2] * 0.999999], lim_sup),
                            xtol=1e-14, ftol=1e-14, gtol=1e-14)
        F = flujos(F0, sol.x)
        if np.all(F > 0) and (mejor is None or sol.cost < mejor[0]):
            mejor = (sol.cost, sol.x)
    xi = mejor[1]
    F = flujos(F0, xi)
    Q1, Q2, phi = cocientes(F, T, P, real)
    return {
        "T_C": T_C, "P": P, "K1": K1, "K2": K2, "xi": xi.tolist(),
        "F": F.tolist(), "y": (F / F.sum()).tolist(), "phi": phi.tolist(),
        "X_CO2": 100 * (F0[0] - F[0]) / F0[0],
        "residuo": max(abs(math.log(Q1 / K1)), abs(math.log(Q2 / K2))),
        "balance": (ATOMOS @ (F - F0)).tolist(),
    }


def balance_atomos(F_in, F_out):
    F_in, F_out = np.asarray(F_in, float), np.asarray(F_out, float)
    ent = ATOMOS @ F_in
    resid = ATOMOS @ (F_out - F_in)
    return {"entrada": ent.tolist(), "residuo": resid.tolist(),
            "relativo": (100 * resid / ent).tolist()}


# ---------------- Reactor cinetico (Nestler et al.) ----------------
DH = np.array([-49430.0, 41120.0])           # J/mol
CP = np.array([45.0, 29.2, 29.8, 55.0, 35.0])  # J/(mol K)


def velocidades(y, T, P_bar):
    f = y * P_bar * 1e5  # Pa (gas ideal)
    k1 = 2.385e-5 * math.exp(-14709 / (R * T))
    k2 = 244.433 * math.exp(-53741 / (R * T))
    Ka = 1.440e-17 * math.exp(-570 / (R * T))
    Kb = 4.223e-6
    Kc = 6.407e-13 * math.exp(126843 / (R * T))
    Keq1 = k1_mbatha(T) * 1e-10   # adimensional -> Pa^-2
    Keq2 = k2_mbatha(T)
    fCO2, fH2, fCO, fM, fW = [max(v, 1e-30) for v in f]
    den = (1 + Ka * fCO + Kb * fCO2) * (fH2 ** 0.5 + Kc * fW)
    E1 = 1 - fM * fW / (fCO2 * fH2 ** 3 * Keq1)
    E2 = 1 - fCO * fW / (fCO2 * fH2 * Keq2)
    r1 = k1 * Kb * fCO2 * fH2 ** 1.5 * E1 / den
    r2 = k2 * Kb * fCO2 * fH2 * E2 / den
    return np.array([r1, r2]), E1, E2


def reactor_cinetico(F0, T0_C, P0, Tc_C=None, ghsv=6000.0, D=0.038, L=7.022,
                     rho_b=1132.0, U=400.0, mu=2e-5, eps=0.40, dp=0.005, n=200):
    F0 = np.asarray(F0, float)
    Tc = (T0_C if Tc_C is None else Tc_C) + 273.15
    A = math.pi * D ** 2 / 4
    Vtubo = A * L
    Qn = F0.sum() * 0.022414 * 3600          # Nm3/h
    ntubos = Qn / ghsv / Vtubo
    Ft0 = F0 / ntubos
    mflux = (Ft0 @ MW) / 1000 / A            # kg/(m2 s)

    def ode(z, s):
        F, T, P = s[:5], s[5], s[6]
        F = np.maximum(F, 1e-20)
        y = F / F.sum()
        r, _, _ = velocidades(y, T, P)
        dF = rho_b * A * (NU.T @ r)
        dT = (rho_b * A * (-DH @ r) + math.pi * D * U * (Tc - T)) / (F @ CP)
        rho = P * 1e5 * (y @ MW) / 1000 / (R * T)
        u = mflux / rho
        dP = -(150 * mu * (1 - eps) ** 2 / (eps ** 3 * dp ** 2) * u
               + 1.75 * (1 - eps) * rho * u ** 2 / (eps ** 3 * dp)) / 1e5
        return np.concatenate([dF, [dT, dP]])

    z = np.linspace(0, L, n)
    sol = solve_ivp(ode, (0, L), np.concatenate([Ft0, [T0_C + 273.15, P0]]),
                    method="Radau", t_eval=z, rtol=1e-8, atol=1e-12)
    F = sol.y[:5] * ntubos
    T = sol.y[5] - 273.15
    P = sol.y[6]
    Xm = 100 * (F[3] - F0[3]) / F0[0]
    Xco = 100 * (F[2] - F0[2]) / F0[0]
    Fs = F[:, -1]
    Q1, Q2, _ = cocientes(Fs, T[-1] + 273.15, P[-1], real=False)
    imax = int(np.argmax(T))
    sty = (Fs[3] - F0[3]) * 32.04e-3 * 3.6 / (ntubos * Vtubo)  # t/(m3 h)
    return {
        "z": z.tolist(), "T": T.tolist(), "P": P.tolist(),
        "X_total": (100 * (F0[0] - F[0]) / F0[0]).tolist(),
        "X_metanol": float(Xm[-1]), "X_CO": float(Xco[-1]),
        "X_CO2": float(100 * (F0[0] - Fs[0]) / F0[0]),
        "T_max": float(T[imax]), "z_max": float(z[imax]), "T_salida": float(T[-1]),
        "P_salida": float(P[-1]), "tubos": float(ntubos), "STY": float(sty),
        "QK1": Q1 / k1_mbatha(T[-1] + 273.15), "QK2": Q2 / k2_mbatha(T[-1] + 273.15),
        "F_salida": Fs.tolist(),
        "balance": (ATOMOS @ (Fs - F0)).tolist(),
    }
