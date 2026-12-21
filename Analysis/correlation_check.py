"""Independent check of ten conjugate heat transfer runs (ANSYS Fluent 26.1).

For every run: (1) global energy balance, (2) wall temperature from two
correlations, (3) Nusselt number implied by the simulated wall temperature.
SI units throughout. Run:  python correlation_check.py
"""
import csv
import math
from dataclasses import dataclass


@dataclass(frozen=True)
class Fluid:
    rho: float  # kg/m3
    cp: float   # J/(kg K)
    k: float    # W/(m K)
    mu: float   # Pa s


FLUIDS = {
    "water":    Fluid(998.2, 4182.0, 0.600, 1.003e-3),
    "kerosene": Fluid(780.0, 2090.0, 0.149, 2.400e-3),
}
Q, L, T_W, K_CU, T_IN = 3.0e6, 0.150, 0.002, 387.6, 300.0

# id, fluid, H [m], U [m/s], T_wall [K], T_out [K], dp [Pa]  (Fluent reports)
CASES = [
    ("1",  "water",    0.0020, 10, 394.5846, 305.3899,  44287.72),
    ("2",  "water",    0.0020, 15, 367.0702, 303.5933,  94546.79),
    ("3",  "kerosene", 0.0020, 10, 759.5470, 313.8020,  51027.90),
    ("4",  "kerosene", 0.0020, 15, 628.2710, 309.2013, 100913.50),
    ("5",  "water",    0.0015, 10, 386.5970, 307.1865,  66754.52),
    ("6",  "water",    0.0015, 15, 365.6678, 304.7910, 134622.20),
    ("7",  "kerosene", 0.0015, 15, 618.4025, 312.2684, 144902.10),
    ("8",  "water",    0.0010, 10, 384.3098, 310.7798, 110882.20),
    ("9",  "water",    0.0010, 15, 364.0154, 307.1865, 222761.00),
    ("10", "kerosene", 0.0010, 15, 604.6948, 318.4026, 244101.80),
]


def dittus_boelter(Re, Pr):
    """Heating form. Stated range: Re > 10,000 and 0.6 < Pr < 160."""
    return 0.023 * Re**0.8 * Pr**0.4


def petukhov_f(Re):
    """Darcy friction factor, smooth round tube."""
    return (0.79 * math.log(Re) - 1.64) ** -2


def gnielinski(Re, Pr):
    """Stated range: 3,000 < Re < 5e6 and 0.5 < Pr < 2,000."""
    f8 = petukhov_f(Re) / 8
    return f8 * (Re - 1000) * Pr / (1 + 12.7 * f8**0.5 * (Pr ** (2 / 3) - 1))


def evaluate(case):
    cid, name, H, U, T_wall, T_out, dp = case
    fl = FLUIDS[name]
    Dh = 2 * H                                      # wide slot
    Re = fl.rho * U * Dh / fl.mu
    Pr = fl.mu * fl.cp / fl.k
    if Re < 3000:
        raise ValueError(f"case {cid}: Re = {Re:.0f} is outside both correlations")
    T_out_bal = T_IN + Q * L / (fl.rho * U * H * fl.cp)
    T_bulk = (T_IN + T_out) / 2
    dT_cu = Q * T_W / K_CU
    film = T_wall - T_bulk - dT_cu                  # simulated film rise
    Nu_sim = Q * Dh / (fl.k * film)
    row = dict(id=cid, Re=Re, Pr=Pr, T_out_err=T_out - T_out_bal, film=film,
               Nu_sim=Nu_sim, P_h=dp * U * H)
    for tag, corr in (("DB", dittus_boelter), ("G", gnielinski)):
        Nu = corr(Re, Pr)
        T_corr = T_bulk + dT_cu + Q * Dh / (fl.k * Nu)
        row[f"Nu_{tag}"] = Nu
        row[f"dNu_{tag}"] = 100 * (Nu_sim / Nu - 1)
        row[f"dT_{tag}"] = T_wall - T_corr
    return row


if __name__ == "__main__":
    rows = [evaluate(c) for c in CASES]
    print(f"{'id':>3}{'Re':>8}{'Tout err':>10}{'Nu_sim':>8}"
          f"{'Nu_DB':>8}{'dNu%':>7}{'dT K':>8}{'Nu_G':>8}{'dNu%':>7}{'dT K':>8}")
    for r in rows:
        print(f"{r['id']:>3}{r['Re']:8.0f}{r['T_out_err']:10.5f}{r['Nu_sim']:8.1f}"
              f"{r['Nu_DB']:8.1f}{r['dNu_DB']:7.1f}{r['dT_DB']:8.2f}"
              f"{r['Nu_G']:8.1f}{r['dNu_G']:7.1f}{r['dT_G']:8.2f}")
    with open("results.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
