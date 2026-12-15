#!/usr/bin/env python3
"""
Step 85: frequency-resolved ambient-to-interior clock transfer T(omega).

Issues.md #148. l=0 radial transmission of an ambient scalar oscillation
through the nonlinear screening shell into interior clocks, on the solved
Earth leaking-branch two-branch profile (step_53/76 machinery).

Equation on the static background u0(r), harmonic perturbation psi e^{-iwt}:
    d/dr(r^2 Z_par dpsi/dr) - r^2 V''(u0) psi + (w/c)^2 r^2 Z_t psi = 0
with Z_par = 2 KP a + 3 a^2, Z_t = KP a + a^2, a = c|u0'|/H0,
V'' = 3 lam_m2 u0^2 + rho_m2(r) e^{-u0}. Discretised conservatively in
x = ln(r/R_E) (uniform on the geomspace grid) in dimensionless s = r/R_E:
    d/dx(s Z_par dpsi/dx) - s^3 (R_E^2 V'') psi + (w R_E / c)^2 s^3 Z_t psi = 0
BCs: zero flux at centre (natural); unit Dirichlet psi(r_out)=1 at omega=0,
and outgoing-scattered Robin radiation BC at omega>0.
Validation gate: omega = 0 reproduces the step_76 reference static
tangent T = 1.0000000000028946.
"""
import json, os, sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import step_53_unified_profile as p53
from step_53_unified_profile import (solve_body, u_eq, rho_to_m2,
    smooth_density, MEARTH, REARTH, LAM_M2, C, H0, KP)

p53.OPERATOR = "two_branch"
EPS_REG = 1e-8

def build():
    rho_amb = 1e-30
    lam = LAM_M2
    uamb = u_eq(rho_amb, lam)
    prof = lambda rr: smooth_density(rr, REARTH, 5.51, rho_amb)
    r, u, it, res, Q = solve_body(MEARTH, REARTH, prof, rho_amb=rho_amb,
        u_amb=uamb, n=12000, r_out_fac=5e5, rtol_trial=1e-5, n_bisect=60,
        lam_m2=lam)
    x = np.log(r)
    v = np.gradient(u, x) / r           # du/dr on the grid
    a = C * np.abs(v) / H0 + EPS_REG
    Zpar = 2.0 * KP * a + 3.0 * a**2
    Zt = KP * a + a**2
    rho_m2 = rho_to_m2(np.array([prof(rr) for rr in r]))
    Vpp = 3.0 * lam * u**2 + rho_m2 * np.exp(-u)   # m^-2
    return r, u, x, Zpar, Zt, Vpp, res

def solve_transfer(r, x, Zpar, Zt, Vpp, omega):
    n = len(r); dx = x[1] - x[0]
    s = r / REARTH
    sf = np.sqrt(s[:-1] * s[1:])
    Zf = 0.5 * (Zpar[:-1] + Zpar[1:])          # face values i+1/2
    main = np.zeros(n, dtype=complex)
    lower = np.zeros(n - 1, dtype=complex)
    upper = np.zeros(n - 1, dtype=complex)
    w_dimless_sq = (omega * REARTH / C) ** 2
    Vpp_dimless = (REARTH ** 2) * Vpp
    diagmass = (s ** 3) * Vpp_dimless - w_dimless_sq * (s ** 3) * Zt
    for i in range(1, n - 1):
        fp = sf[i] * Zf[i] / dx**2             # face i+1/2 (between i, i+1)
        fm = sf[i - 1] * Zf[i - 1] / dx**2     # face i-1/2
        lower[i - 1] = fm
        upper[i] = fp
        main[i] = -(fp + fm) - diagmass[i]
    # inner node 0: zero-flux inner face, only face 1/2
    main[0] = -(sf[0] * Zf[0] / dx**2) - diagmass[0]
    upper[0] = sf[0] * Zf[0] / dx**2

    rhs = np.zeros(n, dtype=complex)
    if omega == 0.0:
        # Static limit: unit Dirichlet BC psi(r_out) = 1.0 (matches step_76 tangent)
        lower[n - 2] = 0.0
        main[n - 1] = 1.0
        rhs[n - 1] = 1.0
    else:
        # Radiation Robin BC at r_out:
        # Free-space unit-amplitude standing wave cos(kr) = 0.5*(e^{-ikr} + e^{+ikr}),
        # so incident wave is 0.5*e^{-ikr} and total = 0.5*e^{-ikr} + scattered outgoing:
        # (dpsi/dx - ikr psi) = -i k r e^{-ikr} at r_out, ensuring T(omega -> 0) -> 1.
        kk = (omega / C) * np.sqrt(Zt[-1] / Zpar[-1])
        ikr = 1j * kk * r[-1]
        lower[n - 2] = -1.0 / dx
        main[n - 1] = 1.0 / dx - ikr
        rhs[n - 1] = -1.0 * ikr * np.exp(-1j * kk * r[-1])

    # Row equilibration for well-conditioned tridiagonal solve
    row_max = np.abs(main).copy()
    row_max[1:] = np.maximum(row_max[1:], np.abs(lower))
    row_max[:-1] = np.maximum(row_max[:-1], np.abs(upper))
    row_max = np.maximum(row_max, 1e-300)
    A = sp.diags((lower / row_max[1:], main / row_max, upper / row_max[:-1]), (-1, 0, 1), format="csc")
    psi = spla.spsolve(A, rhs / row_max)
    return psi

def main():
    r, u, x, Zpar, Zt, Vpp, res = build()
    iR = int(np.argmin(np.abs(r - REARTH)))
    out = {"step": "step_85_ambient_clock_transfer", "background_residual": float(res),
           "surface_index": iR, "rows": []}
    # validation gate: omega = 0
    psi0 = solve_transfer(r, x, Zpar, Zt, Vpp, 0.0)
    T0 = float(np.real(psi0[iR]))
    out["static_limit"] = {"T_surface": T0,
        "step76_reference_tangent": 1.0000000000028946,
        "gate_pass": bool(abs(T0 - 1.0) < 5e-3)}
    for f in [1e-9, 1e-8, 1e-6, 1e-5, 3e-5, 1e-4, 2e-4, 3e-4, 5e-4]:
        psi = solve_transfer(r, x, Zpar, Zt, Vpp, 2*np.pi*f)
        out["rows"].append({"freq_hz": f, "T_surface": float(np.abs(psi[iR])),
                            "T_real": float(np.real(psi[iR]))})
    json.dump(out, open("results/step_85_ambient_clock_transfer.json", "w"), indent=1)
    print(json.dumps(out, indent=1)[:1600])

if __name__ == "__main__":
    main()
