#!/usr/bin/env python3
"""Standard-siren invariant check: is the source binary locally standard?

The source and detector template factors follow Step 21 in conformal time
eta. Step 70 separately traces the reciprocal B=0 metric in foliation time
t (d eta = dt/A_sp). A source law for G_loc is an input to the mass map.
The static optical identity gives no LLR or progenitor-evolution bound.
"""
import json
import math
import os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.integrate import quad
import sympy as sp


def ray_trace_unified_metric(Delta=math.log(1.1), d0_e=0., d0_o=0., w=1e-4,
                             nwell_between=0, depth=1e-3):
    """Fixed coordinate separation. H=c=1, A_sp=exp(t), N_GR=1.

    Integrate log coordinate energy and arrival time along the ray. A
    second spatial quadrature tests the reciprocal factor independently.
    """
    length = -math.expm1(-Delta)
    centers = np.linspace(0., length, nwell_between+2)
    depths = [d0_e] + [depth]*nwell_between + [d0_o]

    def well(x):
        return sum(d*math.exp(-.5*((x-c)/w)**2) for c,d in zip(centers,depths) if d)

    def rhs(x, state):
        dt_dx = math.exp(state[0]+2*well(x))
        return dt_dx, -dt_dx

    # Resolve the wells including both endpoints even when adaptive
    # integrators would otherwise step across a narrow Gaussian.
    pts = sorted({float(x) for c,d in zip(centers,depths) if d
                  for x in c+w*np.arange(-10,11,2) if 0 < x < length})
    state = [0.,0.]
    edges = [0.,*pts,length]
    for left,right in zip(edges,edges[1:]):
        sol = solve_ivp(rhs,(left,right),state,method='DOP853',rtol=1e-12,atol=1e-14)
        if not sol.success:
            raise RuntimeError(sol.message)
        state = sol.y[:,-1]
    arrival, log_energy = state
    optical = quad(lambda x:math.exp(2*well(x)),0,length,points=pts,
                   limit=len(pts)+100,epsabs=1e-14,epsrel=1e-12)[0]
    endpoint = well(0.)-well(length)
    exact = -math.log1p(-optical)+endpoint
    measured = endpoint-log_energy
    if max(abs(measured-exact),abs(log_energy+arrival)) > 1e-10:
        raise ArithmeticError('reciprocal ray consistency failure')
    return dict(reference_lookback=Delta, coordinate_separation=length,
                intervening_wells=nwell_between, emitter_depth=d0_e, observer_depth=d0_o,
                width=w, intervening_depth=depth, arrival=arrival, endpoint=endpoint,
                ln_1pz_traced=measured, ln_1pz_quadrature=exact,
                fixed_distance_delay=arrival-Delta, identity_error=measured-exact)


def bound_controls():
    """Newtonian limit L=a^2 |xdot|^2/2 - Phi. Set R=a x.

    R'' = (a''/a) R - grad_R Phi. With constant physical mu and
    Phi=-mu/R, no first-order H drag remains. A static coordinate
    potential -mu/x instead gives mu_phys=a mu. Keep both explicit.
    """
    out = {}
    for h in (0.002,0.001,0.):
        for fixed_x in (False, True):
            # Unit circular initial orbit at H=0, integrated in x coordinates.
            def rhs(t, y):
                x, v = y[:2], y[2:]
                a = math.exp(h*t)
                mu = a if fixed_x else 1.
                return np.r_[v,-2*h*v-mu*x/(a*np.linalg.norm(x))**3]
            sol = solve_ivp(rhs,(0.,40.),[1.,0.,-h,1.],method='DOP853',
                            rtol=2e-12,atol=1e-14,max_step=.05)
            if not sol.success:
                raise RuntimeError(sol.message)
            radius = np.exp(h*sol.t)*np.linalg.norm(sol.y[:2],axis=0)
            out[('coordinate' if fixed_x else 'physical')+f'_mu_H_{h}'] = dict(
                final_radius=radius[-1],max_abs_departure=max(abs(radius-1)))
    # Radial null rays in homogeneous geometry obey dR/dt=HR +/- c.
    # A reflector at fixed physical R and central proper-time station
    # give c tau/(2R)=atanh(HR/c)/(HR/c) exactly.
    q = 70e3/3.085677581e22 * 384400e3 / 299792458.
    out['fixed_R_radar_leading_fractional_correction'] = q*q/3
    out['scope'] = 'Homogeneous radar and weak-field test orbit. Source matching and nested LLR OPEN.'
    return out


def run():
    G, Ao, Ae = sp.symbols('G_* A_o A_e', positive=True)
    a_o, a_e, aA, aB = sp.symbols('a_o a_e a_A a_B', positive=True)
    Mt, ft_e = sp.symbols('M_t f_te', positive=True)

    G_dyn = G * (1 + aA * aB)
    M_e = Ae * Mt
    G_loc_e = G * Ae**2 * (1 + a_e**2)
    # template match at source (see docstring): M_loc
    M_loc = sp.simplify(G_dyn * M_e * Ae / G_loc_e)
    I_src = sp.simplify(G_loc_e * M_loc * ft_e)

    G_loc_o = G * Ao**2 * (1 + a_o**2)
    # Match the detector phase with G_loc,o retained, as in Step 21.
    M_det = sp.simplify(Ao * G_dyn * M_e / G_loc_o)
    I_det = sp.simplify(G_loc_o * M_det * (Ae / Ao) * ft_e)

    ratio = sp.simplify(I_det / I_src)
    screened = sp.simplify(ratio.subs({aA: 0, aB: 0, a_e: 0, a_o: 0}))
    mloc_ratio = sp.simplify(M_loc / Mt)

    eps, orbital = sp.symbols("epsilon epsilon_orb")
    exponent = 1 + 3*eps - 2*orbital
    rays = [ray_trace_unified_metric(), ray_trace_unified_metric(d0_e=.001,d0_o=.001),
            ray_trace_unified_metric(d0_e=.001,d0_o=.001,nwell_between=20)]
    forest = [ray_trace_unified_metric(Delta=d,d0_o=.001) for d in (.02,.05,.10,.20)]
    H0_gw = 67.4 / 3.0857e19
    z_gw = 0.0098
    te_gw = -math.log(1.0 + z_gw) / H0_gw
    D_gw_ls = (math.exp(-H0_gw * te_gw) - 1.0) / H0_gw
    gw170817_audit = {
        "z_gw170817": z_gw,
        "coordinate_distance_Mpc": float(D_gw_ls / 3.0857e22 * 2.998e8),
        "shared_cone_Box_TEP": "-(N_GR A_loc^2 c / A_sp)^-2 d_t^2 + gamma^{kl} d_k d_l",
        "c_GW_over_c_gamma": 1.0,
        "photon_graviton_arrival_offset_shared_cone_s": 0.0,
        "unshared_control_offset_if_Asp_omitted_from_Sgrav_yr": float(abs(te_gw + D_gw_ls) / 3.156e7),
        "wkb_tensor_measure_on_static_space": "sqrt(A_sp^{+1} * A_sp^{-1}) == 1 (constant, zero Hubble friction)",
        "siren_ratio_Xi_z": "1 / (1 + z)",
    }

    out = {
        "invariant": "I = G_loc M_chirp f / c^3",
        "source_local_mass_ratio": str(mloc_ratio),
        "I_det_over_I_src": str(ratio),
        "screened_limit": str(screened),
        "source_is_locally_standard":
            "M_loc = M_tilde (1+a_A a_B)/(1+a_e^2) -> M_tilde for "
            "screened systems: the source IS standard in local units",
        "mass_exponents": {"general":str(exponent),
                           "step21":str(exponent.subs(orbital,1)),
                           "shared":str(exponent.subs(orbital,eps))},
        "detector_mass_ratio": str(sp.simplify(M_det/Mt)),
        "mapping_status": "Step 21 conformal source law gives inverse mass scaling in the screened limit. Invariant alone fixes M_det/M_loc = (1+z) G_loc,e/G_loc,o.",
        "propagation": "For static wells, ln(1+z)=ln(A_sp,o/A_sp,e)+ln(N_o/N_e). Conformal frequency conserved.",
        "raytrace_sweep_at_z0p1": rays,
        "absorber_sweep": forest,
        "bound_controls": bound_controls(),
        "observational_closure": {"LLR":"OPEN","SN_Ia":"OPEN"},
        "gw170817_shared_cone": gw170817_audit,
    }
    return out


if __name__ == "__main__":
    res = run()
    outdir = os.path.join(os.path.dirname(os.path.dirname(
        os.path.dirname(os.path.abspath(__file__)))), "results")
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, "step_70_siren_invariant.json")
    with open(path, "w") as f:
        json.dump(res, f, indent=2)
    for k, v in res.items():
        print(f"{k}: {v}")
    print(f"Saved {path}")
