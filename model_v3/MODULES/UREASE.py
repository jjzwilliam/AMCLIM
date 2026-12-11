"""Urease scheme for AMCLIM v1.1: urease factor M limiting urea hydrolysis.

Scheme by M. Rosiers (Nov 2026); exact-step port of the 'v4' branch of the urease
emulator (amu_engine.js, AMU.runField with AMU.mParams()), checked against it to 1e-6
(project folder: emulator_check/urease_M.py, singlepoint_urease_v2 notebook, section 3).

    M = [fb + (1-fb) E] / [1 + exp((T - T_act)/s_act)]
    dE/dt  = P0 phiT phiS Ba - kd(T) E
    dBa/dt = mu_max phiT phiS Ba (1 - Ba - Bd) - [d(T) + h(T)] Ba - r_dorm (1-s) Ba + r_wake s Bd + eps
    dBd/dt = r_dorm (1-s) Ba - r_wake s Bd - [delta d(T) + kappa h(T)] Bd

Every function works on numpy arrays of any shape (here [lat, lon] for one soil layer).
Temperatures in degC, rates in h-1, dt in hours, fertiliser N in g N m-2.

Use in LAND (switched on by CONFIG_urease):
    st = init_state(shape)                       # E = 1, Ba = Ba_ref, Bd = 0, SN = 0
    each hour, per soil layer:
        add_fertiliser(st, urea_N_gm2)           # urea N applied this hour
        M = step(st, T, WFPS, crop, dt=timestep, flooded=paddy_mask)
        hydrolysis rate with k_h*M

The update is exact for coefficients held constant over dt (operator splitting:
switching -> growth/death -> pool), so it stays positive and stable for any dt,
also at 55-60 degC where the heat kill reaches 1-10 h-1 (explicit Euler is not).
Keep dt = 1 h: with daily-mean temperature the 43 degC thresholds are hardly reached.
"""

import numpy as np

R_GAS = 8.314
K0 = 273.15

UREASE_PARAMS = dict(
    fb=0.0,                                   # stable, bound urease share
    T_half=(4.0, 37.0, 70.0),                 # degC, O'Toole & Morgan (1984)
    t_half_h=(543.0, 134.5, 3.46),            # h, lab half-lives at T_half
    kd_scale=3.0,                             # decay 3x the lab rates (fitted)
    Tmin=-1.0, Topt=32.5, Tmax=43.0,          # degC, cardinal temperatures of the makers
    mu_max=0.03,                              # h-1
    d_ref=6e-4, Ea_d=130e3,                   # h-1 at 25 degC; J mol-1
    dorm=0.1,                                 # delta: death of dormant relative to active
    k_kill=0.05, T_kill=50.0, dT_kill=2.0,    # acute heat kill, h-1 at 50 degC, e-fold per 2 K
    kill_dorm=0.1,                            # kappa: heat kill of dormant relative to active
    wA0=0.10, wA1=0.30,                       # WFPS: dormant below wA0, fully active above wA1
    r_dorm=0.2, r_wake=0.15,                  # h-1
    c0=0.2, n0=0.5, K_N=2.0, tau_N=20.0,      # supply: no crop, no fresh N, g N m-2, days
    eps=1e-4, B_floor=1e-3,                   # seeding (h-1) and floor of Ba
    T_act=43.0, s_act=2.0,                    # fast step; set T_act=None to switch off
    prodS=True,                               # supply also limits urease production
    Tref=20.0, Wref=0.5,                      # reference state where E = 1
)


def ctmi(T, Tmin, Topt, Tmax):
    """Rosso et al. (1993) cardinal-temperature function, 0..1."""
    T = np.asarray(T, dtype=float)
    num = (T - Tmax) * (T - Tmin) ** 2
    den = (Topt - Tmin) * ((Topt - Tmin) * (T - Topt) - (Topt - Tmax) * (Topt + Tmin - 2 * T))
    with np.errstate(divide='ignore', invalid='ignore'):
        f = np.clip(num / den, 0.0, 1.0)
    return np.where((T <= Tmin) | (T >= Tmax), 0.0, f)


def urease_decay(T, p=UREASE_PARAMS):
    """kd(T) in h-1: ln k piecewise linear in 1/T through the three lab half-lives, x kd_scale."""
    Tk = np.asarray(T, dtype=float) + K0
    x = 1.0 / (np.asarray(p['T_half']) + K0)
    lnk = np.log(np.log(2.0) / np.asarray(p['t_half_h']))
    s_low = (lnk[0] - lnk[1]) / (x[0] - x[1])     # T <= 37 degC  (Ea ~ 30 kJ mol-1)
    s_high = (lnk[2] - lnk[1]) / (x[2] - x[1])    # T >  37 degC  (Ea ~ 98 kJ mol-1)
    xi = 1.0 / Tk
    s = np.where(xi >= x[1], s_low, s_high)
    return p['kd_scale'] * np.exp(lnk[1] + s * (xi - x[1]))


def death(T, p=UREASE_PARAMS):
    return p['d_ref'] * np.exp(p['Ea_d'] / R_GAS * (1.0 / 298.15 - 1.0 / (np.asarray(T) + K0)))


def heat_kill(T, p=UREASE_PARAMS):
    return p['k_kill'] * np.exp((np.asarray(T) - p['T_kill']) / p['dT_kill'])


def reference(p=UREASE_PARAMS):
    """Ba_ref and P0 so that E = 1 at Tref, Wref (all makers active, supply = 1)."""
    T = p['Tref']
    fT = float(ctmi(T, p['Tmin'], p['Topt'], p['Tmax']))
    g = p['mu_max'] * fT
    L = float(death(T, p) + heat_kill(T, p))
    r = g - L
    Ba = max((r + np.sqrt(r * r + 4 * g * p['eps'])) / (2 * g), p['B_floor'])
    P0 = float(urease_decay(T, p)) / (fT * Ba)
    return Ba, P0


def init_state(shape, p=UREASE_PARAMS):
    Ba_ref, P0 = reference(p)
    return dict(E=np.ones(shape), Ba=np.full(shape, Ba_ref), Bd=np.zeros(shape),
                SN=np.zeros(shape), P0=P0)


def add_fertiliser(st, N_gm2):
    """Recent fertiliser N (g N m-2) feeds the makers; call when urea is applied."""
    st['SN'] = st['SN'] + N_gm2


def _riccati(B, r, q, dt):
    """Exact step of dB/dt = r B - q B^2 over dt."""
    small = np.abs(r) < 1e-12
    r_ = np.where(small, 1.0, r)
    e = np.exp(r_ * dt)
    exact = r_ * B * e / (r_ + q * B * (e - 1.0))
    return np.where(small, B / (1.0 + q * B * dt), exact)


def step(st, T, W, crop, dt=1.0, flooded=None, p=UREASE_PARAMS):
    """Advance Ba, Bd, E by dt hours and return M. T in degC, W = WFPS (0-1), crop 0/1."""
    T = np.asarray(T, dtype=float)
    # supply: crop C x recent fertiliser N (exponential memory, e-folding tau_N days)
    st['SN'] = st['SN'] * np.exp(-dt / (p['tau_N'] * 24.0))
    nS = 1.0 - np.exp(-st['SN'] / p['K_N'])
    phiS = (p['c0'] + (1 - p['c0']) * crop) * (p['n0'] + (1 - p['n0']) * nS)

    fT = ctmi(T, p['Tmin'], p['Topt'], p['Tmax'])
    s = np.clip((W - p['wA0']) / (p['wA1'] - p['wA0']), 0.0, 1.0)
    if flooded is not None:
        s = np.where(flooded, 1.0, s)

    # 1) switching between active and dormant: linear exchange, exact over dt
    Ba, Bd = st['Ba'], st['Bd']
    kD, kW = p['r_dorm'] * (1 - s), p['r_wake'] * s
    kt, Bt = kD + kW, Ba + Bd
    ok = (kt > 1e-12) & (Bt > 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        aeq = np.where(ok, kW / np.where(ok, kt, 1.0), 0.0)
        a1 = aeq + (Ba / np.where(ok, Bt, 1.0) - aeq) * np.exp(-kt * dt)
    Ba = np.where(ok, a1 * Bt, Ba)
    Bd = np.where(ok, Bt - Ba, Bd)

    # 2) growth and death of active makers (Riccati, exact), slow death of dormant ones
    g = p['mu_max'] * fT * phiS
    dA, hA = death(T, p), heat_kill(T, p)
    Ba = _riccati(Ba, g * (1 - Bd) - dA - hA, g, dt) + p['eps'] * dt
    Bd = Bd * np.exp(-(p['dorm'] * dA + p['kill_dorm'] * hA) * dt)
    Ba = np.maximum(Ba, p['B_floor'])
    Ba = np.where(Ba + Bd > 1, 1 - Bd, Ba)

    # 3) urease pool: dE/dt = P0 phiT phiS Ba - kd E, exact for constant coefficients
    kd = urease_decay(T, p)
    Einf = st['P0'] * fT * Ba * (phiS if p['prodS'] else 1.0) / kd
    E = Einf + (st['E'] - Einf) * np.exp(-kd * dt)

    # keep the previous state where the forcing is missing (e.g. ocean cells, NaN)
    ok_in = np.isfinite(T) & np.isfinite(W)
    st['Ba'] = np.where(ok_in, Ba, st['Ba'])
    st['Bd'] = np.where(ok_in, Bd, st['Bd'])
    st['E'] = np.where(ok_in, E, st['E'])

    # 4) urease factor
    M = p['fb'] + (1 - p['fb']) * E
    if p['T_act'] is not None:
        M = M / (1 + np.exp((T - p['T_act']) / p['s_act']))
    return M
