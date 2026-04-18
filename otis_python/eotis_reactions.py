"""
eotis_reactions.py - E-OTIS Extended Reaction Module

Implements QUAL2E-style coupled water quality reactions on top of the OTIS
transient storage model. This module converts the MATLAB E-OTIS code
(TSMandR_runmodel.m) by Xu et al.

The 9 interacting state variables are:
    1. Algae (Chlorophyll-a biomass)
    2. Dissolved Oxygen (DO)
    3. CBOD (Carbonaceous Biochemical Oxygen Demand)
    4. Organic Nitrogen (Org-N)
    5. Ammonia Nitrogen (NH3-N)
    6. Nitrite Nitrogen (NO2-N)
    7. Nitrate Nitrogen (NO3-N)
    8. Organic Phosphorus (Org-P)
    9. Dissolved Phosphorus (Diss-P)

Key processes:
    - Algal growth (light/nutrient-limited), respiration, and settling
    - DO: reaeration, photosynthesis, respiration, CBOD oxidation, nitrification, SOD
    - Nitrogen cycle: Org-N hydrolysis -> NH3 -> NO2 -> NO3, algal uptake
    - Phosphorus cycle: Org-P decay -> Diss-P, benthos release, algal uptake
    - Temperature-dependent rate coefficients (Arrhenius)
"""

import numpy as np
from dataclasses import dataclass, field


@dataclass
class ReachParams:
    """Physical reach parameters for E-OTIS."""
    reach_length: float = 140.0   # m
    depth: float = 0.32           # m (mean flow depth)
    discharge: float = 0.306      # m3/s
    daylength: float = 12.0       # hours
    radiation: float = 10.0       # MJ/m2 (total solar radiation)
    temperature: float = 9.5      # deg C (water temperature)


@dataclass
class BackgroundConc:
    """Background (initial) concentrations for 9 species [mg/L]."""
    algae: float = 5.95
    do: float = 7.0
    nh3n: float = 0.1
    no2n: float = 0.05
    no3n: float = 4.0
    dissp: float = 0.27
    cbod: float = 0.0
    orgn: float = 0.0
    orgp: float = 0.0


@dataclass
class ReactionParams:
    """QUAL2E reaction parameters for E-OTIS.

    All rate constants are at 20 degC. Temperature adjustment uses
    Arrhenius: rate(T) = rate(20) * theta^(T - 20)
    """
    # Light extinction
    lambda0: float = 0.581      # non-algal portion [1/m]
    lambda1: float = 0.0088     # linear algal self-shading [1/(m * ug Chla/L)]
    lambda2: float = 0.054      # nonlinear algal self-shading

    # Stoichiometric ratios
    ai0: float = 10.0     # Chla/algal biomass [ug-Chla/mg-A]
    ai1: float = 0.2      # N fraction of algae [mg-N/mg-A]
    ai2: float = 0.1      # P fraction of algae [mg-P/mg-A]
    ai3: float = 1.6      # O2 production per algal photosynthesis [mg-O2/mg-A]
    ai4: float = 2.0      # O2 uptake per algal respiration [mg-O2/mg-A]
    ai5: float = 3.5      # O2 uptake per NH3 oxidation [mg-O2/mg-N]
    ai6: float = 1.07     # O2 uptake per NO2 oxidation [mg-O2/mg-N]

    # Half-saturation constants
    k_n: float = 0.02     # nitrogen [mg-N/L]
    k_p: float = 0.025    # phosphorus [mg-P/L]
    k_l: float = 0.75     # light [MJ/m2*hr]
    k_nx: float = 0.025   # ammonium preference [mg/L]

    # Algal kinetics
    tfact: float = 0.3    # fraction PAR of total solar radiation
    mumax: float = 3.0    # max specific growth rate at 20C [1/day]
    thgra: float = 1.047  # theta for growth rate
    rhoq: float = 0.001   # respiration rate at 20C [1/day]
    thrho: float = 1.047  # theta for respiration

    # Settling rates
    rs1: float = 0.001    # algal settling [1/day]
    thrs1: float = 1.024
    rs4: float = 0.05     # organic-N settling [1/day]
    thrs4: float = 1.024
    rs5: float = 0.05     # organic-P settling [1/day]
    thrs5: float = 1.024

    # Benthos source rates
    rs2: float = 0.001    # dissolved-P benthos source [mg-P/(m2*day)]
    thrs2: float = 1.074
    rs3: float = 0.5      # NH3-N benthos source [mg-N/(m2*day)]
    thrs3: float = 1.074

    # CBOD and reaeration
    rk1: float = 1.71     # CBOD deoxygenation [1/day]
    thrk1: float = 1.047
    rk2: float = 50.0     # reaeration [1/day]
    thrk2: float = 1.024
    rk3: float = 0.36     # CBOD settling [1/day]
    thrk3: float = 1.024
    rk4: float = 2.0      # sediment oxygen demand [mg-O2/(m2*day)]
    thrk4: float = 1.06

    # Nitrification
    bc1: float = 0.55     # NH3 -> NO2 [1/day]
    thbc1: float = 1.083
    bc2: float = 1.1      # NO2 -> NO3 [1/day]
    thbc2: float = 1.047

    # Hydrolysis
    bc3: float = 0.21     # Org-N -> NH3 [1/day]
    thbc3: float = 1.047
    bc4: float = 0.35     # Org-P -> Diss-P [1/day]
    thbc4: float = 1.047


def compute_temperature_adjusted(rp, T):
    """Compute all temperature-adjusted rate constants.

    Arrhenius: rate(T) = rate(20) * theta^(T-20)

    Returns dict of adjusted rates.
    """
    dT = T - 20.0
    return {
        'rhoq': rp.rhoq * rp.thrho ** dT,
        'rs1': rp.rs1 * rp.thrs1 ** dT,
        'rs2': rp.rs2 * rp.thrs2 ** dT,
        'rs3': rp.rs3 * rp.thrs3 ** dT,
        'rs4': rp.rs4 * rp.thrs4 ** dT,
        'rs5': rp.rs5 * rp.thrs5 ** dT,
        'rk1': rp.rk1 * rp.thrk1 ** dT,
        'rk2': rp.rk2 * rp.thrk2 ** dT,
        'rk3': rp.rk3 * rp.thrk3 ** dT,
        'rk4': rp.rk4 * rp.thrk4 ** dT,
        'bc3': rp.bc3 * rp.thbc3 ** dT,
        'bc4': rp.bc4 * rp.thbc4 ** dT,
    }


def do_saturation(T):
    """Dissolved oxygen saturation concentration [mg/L] as function of temperature.

    Benson & Krause (1984) formula, also used in QUAL2E.
    """
    Tk = T + 273.15
    ln_soxy = (-139.34410
               + 1.575701e5 / Tk
               - 6.642308e7 / Tk**2
               + 1.243800e10 / Tk**3
               - 8.621949e11 / Tk**4)
    return np.exp(ln_soxy)


def compute_reactions_mc(conc, rp, reach, adj):
    """Compute reaction source/sink terms for the MAIN CHANNEL.

    Parameters
    ----------
    conc : dict with keys 'algae','do','cbod','orgn','nh3n','no2n','no3n','orgp','dissp'
        Each value is an ndarray of shape (nx,) — interior segment concentrations.
    rp : ReactionParams
    reach : ReachParams
    adj : dict of temperature-adjusted rates

    Returns
    -------
    dCdt : dict with same keys as conc, each ndarray (nx,) in [mg/L/day]
    """
    alg = conc['algae']
    do_ = conc['do']
    cbod = conc['cbod']
    orgn = conc['orgn']
    nh3 = conc['nh3n']
    no2 = conc['no2n']
    no3 = conc['no3n']
    orgp = conc['orgp']
    dp = conc['dissp']
    depth = reach.depth
    T = reach.temperature

    # --- Algal growth ---
    # Light extinction
    lam = rp.lambda0 + rp.lambda1 * rp.ai0 * alg + rp.lambda2 * (rp.ai0 * alg) ** (2.0/3.0)

    # Nutrient limitation (Monod)
    total_n = no3 + no2 + nh3
    f_n = total_n / (total_n + rp.k_n + 1e-30)
    f_p = dp / (dp + rp.k_p + 1e-30)

    # Light attenuation (depth-averaged, Smith 1936)
    algi = reach.radiation * rp.tfact / reach.daylength
    safe_lam = np.maximum(lam * depth, 1e-30)
    fl_1 = (1.0 / safe_lam) * np.log((rp.k_l + algi) /
                                       (rp.k_l + algi * np.exp(-lam * depth)))
    f_l = 0.92 * (reach.daylength / 24.0) * fl_1

    # Growth rate
    gra = rp.mumax * f_l * np.minimum(f_n, f_p)
    gra_T = gra * rp.thgra ** (T - 20.0)

    # Ammonia preference factor (f1)
    denom1 = (rp.k_nx + nh3) * (rp.k_nx + nh3) + 1e-30
    denom2 = (nh3 + no3 + 1e-30) * (rp.k_nx + no3 + 1e-30)
    f1 = (nh3 * no3) / denom1 + (nh3 * rp.k_nx) / denom2

    # DO correction for nitrification
    cordo = 1.0 - np.exp(-0.6 * do_)
    bc1_mod = rp.bc1 * cordo
    bc2_mod = rp.bc2 * cordo

    soxy = do_saturation(T)

    # --- Reaction rates [mg/L/day] ---
    # Algae
    dAlg = gra_T * alg - adj['rhoq'] * alg - adj['rs1'] / depth * alg

    # Dissolved Oxygen
    dDO = (adj['rk2'] * (soxy - do_)
           + (rp.ai3 * gra_T - rp.ai4 * adj['rhoq']) * alg
           - adj['rk1'] * cbod
           - adj['rk4'] / (depth * 1000.0)
           - rp.ai5 * bc1_mod * rp.thbc1 ** (T - 20) * nh3
           - rp.ai6 * bc2_mod * rp.thbc2 ** (T - 20) * no2)

    # CBOD
    dCBOD = -(adj['rk1'] * cbod - adj['rk3'] * cbod)

    # Organic Nitrogen
    dOrgN = rp.ai1 * adj['rhoq'] * alg - adj['bc3'] * orgn - adj['rs4'] * orgn

    # Ammonia Nitrogen
    dNH3 = (adj['bc3'] * orgn
            - bc1_mod * rp.thbc1 ** (T - 20) * nh3
            + adj['rs3'] / (depth * 1000.0)
            - f1 * rp.ai1 * alg * gra_T)

    # Nitrite Nitrogen
    dNO2 = (bc1_mod * rp.thbc1 ** (T - 20) * nh3
            - bc2_mod * rp.thbc2 ** (T - 20) * no2)

    # Nitrate Nitrogen
    dNO3 = (bc2_mod * rp.thbc2 ** (T - 20) * no2
            - (1.0 - f1) * rp.ai1 * alg * gra_T)

    # Organic Phosphorus
    dOrgP = rp.ai2 * adj['rhoq'] * alg - adj['bc4'] * orgp - adj['rs5'] * orgp

    # Dissolved Phosphorus
    dDissP = (adj['bc4'] * orgp
              + adj['rs2'] / (depth * 1000.0)
              - rp.ai2 * gra_T * alg)

    return {
        'algae': dAlg, 'do': dDO, 'cbod': dCBOD,
        'orgn': dOrgN, 'nh3n': dNH3, 'no2n': dNO2, 'no3n': dNO3,
        'orgp': dOrgP, 'dissp': dDissP,
    }


def compute_reactions_sz(conc, rp, reach, adj):
    """Compute reaction source/sink terms for the STORAGE ZONE.

    Same as main channel but WITHOUT algal settling (rs1 term).
    """
    alg = conc['algae']
    do_ = conc['do']
    cbod = conc['cbod']
    orgn = conc['orgn']
    nh3 = conc['nh3n']
    no2 = conc['no2n']
    no3 = conc['no3n']
    orgp = conc['orgp']
    dp = conc['dissp']
    depth = reach.depth
    T = reach.temperature

    lam = rp.lambda0 + rp.lambda1 * rp.ai0 * alg + rp.lambda2 * (rp.ai0 * alg) ** (2.0/3.0)
    total_n = no3 + no2 + nh3
    f_n = total_n / (total_n + rp.k_n + 1e-30)
    f_p = dp / (dp + rp.k_p + 1e-30)

    algi = reach.radiation * rp.tfact / reach.daylength
    safe_lam = np.maximum(lam * depth, 1e-30)
    fl_1 = (1.0 / safe_lam) * np.log((rp.k_l + algi) /
                                       (rp.k_l + algi * np.exp(-lam * depth)))
    f_l = 0.92 * (reach.daylength / 24.0) * fl_1
    gra = rp.mumax * f_l * np.minimum(f_n, f_p)
    gra_T = gra * rp.thgra ** (T - 20.0)

    denom1 = (rp.k_nx + nh3) * (rp.k_nx + nh3) + 1e-30
    denom2 = (nh3 + no3 + 1e-30) * (rp.k_nx + no3 + 1e-30)
    f1 = (nh3 * no3) / denom1 + (nh3 * rp.k_nx) / denom2

    cordo = 1.0 - np.exp(-0.6 * do_)
    bc1_mod = rp.bc1 * cordo
    bc2_mod = rp.bc2 * cordo
    soxy = do_saturation(T)

    # No settling (rs1) in storage zone
    dAlg = gra_T * alg - adj['rhoq'] * alg

    dDO = (adj['rk2'] * (soxy - do_)
           + (rp.ai3 * gra_T - rp.ai4 * adj['rhoq']) * alg
           - adj['rk1'] * cbod
           - adj['rk4'] / (depth * 1000.0)
           - rp.ai5 * bc1_mod * rp.thbc1 ** (T - 20) * nh3
           - rp.ai6 * bc2_mod * rp.thbc2 ** (T - 20) * no2)

    dCBOD = -(adj['rk1'] * cbod - adj['rk3'] * cbod)
    dOrgN = rp.ai1 * adj['rhoq'] * alg - adj['bc3'] * orgn - adj['rs4'] * orgn
    dNH3 = (adj['bc3'] * orgn - bc1_mod * rp.thbc1 ** (T - 20) * nh3
            + adj['rs3'] / (depth * 1000.0) - f1 * rp.ai1 * alg * gra_T)
    dNO2 = bc1_mod * rp.thbc1 ** (T - 20) * nh3 - bc2_mod * rp.thbc2 ** (T - 20) * no2
    dNO3 = bc2_mod * rp.thbc2 ** (T - 20) * no2 - (1.0 - f1) * rp.ai1 * alg * gra_T
    dOrgP = rp.ai2 * adj['rhoq'] * alg - adj['bc4'] * orgp - adj['rs5'] * orgp
    dDissP = adj['bc4'] * orgp + adj['rs2'] / (depth * 1000.0) - rp.ai2 * gra_T * alg

    return {
        'algae': dAlg, 'do': dDO, 'cbod': dCBOD,
        'orgn': dOrgN, 'nh3n': dNH3, 'no2n': dNO2, 'no3n': dNO3,
        'orgp': dOrgP, 'dissp': dDissP,
    }


# List of species names (order matters for matrix indexing)
SPECIES = ['algae', 'do', 'cbod', 'orgn', 'nh3n', 'no2n', 'no3n', 'orgp', 'dissp']
