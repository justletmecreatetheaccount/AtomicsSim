# IMPORTS

from tqdm import tqdm
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

import molarMass as mM
import halfLife as hL
import crossSection as cS

# PARAMS

dt = 1e-4
E_fast = 1e6 #1 MeV
E_th = 0.025 #0.025 eV
eV = 1.602e-19
m_neutron = 1.675e-27 #kg
nu = 2 # Neutron production for each fission
v_fast = np.sqrt(2*E_fast*eV/m_neutron)
v_th = np.sqrt(2*E_th*eV/m_neutron)
N0 = 6.022e23
m_fuel = 25
barn = 1e-28
V = 10 # m3

S_CTRL_fast_max = 20 # 1/m
S_CTRL_th_max = 20 # 1/m

# Ordre des variables du vecteur d'état (y[:, i]) # dictionnaire pour pouvoir recuperer l'index...
STATE = {"Th2":0, "Th3":1, "Pa3":2, "U3":3, "U5":4, "U6":5, "U7":6, "U8":7, "U9":8, "Np9":9, "Pu9":10, "Pu0":11,
         "Pu1":12, "Pu2":13, "Pu3":14, "Am1":15, "Am2":16, "Am3":17, "Am4":18, "Am5":19, "Cm2":20, "Cm3":21, "Cm4":22, "Cm5":23,
         "n_fast":24, "n_th":25, "FP_str":26, "FP":27, "Xe5":28}

# Thorium chain : Th232 -> (n,g) -> Th233 -> (b-) -> Pa233 -> (b-) -> U233
S_c_fast_Th2 = cS.crossSection("Th232", "Capture", E_fast)[0] * barn
S_c_th_Th2 = cS.crossSection("Th232", "Capture", E_th)[0] * barn
S_f_fast_Th2 = cS.crossSection("Th232", "Fission", E_fast)[0] * barn
S_f_th_Th2 = cS.crossSection("Th232", "Fission", E_th)[0] * barn
hl_Th2 = hL.halfLife("Th232", "Alpha")
decay_Th2 = np.log(2) / hl_Th2
S_a_fast_Th2 = S_c_fast_Th2 + S_f_fast_Th2
S_a_th_Th2 = S_c_th_Th2 + S_f_th_Th2

S_c_fast_Th3 = cS.crossSection("Th233", "Capture", E_fast)[0] * barn
S_c_th_Th3 = cS.crossSection("Th233", "Capture", E_th)[0] * barn
S_f_fast_Th3 = cS.crossSection("Th233", "Fission", E_fast)[0] * barn
S_f_th_Th3 = cS.crossSection("Th233", "Fission", E_th)[0] * barn
hl_Th3 = hL.halfLife("Th233", "BetaMinus")
decay_Th3 = np.log(2) / hl_Th3
S_a_fast_Th3 = S_c_fast_Th3 + S_f_fast_Th3
S_a_th_Th3 = S_c_th_Th3 + S_f_th_Th3

S_c_fast_Pa3 = cS.crossSection("Pa233", "Capture", E_fast)[0] * barn
S_c_th_Pa3 = cS.crossSection("Pa233", "Capture", E_th)[0] * barn
S_f_fast_Pa3 = cS.crossSection("Pa233", "Fission", E_fast)[0] * barn
S_f_th_Pa3 = 0 #cS.crossSection("Pa233", "Fission", E_th)[0] * barn | This essentially does not happen (out of range of dataset)
hl_Pa3 = hL.halfLife("Pa233", "BetaMinus")
decay_Pa3 = np.log(2) / hl_Pa3
S_a_fast_Pa3 = S_c_fast_Pa3 + S_f_fast_Pa3
S_a_th_Pa3 = S_c_th_Pa3 + S_f_th_Pa3

S_c_fast_U3 = cS.crossSection("U233", "Capture", E_fast)[0] * barn
S_c_th_U3 = cS.crossSection("U233", "Capture", E_th)[0] * barn
S_f_fast_U3 = cS.crossSection("U233", "Fission", E_fast)[0] * barn
S_f_th_U3 = cS.crossSection("U233", "Fission", E_th)[0] * barn
hl_U3 = hL.halfLife("U233", "Alpha")
decay_U3 = np.log(2) / hl_U3
S_a_fast_U3 = S_c_fast_U3 + S_f_fast_U3
S_a_th_U3 = S_c_th_U3 + S_f_th_U3

S_c_fast_U5 = cS.crossSection("U235", "Capture", E_fast)[0] * barn
S_c_th_U5 = cS.crossSection("U235", "Capture", E_th)[0] * barn
S_f_fast_U5 = cS.crossSection("U235", "Fission", E_fast)[0] * barn
S_f_th_U5 = cS.crossSection("U235", "Fission", E_th)[0] * barn
hl_U5 = hL.halfLife("U235", "Alpha")
decay_U5 = np.log(2) / hl_U5
S_a_fast_U5 = S_c_fast_U5 + S_f_fast_U5
S_a_th_U5 = S_c_th_U5 + S_f_th_U5

S_c_fast_U6 = cS.crossSection("U236", "Capture", E_fast)[0] * barn
S_c_th_U6 = cS.crossSection("U236", "Capture", E_th)[0] * barn
S_f_fast_U6 = cS.crossSection("U236", "Fission", E_fast)[0] * barn
S_f_th_U6 = cS.crossSection("U236", "Fission", E_th)[0] * barn
hl_U6 = hL.halfLife("U236", "Alpha")
decay_U6 = np.log(2) / hl_U6
S_a_fast_U6 = S_c_fast_U6 + S_f_fast_U6
S_a_th_U6 = S_c_th_U6 + S_f_th_U6

S_c_fast_U7 = cS.crossSection("U237", "Capture", E_fast)[0] * barn
S_c_th_U7 = cS.crossSection("U237", "Capture", E_th)[0] * barn
S_f_fast_U7 = cS.crossSection("U237", "Fission", E_fast)[0] * barn
S_f_th_U7 = cS.crossSection("U237", "Fission", E_th)[0] * barn
hl_U7 = hL.halfLife("U237", "BetaMinus")
decay_U7 = np.log(2) / hl_U7
S_a_fast_U7 = S_c_fast_U7 + S_f_fast_U7
S_a_th_U7 = S_c_th_U7 + S_f_th_U7

S_c_fast_U8 = cS.crossSection("U238", "Capture", E_fast)[0] * barn
S_c_th_U8 = cS.crossSection("U238", "Capture", E_th)[0] * barn
S_f_fast_U8 = cS.crossSection("U238", "Fission", E_fast)[0] * barn
S_f_th_U8 = cS.crossSection("U238", "Fission", E_th)[0] * barn
hl_U8 = hL.halfLife("U238", "Alpha")
decay_U8 = np.log(2) / hl_U8
S_a_fast_U8 = S_c_fast_U8 + S_f_fast_U8
S_a_th_U8 = S_c_th_U8 + S_f_th_U8

S_c_fast_U9 = cS.crossSection("U239", "Capture", E_fast)[0] * barn
S_c_th_U9 = cS.crossSection("U239", "Capture", E_th)[0] * barn
S_f_fast_U9 = cS.crossSection("U239", "Fission", E_fast)[0] * barn
S_f_th_U9 = cS.crossSection("U239", "Fission", E_th)[0] * barn
hl_U9 = hL.halfLife("U239", "BetaMinus")
decay_U9 = np.log(2) / hl_U9
S_a_fast_U9 = S_c_fast_U9 + S_f_fast_U9
S_a_th_U9 = S_c_th_U9 + S_f_th_U9

S_c_fast_Np9 = cS.crossSection("Np239", "Capture", E_fast)[0] * barn
S_c_th_Np9 = cS.crossSection("Np239", "Capture", E_th)[0] * barn
S_f_fast_Np9 = cS.crossSection("Np239", "Fission", E_fast)[0] * barn
S_f_th_Np9 = cS.crossSection("Np239", "Fission", E_th)[0] * barn
hl_Np9 = hL.halfLife("Np239", "BetaMinus")
decay_Np9 = np.log(2) / hl_Np9
S_a_fast_Np9 = S_c_fast_Np9 + S_f_fast_Np9
S_a_th_Np9 = S_c_th_Np9 + S_f_th_Np9

S_c_fast_Pu9 = cS.crossSection("Pu239", "Capture", E_fast)[0] * barn
S_c_th_Pu9 = cS.crossSection("Pu239", "Capture", E_th)[0] * barn
S_f_fast_Pu9 = cS.crossSection("Pu239", "Fission", E_fast)[0] * barn
S_f_th_Pu9 = cS.crossSection("Pu239", "Fission", E_th)[0] * barn
hl_Pu9 = hL.halfLife("Pu239", "Alpha")
decay_Pu9 = np.log(2) / hl_Pu9
S_a_fast_Pu9 = S_c_fast_Pu9 + S_f_fast_Pu9
S_a_th_Pu9= S_c_th_Pu9 + S_f_th_Pu9

S_c_fast_Pu0 = cS.crossSection("Pu240", "Capture", E_fast)[0] * barn
S_c_th_Pu0 = cS.crossSection("Pu240", "Capture", E_th)[0] * barn
S_f_fast_Pu0 = cS.crossSection("Pu240", "Fission", E_fast)[0] * barn
S_f_th_Pu0 = cS.crossSection("Pu240", "Fission", E_th)[0] * barn
hl_Pu0 = hL.halfLife("Pu240", "Alpha")
decay_Pu0 = np.log(2) / hl_Pu0
S_a_fast_Pu0 = S_c_fast_Pu0 + S_f_fast_Pu0
S_a_th_Pu0 = S_c_th_Pu0 + S_f_th_Pu0

# ---------------- Plutonium : Pu241, Pu242, Pu243 ----------------
S_c_fast_Pu1 = cS.crossSection("Pu241", "Capture", E_fast)[0] * barn
S_c_th_Pu1 = cS.crossSection("Pu241", "Capture", E_th)[0] * barn
S_f_fast_Pu1 = cS.crossSection("Pu241", "Fission", E_fast)[0] * barn
S_f_th_Pu1 = cS.crossSection("Pu241", "Fission", E_th)[0] * barn
hl_Pu1 = hL.halfLife("Pu241", "BetaMinus") # -> Am241
decay_Pu1 = np.log(2) / hl_Pu1
S_a_fast_Pu1 = S_c_fast_Pu1 + S_f_fast_Pu1
S_a_th_Pu1 = S_c_th_Pu1 + S_f_th_Pu1

S_c_fast_Pu2 = cS.crossSection("Pu242", "Capture", E_fast)[0] * barn
S_c_th_Pu2 = cS.crossSection("Pu242", "Capture", E_th)[0] * barn
S_f_fast_Pu2 = cS.crossSection("Pu242", "Fission", E_fast)[0] * barn
S_f_th_Pu2 = cS.crossSection("Pu242", "Fission", E_th)[0] * barn
hl_Pu2 = hL.halfLife("Pu242", "Alpha") # Trop grand
decay_Pu2 = np.log(2) / hl_Pu2
S_a_fast_Pu2 = S_c_fast_Pu2 + S_f_fast_Pu2
S_a_th_Pu2 = S_c_th_Pu2 + S_f_th_Pu2

S_c_fast_Pu3 = cS.crossSection("Pu243", "Capture", E_fast)[0] * barn
S_c_th_Pu3 = cS.crossSection("Pu243", "Capture", E_th)[0] * barn
S_f_fast_Pu3 = cS.crossSection("Pu243", "Fission", E_fast)[0] * barn
S_f_th_Pu3 = cS.crossSection("Pu243", "Fission", E_th)[0] * barn
hl_Pu3 = hL.halfLife("Pu243", "BetaMinus") # -> Am243
decay_Pu3 = np.log(2) / hl_Pu3
S_a_fast_Pu3 = S_c_fast_Pu3 + S_f_fast_Pu3
S_a_th_Pu3 = S_c_th_Pu3 + S_f_th_Pu3

# ---------------- Américium : Am241 -> Am245 ----------------
S_c_fast_Am1 = cS.crossSection("Am241", "Capture", E_fast)[0] * barn
S_c_th_Am1 = cS.crossSection("Am241", "Capture", E_th)[0] * barn
S_f_fast_Am1 = cS.crossSection("Am241", "Fission", E_fast)[0] * barn
S_f_th_Am1 = cS.crossSection("Am241", "Fission", E_th)[0] * barn
hl_Am1 = hL.halfLife("Am241", "Alpha") # trop grand
decay_Am1 = np.log(2) / hl_Am1
S_a_fast_Am1 = S_c_fast_Am1 + S_f_fast_Am1
S_a_th_Am1 = S_c_th_Am1 + S_f_th_Am1

S_c_fast_Am2 = cS.crossSection("Am242", "Capture", E_fast)[0] * barn
S_c_th_Am2 = cS.crossSection("Am242", "Capture", E_th)[0] * barn
S_f_fast_Am2 = cS.crossSection("Am242", "Fission", E_fast)[0] * barn
S_f_th_Am2 = cS.crossSection("Am242", "Fission", E_th)[0] * barn
hl_Am2 = hL.halfLife("Am242", "BetaMinus") # supposée être la demi-vie TOTALE (~16 h)
decay_Am2 = np.log(2) / hl_Am2 # 0.827 beta- | 0.173 capture électronique
BR_Am2_beta = 0.827 # beta- -> Cm242
BR_Am2_EC = 0.173   # capture électronique -> Pu242
S_a_fast_Am2 = S_c_fast_Am2 + S_f_fast_Am2
S_a_th_Am2 = S_c_th_Am2 + S_f_th_Am2

S_c_fast_Am3 = cS.crossSection("Am243", "Capture", E_fast)[0] * barn
S_c_th_Am3 = cS.crossSection("Am243", "Capture", E_th)[0] * barn
S_f_fast_Am3 = cS.crossSection("Am243", "Fission", E_fast)[0] * barn
S_f_th_Am3 = cS.crossSection("Am243", "Fission", E_th)[0] * barn
hl_Am3 = hL.halfLife("Am243", "Alpha") # trop grand
decay_Am3 = np.log(2) / hl_Am3
S_a_fast_Am3 = S_c_fast_Am3 + S_f_fast_Am3
S_a_th_Am3 = S_c_th_Am3 + S_f_th_Am3

S_c_fast_Am4 = cS.crossSection("Am244", "Capture", E_fast)[0] * barn
S_c_th_Am4 = cS.crossSection("Am244", "Capture", E_th)[0] * barn
S_f_fast_Am4 = cS.crossSection("Am244", "Fission", E_fast)[0] * barn
S_f_th_Am4 = cS.crossSection("Am244", "Fission", E_th)[0] * barn
hl_Am4 = hL.halfLife("Am244", "BetaMinus") # -> Cm244
decay_Am4 = np.log(2) / hl_Am4
S_a_fast_Am4 = S_c_fast_Am4 + S_f_fast_Am4
S_a_th_Am4 = S_c_th_Am4 + S_f_th_Am4

S_c_fast_Am5 = cS.crossSection("Am245", "Capture", E_fast)[0] * barn # TENDL-2025 (pas de data pour JEFF-4.0)
S_c_th_Am5 = cS.crossSection("Am245", "Capture", E_th)[0] * barn # TENDL-2025 (pas de data pour JEFF-4.0)
S_f_fast_Am5 = cS.crossSection("Am245", "Fission", E_fast)[0] * barn # TENDL-2025 (pas de data pour JEFF-4.0)
S_f_th_Am5 = cS.crossSection("Am245", "Fission", E_th)[0] * barn # TENDL-2025 (pas de data pour JEFF-4.0)
hl_Am5 = hL.halfLife("Am245", "BetaMinus") # -> Cm245
decay_Am5 = np.log(2) / hl_Am5
S_a_fast_Am5 = S_c_fast_Am5 + S_f_fast_Am5
S_a_th_Am5 = S_c_th_Am5 + S_f_th_Am5

# ---------------- Curium : Cm242 -> Cm245 (pas de désintégration beta) ----------------
S_c_fast_Cm2 = cS.crossSection("Cm242", "Capture", E_fast)[0] * barn
S_c_th_Cm2 = cS.crossSection("Cm242", "Capture", E_th)[0] * barn
S_f_fast_Cm2 = cS.crossSection("Cm242", "Fission", E_fast)[0] * barn
S_f_th_Cm2 = cS.crossSection("Cm242", "Fission", E_th)[0] * barn
hl_Cm2 = hL.halfLife("Cm242", "Alpha") # trop grand
decay_Cm2 = np.log(2) / hl_Cm2
S_a_fast_Cm2 = S_c_fast_Cm2 + S_f_fast_Cm2
S_a_th_Cm2 = S_c_th_Cm2 + S_f_th_Cm2

S_c_fast_Cm3 = cS.crossSection("Cm243", "Capture", E_fast)[0] * barn
S_c_th_Cm3 = cS.crossSection("Cm243", "Capture", E_th)[0] * barn
S_f_fast_Cm3 = cS.crossSection("Cm243", "Fission", E_fast)[0] * barn
S_f_th_Cm3 = cS.crossSection("Cm243", "Fission", E_th)[0] * barn
hl_Cm3 = hL.halfLife("Cm245", "Alpha") # trop grand
decay_Cm3 = np.log(2) / hl_Cm3
S_a_fast_Cm3 = S_c_fast_Cm3 + S_f_fast_Cm3
S_a_th_Cm3 = S_c_th_Cm3 + S_f_th_Cm3

S_c_fast_Cm4 = cS.crossSection("Cm244", "Capture", E_fast)[0] * barn
S_c_th_Cm4 = cS.crossSection("Cm244", "Capture", E_th)[0] * barn
S_f_fast_Cm4 = cS.crossSection("Cm244", "Fission", E_fast)[0] * barn
S_f_th_Cm4 = cS.crossSection("Cm244", "Fission", E_th)[0] * barn
hl_Cm4 = hL.halfLife("Cm245", "Alpha") # trop grand
decay_Cm4 = np.log(2) / hl_Cm4
S_a_fast_Cm4 = S_c_fast_Cm4 + S_f_fast_Cm4
S_a_th_Cm4 = S_c_th_Cm4 + S_f_th_Cm4

S_c_fast_Cm5 = cS.crossSection("Cm245", "Capture", E_fast)[0] * barn
S_c_th_Cm5 = cS.crossSection("Cm245", "Capture", E_th)[0] * barn
S_f_fast_Cm5 = cS.crossSection("Cm245", "Fission", E_fast)[0] * barn
S_f_th_Cm5 = cS.crossSection("Cm245", "Fission", E_th)[0] * barn
hl_Cm5 = hL.halfLife("Cm245", "Alpha") # trop grand
decay_Cm5 = np.log(2) / hl_Cm5
S_a_fast_Cm5 = S_c_fast_Cm5 + S_f_fast_Cm5
S_a_th_Cm5 = S_c_th_Cm5 + S_f_th_Cm5

S_c_fast_Xe5 = cS.crossSection("Xe135", "Capture", E_fast)[0] * barn
S_c_th_Xe5 = cS.crossSection("Xe135", "Capture", E_th)[0] * barn
hl_Xe5 = hL.halfLife("Xe135", "BetaMinus")
decay_Xe5 = np.log(2) / hl_Xe5

decay_FP_str = np.log(2)
decay_n_fast = np.log(2)/(5e-4)

# UTILS CLASS (Fuel, FP, PID)

class Fuel:
    def __init__(self):
        # MOX : PuO2 + UO2 + ThO2
        self.U235 = 0.03
        self.U238 = 0.97
        self.Pu239 = 0
        self.Th232 = 0

    @property
    def total(self):
        return self.U235 + self.U238 + self.Pu239 + self.Th232

class FP:
    def __init__(self):
        self.Xe135 = 0.05
        self.FP = 0.95

    @property
    def total(self):
        return self.Xe135 + self.FP

class Params:
    def __init__(self, delayed_neutro = True, control_rod = True, poison = True, actinides = True, thorium = True):
        self.delayed_neutron = delayed_neutro
        self.control_rod = control_rod
        self.poison = poison
        self.actinides = actinides
        self.thorium = thorium

class PID:
    def __init__(self, Kp, Ki, Kd):
        self.Kp = Kp
        self.Ki = Ki
        self.Kd = Kd
        self.integral = 0
        self.prev_error = 0

    def update(self, error, dt, u_prev, u_min = -np.inf, u_max = np.inf, rate=np.inf):
        derivative = (error - self.prev_error) / dt if dt > 0 else 0
        u_unsat = self.Kp * error + self.Ki * self.integral + self.Kd * derivative

        du = np.clip(u_unsat - u_prev, -rate * dt, rate * dt)
        u = np.clip(u_prev + du, u_min, u_max)

        self.integral += (error + (1 / self.Kp) * (u - u_unsat)) * dt  # anti-windup # Back-calculation
        self.prev_error = error
        return u

# PRINT & PLOT

def print_data(fuelCompo):
    # Claude 
    print("=== Paramètres généraux ===")
    print(f"E_fast    = {E_fast:.3e} eV")
    print(f"E_th      = {E_th:.3e} eV")
    print(f"m_neutron = {m_neutron:.3e} kg")
    print(f"nu        = {nu}")
    print(f"v_fast    = {v_fast:.3e} m/s")
    print(f"v_th      = {v_th:.3e} m/s")

    # Noyaux fissiles / fertiles : capture, fission, absorption
    nuclides = {
        "U233":  (S_c_fast_U3,  S_c_th_U3,  S_f_fast_U3,  S_f_th_U3,  S_a_fast_U3,  S_a_th_U3,  decay_U3, hl_U3, S_c_fast_U3/S_f_fast_U3, S_c_th_U3/S_f_th_U3, S_a_th_U3/S_a_fast_U3),
        "U235":  (S_c_fast_U5,  S_c_th_U5,  S_f_fast_U5,  S_f_th_U5,  S_a_fast_U5,  S_a_th_U5,  decay_U5, hl_U5, S_c_fast_U5/S_f_fast_U5, S_c_th_U5/S_f_th_U5, S_a_th_U5/S_a_fast_U5),
        "U236":  (S_c_fast_U6,  S_c_th_U6,  S_f_fast_U6,  S_f_th_U6,  S_a_fast_U6,  S_a_th_U6,  decay_U6, hl_U6, S_c_fast_U6/S_f_fast_U6, S_c_th_U6/S_f_th_U6, S_a_th_U6/S_a_fast_U6),
        "U237":  (S_c_fast_U7,  S_c_th_U7,  S_f_fast_U7,  S_f_th_U7,  S_a_fast_U7,  S_a_th_U7,  decay_U7, hl_U7, S_c_fast_U7/S_f_fast_U7, S_c_th_U7/S_f_th_U7, S_a_th_U7/S_a_fast_U7),
        "U238":  (S_c_fast_U8,  S_c_th_U8,  S_f_fast_U8,  S_f_th_U8,  S_a_fast_U8,  S_a_th_U8,  decay_U8, hl_U8, S_c_fast_U8/S_f_fast_U8, S_c_th_U8/S_f_th_U8, S_a_th_U8/S_a_fast_U8),
        "U239":  (S_c_fast_U9,  S_c_th_U9,  S_f_fast_U9,  S_f_th_U9,  S_a_fast_U9,  S_a_th_U9,  decay_U9, hl_U9, S_c_fast_U9/S_f_fast_U9, S_c_th_U9/S_f_th_U9, S_a_th_U9/S_a_fast_U9),
        "Np239": (S_c_fast_Np9, S_c_th_Np9, S_f_fast_Np9, S_f_th_Np9, S_a_fast_Np9, S_a_th_Np9, decay_Np9, hl_Np9, S_c_fast_Np9/S_f_fast_Np9, S_c_th_Np9/S_f_th_Np9, S_a_th_Np9/S_a_fast_Np9),
        "Pu239": (S_c_fast_Pu9, S_c_th_Pu9, S_f_fast_Pu9, S_f_th_Pu9, S_a_fast_Pu9, S_a_th_Pu9, decay_Pu9, hl_Pu9, S_c_fast_Pu9/S_f_fast_Pu9, S_c_th_Pu9/S_f_th_Pu9, S_a_th_Pu9/S_a_fast_Pu9),
        "Pu240": (S_c_fast_Pu0, S_c_th_Pu0, S_f_fast_Pu0, S_f_th_Pu0, S_a_fast_Pu0, S_a_th_Pu0, decay_Pu0, hl_Pu0, S_c_fast_Pu0/S_f_fast_Pu0, S_c_th_Pu0/S_f_th_Pu0, S_a_th_Pu0/S_a_fast_Pu0),
        # actidines
        "Pu241": (S_c_fast_Pu1, S_c_th_Pu1, S_f_fast_Pu1, S_f_th_Pu1, S_a_fast_Pu1, S_a_th_Pu1, decay_Pu1, hl_Pu1, S_c_fast_Pu1 / S_f_fast_Pu1, S_c_th_Pu1 / S_f_th_Pu1, S_a_th_Pu1 / S_a_fast_Pu1),
        "Pu242": (S_c_fast_Pu2, S_c_th_Pu2, S_f_fast_Pu2, S_f_th_Pu2, S_a_fast_Pu2, S_a_th_Pu2, decay_Pu2, hl_Pu2, S_c_fast_Pu2 / S_f_fast_Pu2, S_c_th_Pu2 / S_f_th_Pu2, S_a_th_Pu2 / S_a_fast_Pu2),
        "Pu243": (S_c_fast_Pu3, S_c_th_Pu3, S_f_fast_Pu3, S_f_th_Pu3, S_a_fast_Pu3, S_a_th_Pu3, decay_Pu3, hl_Pu3, S_c_fast_Pu3 / S_f_fast_Pu3, S_c_th_Pu3 / S_f_th_Pu3, S_a_th_Pu3 / S_a_fast_Pu3),
        "Am241": (S_c_fast_Am1, S_c_th_Am1, S_f_fast_Am1, S_f_th_Am1, S_a_fast_Am1, S_a_th_Am1, decay_Am1, hl_Am1, S_c_fast_Am1 / S_f_fast_Am1, S_c_th_Am1 / S_f_th_Am1, S_a_th_Am1 / S_a_fast_Am1),
        "Am242": (S_c_fast_Am2, S_c_th_Am2, S_f_fast_Am2, S_f_th_Am2, S_a_fast_Am2, S_a_th_Am2, decay_Am2, hl_Am2, S_c_fast_Am2 / S_f_fast_Am2, S_c_th_Am2 / S_f_th_Am2, S_a_th_Am2 / S_a_fast_Am2),
        "Am243": (S_c_fast_Am3, S_c_th_Am3, S_f_fast_Am3, S_f_th_Am3, S_a_fast_Am3, S_a_th_Am3, decay_Am3, hl_Am3, S_c_fast_Am3 / S_f_fast_Am3, S_c_th_Am3 / S_f_th_Am3, S_a_th_Am3 / S_a_fast_Am3),
        "Am244": (S_c_fast_Am4, S_c_th_Am4, S_f_fast_Am4, S_f_th_Am4, S_a_fast_Am4, S_a_th_Am4, decay_Am4, hl_Am4, S_c_fast_Am4 / S_f_fast_Am4, S_c_th_Am4 / S_f_th_Am4, S_a_th_Am4 / S_a_fast_Am4),
        "Am245": (S_c_fast_Am5, S_c_th_Am5, S_f_fast_Am5, S_f_th_Am5, S_a_fast_Am5, S_a_th_Am5, decay_Am5, hl_Am5, S_c_fast_Am5 / S_f_fast_Am5, S_c_th_Am5 / S_f_th_Am5, S_a_th_Am5 / S_a_fast_Am5),
        "Cm242": (S_c_fast_Cm2, S_c_th_Cm2, S_f_fast_Cm2, S_f_th_Cm2, S_a_fast_Cm2, S_a_th_Cm2, decay_Cm2, hl_Cm2, S_c_fast_Cm2 / S_f_fast_Cm2, S_c_th_Cm2 / S_f_th_Cm2, S_a_th_Cm2 / S_a_fast_Cm2),
        "Cm243": (S_c_fast_Cm3, S_c_th_Cm3, S_f_fast_Cm3, S_f_th_Cm3, S_a_fast_Cm3, S_a_th_Cm3, decay_Cm3, hl_Cm3, S_c_fast_Cm3 / S_f_fast_Cm3, S_c_th_Cm3 / S_f_th_Cm3, S_a_th_Cm3 / S_a_fast_Cm3),
        "Cm244": (S_c_fast_Cm4, S_c_th_Cm4, S_f_fast_Cm4, S_f_th_Cm4, S_a_fast_Cm4, S_a_th_Cm4, decay_Cm4, hl_Cm4, S_c_fast_Cm4 / S_f_fast_Cm4, S_c_th_Cm4 / S_f_th_Cm4, S_a_th_Cm4 / S_a_fast_Cm4),
        "Cm245": (S_c_fast_Cm5, S_c_th_Cm5, S_f_fast_Cm5, S_f_th_Cm5, S_a_fast_Cm5, S_a_th_Cm5, decay_Cm5, hl_Cm5, S_c_fast_Cm5 / S_f_fast_Cm5, S_c_th_Cm5 / S_f_th_Cm5, S_a_th_Cm5 / S_a_fast_Cm5),
        # thorium chain
        "Th232": (S_c_fast_Th2, S_c_th_Th2, S_f_fast_Th2, S_f_th_Th2, S_a_fast_Th2, S_a_th_Th2, decay_Th2, hl_Th2, S_c_fast_Th2/S_f_fast_Th2, S_c_th_Th2/S_f_th_Th2, S_a_th_Th2/S_a_fast_Th2), # ignore decay -> no Ra8
        "Th233": (S_c_fast_Th3, S_c_th_Th3, S_f_fast_Th3, S_f_th_Th3, S_a_fast_Th3, S_a_th_Th3, decay_Th3, hl_Th3, S_c_fast_Th3/S_f_fast_Th3, S_c_th_Th3/S_f_th_Th3, S_a_th_Th3/S_a_fast_Th3),
        "Pa233": (S_c_fast_Pa3, S_c_th_Pa3, S_f_fast_Pa3, S_f_th_Pa3, S_a_fast_Pa3, S_a_th_Pa3, decay_Pa3, hl_Pa3, S_c_fast_Pa3/S_f_fast_Pa3, S_c_th_Pa3/S_f_th_Pa3, S_a_th_Pa3/S_a_fast_Pa3),
        "U233":  (S_c_fast_U3,  S_c_th_U3,  S_f_fast_U3,  S_f_th_U3,  S_a_fast_U3,  S_a_th_U3,  decay_U3, hl_U3, S_c_fast_U3/S_f_fast_U3, S_c_th_U3/S_f_th_U3, S_a_th_U3/S_a_fast_U3), # ignore decay -> no Th9
    }
    header = rf"{'Noyau':<7}{'Σc fast':>12}{'Σc th':>12}{'Σf fast':>12}{'Σf th':>12}{'Σa fast':>12}{'Σa th':>12}{'decay':>12}{'hl (s)':>12}{"Σc/Σf fast":>12}{"Σc/Σf th":>12}{"Σa_th/Σa_f":>12}"
    print("\n=== Sections efficaces ===")
    print(header)
    print("-" * len(header))
    for name, vals in nuclides.items():
        print(f"{name:<7}" + "".join(f"{v:>12.3e}" for v in vals))

    print(f"{'Xe135':<7}{S_c_fast_Xe5:>12.3e}{S_c_th_Xe5:>12.3e}"
          f"{'-':>12}{'-':>12}{S_c_fast_Xe5:>12.3e}{S_c_th_Xe5:>12.3e}{decay_Xe5:>12.3e}{hl_Xe5:>12.3e}{'-':>12}{'-':>12}{'-':>12}")

    print("\n=== Composition du combustible ===")
    m, N = compute_initial_conditions(fuelCompo, m_fuel)
    print(f"U235: {fuelCompo.U235:.2%}, U238: {fuelCompo.U238:.2%}, Pu239: {fuelCompo.Pu239:.2%}, Th232: {fuelCompo.Th232:.2%}")
    print(f"Masses initiales (kg): U235: {m['U5']:.3e}, U238: {m['U8']:.3e}, Pu239: {m['Pu9']:.3e}, Th232: {m['Th2']:.3e}")
    print(f"Nombres de noyaux initiaux: U235: {N['U5']:.3e}, U238: {N['U8']:.3e}, Pu239: {N['Pu9']:.3e}, Th232: {N['Th2']:.3e}")
    print(f"Total mass of fuel: {m_fuel:.3e} kg")
    print(f"Total number of nuclei: {sum(N.values()):.3e}")

plt.rcParams.update({
    "font.size": 14,           # taille de base (texte, ticks par défaut)
    "axes.titlesize": 18,      # titre
    "axes.labelsize": 16,      # labels des axes
    "xtick.labelsize": 13,     # graduations x
    "ytick.labelsize": 13,     # graduations y
    "legend.fontsize": 12,     # légende
    "figure.titlesize": 20,    # suptitle
})

def plot_results(t, y, isotopes, power=None, control=None, title="Evolution of Nuclei in the Reactor", save=False, save_name="result"):
    print(y.shape)
    Y = {name: y[:, i] for name, i in STATE.items()}

    fig, ax = plt.subplots(figsize=(14, 8))
    for i, (key, label) in enumerate(isotopes.items()):
        ax.plot(t, Y[key], label=label, color=plt.cm.tab20(i))
    ax.plot(t, Y["n_fast"], label='Fast Neutrons', linestyle=':')
    ax.plot(t, Y["n_th"], label='Thermal Neutrons', linestyle=':')

    if(power is not None): ax.plot(t, power, label='Power (W)', color='k', linewidth=1.5, linestyle='--')
    if(control is not None):
        ax2 = ax.twinx()
        ax2.plot(t, control, label='Control u', color='crimson', linewidth=1.5, linestyle='--')
        ax2.set_ylabel('Control u', color='crimson')
        ax2.tick_params(axis='y', colors='crimson')

    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Number of nuclei")
    ax.set_title(title)
    ax.legend(loc='center left', bbox_to_anchor=(1.02, 0.5), ncol=1, frameon=True)
    ax.grid()
    ax.set_xscale("log")
    ax.set_yscale("log")
    # plt.ylim(bottom=1)
    fig.tight_layout()
    if (save): plt.savefig(f"figures/{save_name}.pdf")
    plt.show()

def plot_simple_result(t, y, save=False):
    isotopes = {"U5": "U235", "U8": "U238", "U9": "U239",
                "Np9": "Np239",
                "Pu9": "Pu239", "Pu0": "Pu240"}
    plot_results(t, y, isotopes, save=save, save_name="simple_result")

def plot_actinides(t, y, save=False):
    isotopes = {"Pu1": "Pu241", "Pu2": "Pu242", "Pu3": "Pu243",
                "Am1": "Am241", "Am2": "Am242", "Am3": "Am243", "Am4": "Am244", "Am5": "Am245",
                "Cm2": "Cm242", "Cm3": "Cm243", "Cm4": "Cm244", "Cm5": "Cm245"}

    plot_results(t, y, isotopes, save=save, save_name="actinides", title="Evolution of Actinides in the Reactor")

def plot_k(t, y, save=False):
    n_fast = y[:, 6]
    n_th = y[:, 7]
    k_eff = compute_multiplication_factor(n_fast, n_th)
    plt.plot(t,k_eff, label="$K_{eff}$")
    plt.legend()
    plt.loglog()
    if(save): plt.savefig("figures/k_eff.pdf")
    plt.show()

def plot_n(t, y, save=False):
    n_fast = y[:, 6]
    n_th = y[:, 7]
    plt.plot(t,n_fast, "C1", label="$N_{fast}$")
    plt.plot(t,n_th, "C2", label="$N_{th}$")
    plt.legend()
    plt.loglog()
    if(save): plt.savefig("figures/neutrons.pdf")
    plt.show()

def plot_control_and_power(t, u, P, save=False):
    fig, ax1 = plt.subplots()
    ax2 = ax1.twinx()

    ax1.plot(t, P, "C0", label="Thermal Power (MW)")
    ax1.hlines(3000, t[0], t[-1], linestyles="dashed", colors="black", label="Target Power (MW)")
    ax2.plot(t, u, "C1", label="controls")

    ax1.set_xlabel("time")
    ax1.set_ylabel("Thermal Power (MW)", color="C0")
    ax2.set_ylabel("controls", color="C1")
    # ax2.set_ylim(0, 1)
    # ax1.set_xscale('log')
    if(save): plt.savefig("figures/control_and_power.pdf")
    plt.show()


def plot_absorption_shares(t, y, save=False):
    #Mistral
    """Stacked share of the total neutron absorption rate per species, over time."""
    Y = {name: y[:, i] for name, i in STATE.items()}
    n_fast, n_th = Y["n_fast"], Y["n_th"]
    Xe5 = Y["Xe5"]
    phi_f = n_fast * v_fast
    phi_t = n_th * v_th

    rates = {
        "U235":  Y["U5"]  * (S_a_fast_U5  * phi_f + S_a_th_U5  * phi_t),
        "U238":  Y["U8"]  * (S_a_fast_U8  * phi_f + S_a_th_U8  * phi_t),
        "U236":  Y["U6"]  * (S_a_fast_U6  * phi_f + S_a_th_U6  * phi_t),
        "U237":  Y["U7"]  * (S_a_fast_U7  * phi_f + S_a_th_U7  * phi_t),
        "U239":  Y["U9"]  * (S_a_fast_U9  * phi_f + S_a_th_U9  * phi_t),
        "Np239": Y["Np9"] * (S_a_fast_Np9 * phi_f + S_a_th_Np9 * phi_t),
        "Pu239": Y["Pu9"] * (S_a_fast_Pu9 * phi_f + S_a_th_Pu9 * phi_t),
        "Pu240": Y["Pu0"] * (S_a_fast_Pu0 * phi_f + S_a_th_Pu0 * phi_t),
        "Pu241": Y["Pu1"] * (S_a_fast_Pu1 * phi_f + S_a_th_Pu1 * phi_t),
        "Pu242": Y["Pu2"] * (S_a_fast_Pu2 * phi_f + S_a_th_Pu2 * phi_t),
        "Pu243": Y["Pu3"] * (S_a_fast_Pu3 * phi_f + S_a_th_Pu3 * phi_t),
        "Am241": Y["Am1"] * (S_a_fast_Am1 * phi_f + S_a_th_Am1 * phi_t),
        "Am242": Y["Am2"] * (S_a_fast_Am2 * phi_f + S_a_th_Am2 * phi_t),
        "Am243": Y["Am3"] * (S_a_fast_Am3 * phi_f + S_a_th_Am3 * phi_t),
        "Am244": Y["Am4"] * (S_a_fast_Am4 * phi_f + S_a_th_Am4 * phi_t),
        "Am245": Y["Am5"] * (S_a_fast_Am5 * phi_f + S_a_th_Am5 * phi_t),
        "Cm242": Y["Cm2"] * (S_a_fast_Cm2 * phi_f + S_a_th_Cm2 * phi_t),
        "Cm243": Y["Cm3"] * (S_a_fast_Cm3 * phi_f + S_a_th_Cm3 * phi_t),
        "Cm244": Y["Cm4"] * (S_a_fast_Cm4 * phi_f + S_a_th_Cm4 * phi_t),
        "Cm245": Y["Cm5"] * (S_a_fast_Cm5 * phi_f + S_a_th_Cm5 * phi_t),
        "Th232": Y["Th2"] * (S_a_fast_Th2 * phi_f + S_a_th_Th2 * phi_t),
        "Th233": Y["Th3"] * (S_a_fast_Th3 * phi_f + S_a_th_Th3 * phi_t),
        "Pa233": Y["Pa3"] * (S_a_fast_Pa3 * phi_f + S_a_th_Pa3 * phi_t),
        "U233":  Y["U3"]  * (S_a_fast_U3  * phi_f + S_a_th_U3  * phi_t),
        "Xe135": Y["Xe5"] * (S_c_fast_Xe5 * phi_f + S_c_th_Xe5 * phi_t),
    }

    total = sum(rates.values())
    order = sorted(rates, key=lambda k: rates[k][-1], reverse=True)  # biggest at the bottom
    shares = [rates[k] / total for k in order]

    fig, ax = plt.subplots(figsize=(12, 7))
    ax.stackplot(t, *shares, labels=order)
    ax.set_xlabel("time [s]")
    ax.set_ylabel("share of total absorption rate")
    ax.set_xlim(t[0], t[-1])
    ax.legend(loc="center left", bbox_to_anchor=(1.0, 0.5), ncol=2)
    plt.tight_layout()
    if(save): plt.savefig("figures/absorption_share.pdf")
    plt.show()

    print("Final absorption shares:")
    for k in order:
        print(f"  {k:<6} {rates[k][-1] / total[-1]:.3e}")

def plot_halflives(save=False):
    """Horizontal bar chart of all half-lives, log scale, simulation window highlighted."""
    hl = {
        "FP (model)": 1.0,  # assignment value, not from db
        "Th233": hl_Th3,
        "U239": hl_U9,
        "Xe135": hl_Xe5,
        "Np239": hl_Np9,
        "U237": hl_U7,
        "Pa233": hl_Pa3,
        "Pu241": hl_Pu1,
        "Pu243": hl_Pu3,
        "Am242": hl_Am2,
        "Am244": hl_Am4,
        "Am245": hl_Am5,
        "Pu240": hl_Pu0,
        "Pu239": hl_Pu9,
        "U236": hl_U6,
        "U235": hl_U5,
        "U238": hl_U8,
        "U233": hl_U3,
        "Th232": hl_Th2,
    }
    t_sim = 200  # s

    items = sorted(hl.items(), key=lambda kv: kv[1])   # shortest at the bottom
    names = [k for k, _ in items]
    vals  = [v for _, v in items]

    def color(v):
        if v <= t_sim:      return "C0"   # quasi-instantaneous, always equilibrated
        if v <= 1e7:        return "C1"   # evolves on/near the simulation window
        return "C3"                          # frozen for all practical purposes
    colors = [color(v) for v in vals]

    fig, ax = plt.subplots(figsize=(9, 6))
    ax.barh(names, vals, color=colors)
    ax.set_xscale("log")
    ax.axvspan(0.3, t_sim, color="black", alpha=0.15, label="simulation window (200 s)")

    for name, v in zip(names, vals):  # value labels
        label = f"{v / 3.156e7:.2g} yr" if v > 3e7 else f"{v:.2g} s"
        ax.text(v * 1.3, name, " " + label, va="center", fontsize=8)

    ax.set_xlabel("half-life [s], log scale")
    ax.set_xlim(0.3, 3e18)
    ax.legend(loc="lower right")
    plt.tight_layout()
    if(save): plt.savefig("figures/halflifes.pdf")
    plt.show()


# REACTOR FUNCTIONS

def function(t, X, u, FP_class, params:Params):
    (Th2, Th3, Pa3, U3, U5, U6, U7, U8, U9, Np9, Pu9, Pu0,
     Pu1, Pu2, Pu3, Am1, Am2, Am3, Am4, Am5, Cm2, Cm3, Cm4, Cm5,
     n_fast, n_th, FP_str, FP, Xe5) = X
    phi_th = n_th * v_th
    phi_fast = n_fast * v_fast

    new_U5 = -U5 * (S_a_fast_U5 * phi_fast + S_a_th_U5 * phi_th + decay_U5)
    new_U6 = U5 * (S_c_fast_U5 * phi_fast + S_c_th_U5 * phi_th) - U6 * (S_a_fast_U6 * phi_fast + S_a_th_U6 * phi_th + decay_U6)
    new_U7 = U6 * (S_c_fast_U6 * phi_fast + S_c_th_U6 * phi_th) - U7 * (S_a_fast_U7 * phi_fast + S_a_th_U7 * phi_th + decay_U7)
    new_U8 = U7 * (S_c_fast_U7 * phi_fast + S_c_th_U7 * phi_th) - U8 * (S_a_fast_U8 * phi_fast + S_a_th_U8 * phi_th + decay_U8)
    new_U9 = U8 * (S_c_fast_U8 * phi_fast + S_c_th_U8 * phi_th) - U9 * (S_a_fast_U9 * phi_fast + S_a_th_U9 * phi_th + decay_U9)
    new_Np9 = U9 * decay_U9 - Np9 * (S_a_fast_Np9 * phi_fast + S_a_th_Np9 * phi_th + decay_Np9)
    new_Pu9 = Np9 * decay_Np9 - Pu9 * (S_a_fast_Pu9 * phi_fast + S_a_th_Pu9 * phi_th + decay_Pu9)
    new_Pu0 = Pu9 * (S_c_fast_Pu9 * phi_fast + S_c_th_Pu9 * phi_th) - Pu0 * (decay_Pu0 + S_a_fast_Pu0 * phi_fast + S_a_th_Pu0 * phi_th)

    Sum_fission = U5 * (S_f_fast_U5 * phi_fast + S_f_th_U5 * phi_th)+ U6 * (S_f_fast_U6 * phi_fast + S_f_th_U6 * phi_th) + U7 * (S_f_fast_U7 * phi_fast + S_f_th_U7 * phi_th) + U8 * (S_f_fast_U8 * phi_fast + S_f_th_U8 * phi_th) + U9 * (S_f_fast_U9 * phi_fast + S_f_th_U9 * phi_th) \
                + Np9 * (S_f_fast_Np9 * phi_fast + S_f_th_Np9 * phi_th) \
                + Pu9 * (S_f_fast_Pu9 * phi_fast + S_f_th_Pu9 * phi_th) + Pu0 * (S_f_fast_Pu0 * phi_fast + S_f_th_Pu0 * phi_th)

    Sum_absorption_fast = U5 * (S_a_fast_U5 * phi_fast) + U6 * (S_a_fast_U6 * phi_fast) + U7 * (S_a_fast_U7 * phi_fast) + U8 * (S_a_fast_U8 * phi_fast) + U9 * (S_a_fast_U9 * phi_fast) \
                        + Np9 * (S_a_fast_Np9 * phi_fast) \
                        + Pu9 * (S_a_fast_Pu9 * phi_fast) + Pu0 * (S_a_fast_Pu0 * phi_fast)

    Sum_absorption_th = U5 * (S_a_th_U5 * phi_th) + U6 * (S_a_th_U6 * phi_th) + U7 * (S_a_th_U7 * phi_th) + U8 * (S_a_th_U8 * phi_th) + U9 * (S_a_th_U9 * phi_th) \
                      + Np9 * (S_a_th_Np9 * phi_th) \
                      + Pu9 * (S_a_th_Pu9 * phi_th) + Pu0 * (S_a_th_Pu0 * phi_th)

    new_FP_str = 0
    new_FP = decay_FP_str * FP_str
    new_Xe5 = 0

    new_n_fast = (nu * Sum_fission - Sum_absorption_fast) / V - n_fast * decay_n_fast
    new_n_th = n_fast * decay_n_fast - Sum_absorption_th / V

    if(params.delayed_neutron):
        new_FP_str += FP_class.FP * nu * Sum_fission - decay_FP_str * FP_str
        new_n_fast += decay_FP_str * FP_str / V

    if(params.control_rod):
        lambda_fast = u * S_CTRL_fast_max * v_fast
        lambda_th = u * S_CTRL_th_max * v_th * 1e-4

        new_n_fast -= n_fast * lambda_fast
        new_n_th -= n_th * lambda_th

    if(params.poison):
        new_FP += Xe5 * (decay_Xe5 + S_c_fast_Xe5 * phi_fast + S_c_th_Xe5 * phi_th)
        new_Xe5 += 2*FP_class.Xe135 * nu * Sum_fission - Xe5 * (decay_Xe5 + S_c_fast_Xe5 * phi_fast + S_c_th_Xe5 * phi_th)
        new_n_fast -= Xe5 * S_c_fast_Xe5 * phi_fast / V
        new_n_th -= Xe5 * S_c_th_Xe5 * phi_th / V


    # actinides
    new_Pu1 = 0; new_Pu2 = 0; new_Pu3 = 0
    new_Am1 = 0; new_Am2 = 0; new_Am3 = 0; new_Am4 = 0; new_Am5 = 0
    new_Cm2 = 0; new_Cm3 = 0; new_Cm4 = 0; new_Cm5 = 0
    if(params.actinides):
        # Plutonium
        new_Pu1 = Pu0 * (S_c_fast_Pu0 * phi_fast + S_c_th_Pu0 * phi_th) - Pu1 * (S_a_fast_Pu1 * phi_fast + S_a_th_Pu1 * phi_th + decay_Pu1)
        new_Pu2 = Pu1 * (S_c_fast_Pu1 * phi_fast + S_c_th_Pu1 * phi_th) + BR_Am2_EC * decay_Am2 * Am2 - Pu2 * (S_a_fast_Pu2 * phi_fast + S_a_th_Pu2 * phi_th)
        new_Pu3 = Pu2 * (S_c_fast_Pu2 * phi_fast + S_c_th_Pu2 * phi_th) - Pu3 * (S_a_fast_Pu3 * phi_fast + S_a_th_Pu3 * phi_th + decay_Pu3)

        # Americium
        new_Am1 = Pu1 * decay_Pu1 - Am1 * (S_a_fast_Am1 * phi_fast + S_a_th_Am1 * phi_th)
        new_Am2 = Am1 * (S_c_fast_Am1 * phi_fast + S_c_th_Am1 * phi_th) - Am2 * (S_a_fast_Am2 * phi_fast + S_a_th_Am2 * phi_th + decay_Am2)
        new_Am3 = Am2 * (S_c_fast_Am2 * phi_fast + S_c_th_Am2 * phi_th) + Pu3 * decay_Pu3 - Am3 * (S_a_fast_Am3 * phi_fast + S_a_th_Am3 * phi_th)
        new_Am4 = Am3 * (S_c_fast_Am3 * phi_fast + S_c_th_Am3 * phi_th) - Am4 * (S_a_fast_Am4 * phi_fast + S_a_th_Am4 * phi_th + decay_Am4)
        new_Am5 = Am4 * (S_c_fast_Am4 * phi_fast + S_c_th_Am4 * phi_th) - Am5 * (S_a_fast_Am5 * phi_fast + S_a_th_Am5 * phi_th + decay_Am5)

        # Curium
        new_Cm2 = BR_Am2_beta * decay_Am2 * Am2 - Cm2 * (S_a_fast_Cm2 * phi_fast + S_a_th_Cm2 * phi_th)
        new_Cm3 = Cm2 * (S_c_fast_Cm2 * phi_fast + S_c_th_Cm2 * phi_th) - Cm3 * (S_a_fast_Cm3 * phi_fast + S_a_th_Cm3 * phi_th)
        new_Cm4 = Cm3 * (S_c_fast_Cm3 * phi_fast + S_c_th_Cm3 * phi_th) + Am4 * decay_Am4 - Cm4 * (S_a_fast_Cm4 * phi_fast + S_a_th_Cm4 * phi_th)
        new_Cm5 = Cm4 * (S_c_fast_Cm4 * phi_fast + S_c_th_Cm4 * phi_th) + Am5 * decay_Am5 - Cm5 * (S_a_fast_Cm5 * phi_fast + S_a_th_Cm5 * phi_th)

        Sum_fission += Pu1 * (S_f_fast_Pu1 * phi_fast + S_f_th_Pu1 * phi_th) + Pu2 * (S_f_fast_Pu2 * phi_fast + S_f_th_Pu2 * phi_th) + Pu3 * (S_f_fast_Pu3 * phi_fast + S_f_th_Pu3 * phi_th) \
                     + Am1 * (S_f_fast_Am1 * phi_fast + S_f_th_Am1 * phi_th) + Am2 * (S_f_fast_Am2 * phi_fast + S_f_th_Am2 * phi_th) + Am3 * (S_f_fast_Am3 * phi_fast + S_f_th_Am3 * phi_th) + Am4 * (S_f_fast_Am4 * phi_fast + S_f_th_Am4 * phi_th) + Am5 * (S_f_fast_Am5 * phi_fast + S_f_th_Am5 * phi_th) \
                     + Cm2 * (S_f_fast_Cm2 * phi_fast + S_f_th_Cm2 * phi_th) + Cm3 * (S_f_fast_Cm3 * phi_fast + S_f_th_Cm3 * phi_th) + Cm4 * (S_f_fast_Cm4 * phi_fast + S_f_th_Cm4 * phi_th) + Cm5 * (S_f_fast_Cm5 * phi_fast + S_f_th_Cm5 * phi_th)

        Sum_absorption_fast += Pu1 * (S_a_fast_Pu1 * phi_fast) + Pu2 * (S_a_fast_Pu2 * phi_fast) + Pu3 * (S_a_fast_Pu3 * phi_fast) \
                            + Am1 * (S_a_fast_Am1 * phi_fast) + Am2 * (S_a_fast_Am2 * phi_fast) + Am3 * (S_a_fast_Am3 * phi_fast) + Am4 * (S_a_fast_Am4 * phi_fast) + Am5 * (S_a_fast_Am5 * phi_fast) \
                            + Cm2 * (S_a_fast_Cm2 * phi_fast) + Cm3 * (S_a_fast_Cm3 * phi_fast) + Cm4 * (S_a_fast_Cm4 * phi_fast) + Cm5 * (S_a_fast_Cm5 * phi_fast)

        Sum_absorption_th += Pu1 * (S_a_th_Pu1 * phi_th) + Pu2 * (S_a_th_Pu2 * phi_th) + Pu3 * (S_a_th_Pu3 * phi_th) \
                          + Am1 * (S_a_th_Am1 * phi_th) + Am2 * (S_a_th_Am2 * phi_th) + Am3 * (S_a_th_Am3 * phi_th) + Am4 * (S_a_th_Am4 * phi_th) + Am5 * (S_a_th_Am5 * phi_th) \
                          + Cm2 * (S_a_th_Cm2 * phi_th) + Cm3 * (S_a_th_Cm3 * phi_th) + Cm4 * (S_a_th_Cm4 * phi_th) + Cm5 * (S_a_th_Cm5 * phi_th)

    # thorium
    new_U3 = 0
    new_Th2 = 0; new_Th3 = 0
    new_Pa3 = 0
    if(params.thorium):
        new_U3 = Pa3 * decay_Pa3 - U3 * (S_a_fast_U3 * phi_fast + S_a_th_U3 * phi_th)  # ignored decay
        new_Th2 = -Th2 * (S_a_fast_Th2 * phi_fast + S_a_th_Th2 * phi_th)  # ignored decay check absorption
        new_Th3 = Th2 * (S_c_fast_Th2 * phi_fast + S_c_th_Th2 * phi_th) - Th3 * (S_a_fast_Th3 * phi_fast + S_a_th_Th3 * phi_th + decay_Th3)
        new_Pa3 = Th3 * decay_Th3 - Pa3 * (S_a_fast_Pa3 * phi_fast + S_a_th_Pa3 * phi_th + decay_Pa3)

        Sum_fission += U3 * (S_f_fast_U3 * phi_fast + S_f_th_U3 * phi_th) \
                    + Th2 * (S_f_fast_Th2 * phi_fast + S_f_th_Th2 * phi_th) + Th3 * (S_f_fast_Th3 * phi_fast + S_f_th_Th3 * phi_th)

        Sum_absorption_fast += U3 * (S_a_fast_U3 * phi_fast) \
                            + Pa3 * (S_a_fast_Pa3 * phi_fast) \
                            + Th2 * (S_a_fast_Th2 * phi_fast) + Th3 * (S_a_fast_Th3 * phi_fast)

        Sum_absorption_th += U3 * (S_a_th_U3 * phi_th) \
                          + Pa3 * (S_a_th_Pa3 * phi_th) \
                          + Th2 * (S_a_th_Th2 * phi_th) + Th3 * (S_a_th_Th3 * phi_th)

    P_fission = Sum_fission * 200 # MeV/s
    P_FP_stab = decay_FP_str * FP_str * 7.5 # MeV/s -> 2PF avec 15 MeV => 7.5 MeV
    P_fast2th = n_fast * decay_n_fast * V * (E_fast - E_th) * 1e-6

    P_tot = (P_fission + P_FP_stab + P_fast2th) * eV

    return (new_Th2, new_Th3, new_Pa3, new_U3, new_U5, new_U6, new_U7, new_U8, new_U9, new_Np9, new_Pu9, new_Pu0,
            new_Pu1, new_Pu2, new_Pu3, new_Am1, new_Am2, new_Am3, new_Am4, new_Am5, new_Cm2, new_Cm3, new_Cm4, new_Cm5,
            new_n_fast, new_n_th, new_FP_str, new_FP, new_Xe5, P_tot)

def euler_explicite(f, y0, t0, tf, P_target:int, pid:PID, FPCompo:FP, params:Params):
    n_steps = int(round((tf-t0) / dt))
    t = np.empty(n_steps + 1)
    y = np.empty((n_steps + 1, len(y0)))
    P = np.empty(n_steps + 1)
    u = np.empty(n_steps + 1)

    t[0] = t0
    y[0] = y0
    u[0] = 0

    for k in range(n_steps):
        func = f(t[k], y[k], u[k], FPCompo, params)
        P[k] = func[-1]

        dydt = np.array(func[:-1])
        t[k+1] = t[k] + dt
        y[k+1] = y[k] + dt * dydt

        # control
        # e = np.log(P[k] / P_target) # u0 = umin = 0.0 PID(0.0001179, 0.00253, 0.0)
        e = (P[k] - P_target) / P_target # idem... comme la difference est trop faible, on peut la lineariser ! (car u_stable = 9e-6)
        u[k + 1] = pid.update(e, dt, u[k], 0.0, 1.0, 0.05)

    P[-1] = f(t[-1], y[-1], u[-1], FPCompo, params)[-1]
    return t, y, u, P

def compute_initial_conditions(fuelCompo, m_fuel):
    MU5 = mM.molarMass("U235")
    MU8 = mM.molarMass("U238")
    MPu9 = mM.molarMass("Pu239")
    MTh2 = mM.molarMass("Th232")
    MO = mM.molarMass("O16")

    xU5 = MU5 / (MU5 + 2 * MO)
    xU8 = MU8 / (MU8 + 2 * MO)
    xPu9 = MPu9 / (MPu9 + 2 * MO)
    xTh2 = MTh2 / (MTh2 + 2 * MO)

    mU5 = xU5 * fuelCompo.U235 * m_fuel
    mU8 = xU8 * fuelCompo.U238 * m_fuel
    mPu9 = xPu9 * fuelCompo.Pu239 * m_fuel
    mTh2 = xTh2 * fuelCompo.Th232 * m_fuel
    m = {"U5": mU5, "U8": mU8, "Pu9": mPu9, "Th2": mTh2}

    NU5 = mU5 / MU5 * N0
    NU8 = mU8 / MU8 * N0
    NPu9 = mPu9 / MPu9 * N0
    NTh2 = mTh2 / MTh2 * N0
    N = {"U5": NU5, "U8": NU8, "Pu9": NPu9, "Th2": NTh2}

    return m, N


def reactorModel(fuelCompo, FPCompo, t_final, n_th_init, n_fa_init, mTot, params:Params = Params()):

    """
    Computes the evolution of the species in the reactor, and compute the power evolution in time
    :param fuelCompo: class
    :param FPCompo: class
            FPCompo.Xe135: percentage of FP that are considered as poison (in this project, we assume only
                Xe135 is produced as a poison)
            FPCompo.FP: percentage of FP that are considered "others fission products" of U235 (assume only one isotope
                different than Xe135 is produced by the fission)
    :param t_final: double
            final time of the simulation in seconds [s]
    :param n_th_init: double
            initial number of thermal neutrons
    :param n_fa_init: double
            initial number of fast neutrons
    :param mTot: double
            total number of kg of fuel at the initial state in [kg]
    :param params: Params
            Settings of the reactor model (with/without poison, thorium chain, actinides, etc.)
    :return fuelBurnup: array
            depending on the fuel, returns the burnup
    """
    if FPCompo.total > 1.0 :
        print(f"Fission products fractions are wrong. Producing {FPCompo.Xe135 + FPCompo.Xe135} times what you should")
    if fuelCompo.total > 1.0 :
        print(f"Fuel composition fractions are wrong.")

    m, N_init = compute_initial_conditions(fuelCompo, mTot)
    y0 = np.zeros(len(STATE))
    y0[STATE["Th2"]] = N_init["Th2"]
    y0[STATE["U5"]] = N_init["U5"]
    y0[STATE["U8"]] = N_init["U8"]
    y0[STATE["Pu9"]] = N_init["Pu9"]
    y0[STATE["n_fast"]] = n_fa_init
    y0[STATE["n_th"]] = n_th_init

    t0, tf = 1e-4, t_final
    t, y, u, P = euler_explicite(function, y0, t0, tf, 3000, PID(0.0001179, 0.00253, 0.0), FPCompo, params)

    # Plot graphs if you want

    # burn up -> 1/m * integral de 0 à t de P_th(t') dt' # en GWj/kg
    m = sum(m.values())
    E = np.cumsum(P) * dt / 86400  # MW·s -> MWd
    FB = E / m
    return FB[-1]

def compute_multiplication_factor(n_fast, n_th):
    n = n_fast + n_th
    k_eff = n[1:] / n[:-1]
    return k_eff

def compute_reactivity(k):
    return (k-1)/k

def save_data(t, y, u, P):
    header = ["t", "P", *STATE]
    df = pd.DataFrame(y, columns=header[2:])
    df.insert(0, header[0], t)
    df.insert(1, header[1], P)
    df.to_csv("ResultTH.csv")
    return df
