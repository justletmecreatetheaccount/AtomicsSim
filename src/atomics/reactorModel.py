import numpy as np
import sys
import matplotlib.pyplot as plt

import molarMass as mM
import halfLife as hL
import crossSection as cS

E_fast = 1e6 #1 MeV
E_th = 0.025 #0.025 eV
m_neutron = 1.675e-27 #kg
nu = 2 # Neutron production for each fission
v_fast = np.sqrt(2*E_fast/m_neutron)
v_th = np.sqrt(2*E_th/m_neutron)

S_c_fast_U5 = cS.crossSection("U235", "Capture", E_fast)
S_c_th_U5 = cS.crossSection("U235", "Capture", E_th)
S_f_fast_U5 = cS.crossSection("U235", "Fission", E_fast)
S_f_th_U5 = cS.crossSection("U235", "Fission", E_th)
decay_U5 = 0
S_a_fast_U5 = S_c_fast_U5 + S_f_fast_U5
S_a_th_U5 = S_c_th_U5 + S_f_th_U5

S_c_fast_U8 = cS.crossSection("U238", "Capture", E_fast)
S_c_th_U8 = cS.crossSection("U238", "Capture", E_th)
S_f_fast_U8 = cS.crossSection("U238", "Fission", E_fast)
S_f_th_U8 = cS.crossSection("U238", "Fission", E_th)
decay_U8 = 0
S_a_fast_U8 = S_c_fast_U8 + S_f_fast_U8
S_a_th_U8 = S_c_th_U8 + S_f_th_U8

S_c_fast_U9 = cS.crossSection("U239", "Capture", E_fast)
S_c_th_U9 = cS.crossSection("U239", "Capture", E_th)
S_f_fast_U9 = cS.crossSection("U239", "Fission", E_fast)
S_f_th_U9 = cS.crossSection("U239", "Fission", E_th)
decay_U9 = 0
S_a_fast_U9 = S_c_fast_U9 + S_f_fast_U9
S_a_th_U9 = S_c_th_U9 + S_f_th_U9

S_c_fast_Np9 = cS.crossSection("Np239", "Capture", E_fast)
S_c_th_Np9 = cS.crossSection("Np239", "Capture", E_th)
S_f_fast_Np9 = cS.crossSection("Np239", "Fission", E_fast)
S_f_th_Np9 = cS.crossSection("Np239", "Fission", E_th)
decay_Np9 = 0
S_a_fast_Np9 = S_c_fast_Np9 + S_f_fast_Np9
S_a_th_Np9 = S_c_th_Np9 + S_f_th_Np9

S_c_fast_Pu9 = cS.crossSection("Pu239", "Capture", E_fast)
S_c_th_Pu9 = cS.crossSection("Pu239", "Capture", E_th)
S_f_fast_Pu9 = cS.crossSection("Pu239", "Fission", E_fast)
S_f_th_Pu9 = cS.crossSection("Pu239", "Fission", E_th)
decay_Pu9 = 0
S_a_fast_Pu9 = S_c_fast_Pu9 + S_f_fast_Pu9
S_a_th_Pu9= S_c_th_Pu9 + S_f_th_Pu9

S_c_fast_Pu0 = cS.crossSection("Pu240", "Capture", E_fast)
S_c_th_Pu0 = cS.crossSection("Pu240", "Capture", E_th)
S_f_fast_Pu0 = cS.crossSection("Pu240", "Fission", E_fast)
S_f_th_Pu0 = cS.crossSection("Pu240", "Fission", E_th)
decay_Pu0 = 0
S_a_fast_Pu0 = S_c_fast_Pu0 + S_f_fast_Pu0
S_a_th_Pu0 = S_c_th_Pu0 + S_f_th_Pu0

S_c_fast_Xe5 = cS.crossSection("Xe135", "Capture", E_fast)
S_c_th_Xe5 = cS.crossSection("Xe135", "Capture", E_th)
decay_Xe5 = 0

poison = 1

def function(X):
    U5, U8, U9, Np9, Pu9, Pu0, n_fast, n_th, FP_str, FP, Xe5 = X
    phi_th = n_th * v_th
    phi_fast = n_fast * v_fast

    new_U5 = -U5 * (S_a_fast_U5 * phi_fast + S_a_th_U5 * phi_th + decay_U5)
    new_U8 = -U8 * (S_a_fast_U8 * phi_fast + S_a_th_U8 * phi_th + decay_U8)
    new_U9 = -U9 * (S_a_fast_U9 * phi_fast + S_a_th_U9 * phi_th + decay_U9) + U8 * (S_f_fast_U8 * phi_fast + S_f_th_U8 * phi_th)
    new_Np9 = U9 * decay_U9 - Np9 * (S_a_fast_Np9 * phi_fast + S_a_th_Np9 * phi_th + decay_Np9)
    new_Pu9 = Np9 * decay_Np9 - Np9 * (S_a_fast_Pu9 * phi_fast + S_a_th_Pu9 * phi_th + decay_Pu9)
    new_Pu0 = Pu9 * (S_f_fast_Pu9 * phi_fast + S_f_th_Pu9 * phi_th) - Pu0


def reactorModel(fuelCompo, FPCompo, t_final, n_th_init, n_fa_init, mTot):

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
    :return fuelBurnup: array
            depending on the fuel, returns the burnup
    """
    fuelBurnup=0
    return fuelBurnup

class Fuel:
    def __init__(self):
        self.U235 = 3
        self.U238 = 97
        self.Pu239 = 0
        self.Th232 = 0

class FP:
    def __init__(self):
        self.Xe135 = 5
        self.FP = 95

fuelCompo = Fuel()
FPCompo = FP()


# Try the function

# Mm = mM.molarMass('U235')
# hl = hL.halfLife(X='Pa233', Transfo='BetaMinus')
# cs = cS.crossSection(X='Pu240', Transfo='Fission', E_neutron=np.logspace(-5,6,10000).tolist())
#
# print(Mm, hl, cs)

# fBurnup = reactorModel(fuelCompo=fuelCompo, FPCompo=FPCompo, t_final=200., n_th_init=1e+10, n_fa_init=0., mTot=25.)
