import numpy as np
import matplotlib.pyplot as plt

import molarMass as mM
import halfLife as hL
import crossSection as cS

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

S_CTRL_MAX = 20.0 # 1/m

S_c_fast_U5 = cS.crossSection("U235", "Capture", E_fast)[0] * barn
S_c_th_U5 = cS.crossSection("U235", "Capture", E_th)[0] * barn
S_f_fast_U5 = cS.crossSection("U235", "Fission", E_fast)[0] * barn
S_f_th_U5 = cS.crossSection("U235", "Fission", E_th)[0] * barn
hl_U5 = hL.halfLife("U235", "Alpha")
decay_U5 = np.log(2) / hl_U5
S_a_fast_U5 = S_c_fast_U5 + S_f_fast_U5
S_a_th_U5 = S_c_th_U5 + S_f_th_U5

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

S_c_fast_Xe5 = cS.crossSection("Xe135", "Capture", E_fast)[0] * barn
S_c_th_Xe5 = cS.crossSection("Xe135", "Capture", E_th)[0] * barn
hl_Xe5 = hL.halfLife("Xe135", "BetaMinus")
decay_Xe5 = np.log(2) / hl_Xe5

decay_FP_str = 1
decay_n_fast = np.log(2)/(5e-4)
poison = 1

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
        "U235":  (S_c_fast_U5,  S_c_th_U5,  S_f_fast_U5,  S_f_th_U5,  S_a_fast_U5,  S_a_th_U5,  decay_U5, hl_U5),
        "U238":  (S_c_fast_U8,  S_c_th_U8,  S_f_fast_U8,  S_f_th_U8,  S_a_fast_U8,  S_a_th_U8,  decay_U8, hl_U8),
        "U239":  (S_c_fast_U9,  S_c_th_U9,  S_f_fast_U9,  S_f_th_U9,  S_a_fast_U9,  S_a_th_U9,  decay_U9, hl_U9),
        "Np239": (S_c_fast_Np9, S_c_th_Np9, S_f_fast_Np9, S_f_th_Np9, S_a_fast_Np9, S_a_th_Np9, decay_Np9, hl_Np9),
        "Pu239": (S_c_fast_Pu9, S_c_th_Pu9, S_f_fast_Pu9, S_f_th_Pu9, S_a_fast_Pu9, S_a_th_Pu9, decay_Pu9, hl_Pu9),
        "Pu240": (S_c_fast_Pu0, S_c_th_Pu0, S_f_fast_Pu0, S_f_th_Pu0, S_a_fast_Pu0, S_a_th_Pu0, decay_Pu0, hl_Pu0),
    }

    header = f"{'Noyau':<7}{'Σc fast':>12}{'Σc th':>12}{'Σf fast':>12}{'Σf th':>12}{'Σa fast':>12}{'Σa th':>12}{'decay':>12}{'hl (s)':>12}"
    print("\n=== Sections efficaces ===")
    print(header)
    print("-" * len(header))
    for name, vals in nuclides.items():
        print(f"{name:<7}" + "".join(f"{v:>12.3e}" for v in vals))

    print(f"{'Xe135':<7}{S_c_fast_Xe5:>12.3e}{S_c_th_Xe5:>12.3e}"
          f"{'-':>12}{'-':>12}{S_c_fast_Xe5:>12.3e}{S_c_th_Xe5:>12.3e}{decay_Xe5:>12.3e}{hl_Xe5:>12.3e}")

    print("\n=== Composition du combustible ===")
    m, N = compute_initial_conditions(fuelCompo, m_fuel)
    print(f"U235: {fuelCompo.U235:.2%}, U238: {fuelCompo.U238:.2%}, Pu239: {fuelCompo.Pu239:.2%}, Th232: {fuelCompo.Th232:.2%}")
    print(f"Masses initiales (kg): U235: {m['U5']:.3e}, U238: {m['U8']:.3e}, Pu239: {m['Pu9']:.3e}, Th232: {m['Th2']:.3e}")
    print(f"Nombres de noyaux initiaux: U235: {N['U5']:.3e}, U238: {N['U8']:.3e}, Pu239: {N['Pu9']:.3e}, Th232: {N['Th2']:.3e}")
    print(f"Total mass of fuel: {m_fuel:.3e} kg")
    print(f"Total number of nuclei: {sum(N.values()):.3e}")


def function(dt, X, u, FP_class):
    U5, U8, U9, Np9, Pu9, Pu0, n_fast, n_th, FP_str, FP, Xe5, CTRL_fast, CTRL_th = X
    phi_th = n_th * v_th
    phi_fast = n_fast * v_fast

    # controel
    # CTRL_fast = (u * S_CTRL_MAX)
    # CTRL_th = (u * S_CTRL_MAX)
    CTRL_fast = S_CTRL_MAX * 10 ** (-8 * (1 - u))
    CTRL_th = CTRL_fast

    L_fast = CTRL_fast * v_fast
    L_th = CTRL_th * v_th

    loss_fast = n_fast * L_fast / (1 + dt * L_fast)
    loss_th = n_th * L_th / (1 + dt * L_th)


    N_des_beta = 0
    N_des_gamma = 0

    new_U5 = -U5 * (S_a_fast_U5 * phi_fast + S_a_th_U5 * phi_th + decay_U5)
    new_U8 = -U8 * (S_a_fast_U8 * phi_fast + S_a_th_U8 * phi_th + decay_U8)
    new_U9 = -U9 * (S_a_fast_U9 * phi_fast + S_a_th_U9 * phi_th + decay_U9) + U8 * (S_c_fast_U8 * phi_fast + S_c_th_U8 * phi_th)
    new_Np9 = U9 * decay_U9 - Np9 * (S_a_fast_Np9 * phi_fast + S_a_th_Np9 * phi_th + decay_Np9)
    new_Pu9 = Np9 * decay_Np9 - Pu9 * (S_a_fast_Pu9 * phi_fast + S_a_th_Pu9 * phi_th + decay_Pu9)
    new_Pu0 = Pu9 * (S_c_fast_Pu9 * phi_fast + S_c_th_Pu9 * phi_th) - Pu0 * (decay_Pu0 + S_a_fast_Pu0 * phi_fast + S_a_th_Pu0 * phi_th)

    Sum_fission = U5 * (S_f_fast_U5 * phi_fast + S_f_th_U5 * phi_th) + U8 * (S_f_fast_U8 * phi_fast + S_f_th_U8 * phi_th) + U9 * (S_f_fast_U9 * phi_fast + S_f_th_U9 * phi_th)
    Sum_fission += Pu9 * (S_f_fast_Pu9 * phi_fast + S_f_th_Pu9 * phi_th) + Pu0 * (S_f_fast_Pu0 * phi_fast + S_f_th_Pu0 * phi_th) 

    Sum_absorption_fast = U5 * (S_a_fast_U5 * phi_fast) + U8 * (S_a_fast_U8 * phi_fast) + U9 * (S_a_fast_U9 * phi_fast)
    Sum_absorption_fast += Pu9 * (S_a_fast_Pu9 * phi_fast) + Pu0 * (S_a_fast_Pu0 * phi_fast)
    Sum_absorption_fast += Np9 * (S_a_fast_Np9 * phi_fast)

    Sum_absorption_th = U5 * (S_a_th_U5 * phi_th) + U8 * (S_a_th_U8 * phi_th) + U9 * (S_a_th_U9 * phi_th)
    Sum_absorption_th += Pu9 * (S_a_th_Pu9 * phi_th) + Pu0 * (S_a_th_Pu0 * phi_th)
    Sum_absorption_th += Np9 * (S_a_th_Np9 * phi_th)

    new_FP_str = FP_class.FP * nu * Sum_fission - decay_FP_str * FP_str
    new_FP = decay_FP_str * FP_str + Xe5 * (decay_Xe5 + S_c_fast_Xe5 * phi_fast + S_c_th_Xe5 * phi_th)
    new_Xe5 = FP_class.Xe135 * nu * Sum_fission - Xe5 * (decay_Xe5 + S_c_fast_Xe5 * phi_fast + S_c_th_Xe5 * phi_th)

    new_n_fast = (nu * Sum_fission + decay_FP_str * FP_str - Sum_absorption_fast - Xe5 * S_c_fast_Xe5 * phi_fast)/V - n_fast * decay_n_fast - loss_fast
    new_n_th = n_fast * decay_n_fast - (Sum_absorption_th + Xe5 * S_c_th_Xe5 * phi_th) / V - loss_th

    E_fission = Sum_fission * 200 # Mev
    E_des = (N_des_beta + N_des_gamma) * 15 # Mev

    P = (E_fission + E_des) * eV

    return new_U5, new_U8, new_U9, new_Np9, new_Pu9, new_Pu0, new_n_fast, new_n_th, new_FP_str, new_FP, new_Xe5, 0, 0, P


def euler_explicite(f, y0, t0, tf, u0, P_set, pid, *args):
    n_steps = int(round((tf-t0) / dt))
    t = np.zeros(n_steps + 1)
    y = np.zeros((n_steps + 1, len(y0)))
    u = np.zeros(n_steps + 1)
    P = np.zeros(n_steps + 1)

    u_k = u0

    y[0] = y0
    u[0] = u0
    P[-1] = P_set

    for k in range(n_steps):

        # PID barre de controle
        e = (P[k-1] - P_set) / P_set

        u_unsat = u0 + pid.update(e, dt)
        u_cmd = np.clip(u_unsat, 0.0, 1.0)

        if (u_unsat - u_cmd) * e > 0:  # anti-windup
            pid.integral -= e * dt

        #u_k += np.clip(u_cmd - u_k, -rate_max * dt_c, rate_max * dt_c)
        u_k += np.clip(u_cmd - u_k, -1 * dt, dt)

        # integrateur
        func = f(dt, y[k], u_k, *args)
        dydt = np.array(func[:-1])
        P[k] = func[-1]
        u[k] = u_k
        y[k+1] = y[k] + dt * dydt
        t[k+1] = t[k] + dt

    P[-1], u[-1] = P[-2], u[-2]
    return t, y, P, u
    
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
            depending on the fuel, returns the burnup, Puissance
    """
    _, N_init = compute_initial_conditions(fuelCompo, mTot)
    # U5, U8, U9, Np9, Pu9, Pu0, n_fast, n_th, FP_str, FP, Xe5, CTRL_fast, CTRL_th = X
    y0 = [N_init["U5"], N_init["U8"], 0, 0, N_init["Pu9"], 0, n_fa_init, n_th_init, 0, 0, 0, 0, 0]
    t0, tf = 1e-4, t_final
    t, y, P, u = euler_explicite(function, y0, t0, tf, 1, 3000, PID(0.28, 0.041, 0.01), FPCompo)

    return t, y, P, u

    # fuelBurnup=0
    # return fuelBurnup

def compute_multiplication_factor(n_fast, n_th):
    n = n_fast + n_th
    k_eff = n[1:] / n[:-1]
    return k_eff

def compute__reactivity(k):
    return (k-1)/k

def plot_results(t, y):
    U5 = y[:, 0]
    U8 = y[:, 1]
    U9 = y[:, 2]
    Np9 = y[:, 3]
    Pu9 = y[:, 4]
    Pu0 = y[:, 5]
    n_fast = y[:, 6]
    n_th = y[:, 7]
    FP = y[:, 9]
    Xe5 = y[:, 10]

    plt.figure(figsize=(12, 8))
    # plt.plot(t, U5, label='U235')
    plt.plot(t, U8, label='U238')
    # plt.plot(t, U9, label='U239')
    # plt.plot(t, Np9, label='Np239')
    # plt.plot(t, Pu9, label='Pu239')
    # plt.plot(t, Pu0, label='Pu240')
    # plt.plot(t, FP, label='Fission Products')
    # plt.plot(t, Xe5, label='Xe135')
    # plt.plot(t, n_fast, label='Fast Neutrons')
    # plt.plot(t, n_th, label='Thermal Neutrons')

    plt.xlabel('Time (s)')
    plt.ylabel('Number of nuclei')
    plt.title('Evolution of Nuclei in the Reactor')
    plt.legend()
    plt.grid()
    plt.loglog()
    plt.show()

def plot_factors(t, y):
    n_fast = y[:, 6]
    n_th = y[:, 7]
    k_eff = compute_multiplication_factor(n_fast, n_th)
    rho = compute__reactivity(k_eff)
    plt.plot(k_eff, label="Multiplication factor")
    # plt.plot(rho, label="Reactivity")
    plt.legend()
    plt.loglog()
    plt.show()

def plot_power(t, P, u):
    _, ax1 = plt.subplots()
    ax2 = ax1.twinx()

    ax1.plot(t, P, 'b-', label="Thermal Power")
    ax2.plot(t, u, 'r--', label="Control (u)")

    ax1.set(xlabel='Time (s)', ylabel='Thermal Power (MW)', xscale='log', yscale='log')
    ax2.set(ylabel='u', ylim=(0, 1))
    ax1.grid(True, which='both')

    lines = ax1.get_lines() + ax2.get_lines()
    ax1.legend(lines, [l.get_label() for l in lines])
    plt.title('Evolution of the Thermal Power in the Reactor')
    plt.show()


class Fuel:
    def __init__(self):
        # MOX : PuO2 + UO2 + ThO2
        self.U235 = 0.03
        self.U238 = 0.97
        self.Pu239 = 0
        self.Th232 = 0

class FP:
    def __init__(self):
        self.Xe135 = 0.5
        self.FP = 0.95


class PID:
    def __init__(self, Kp, Ki, Kd):
        self.Kp = Kp
        self.Ki = Ki
        self.Kd = Kd
        self.integral = 0
        self.prev_error = 0

    def update(self, error, dt):
        self.integral += error * dt
        derivative = (error - self.prev_error) / dt if dt > 0 else 0
        output = self.Kp * error + self.Ki * self.integral + self.Kd * derivative
        self.prev_error = error
        return output


fuelCompo = Fuel()
FPCompo = FP()

n_th0 = 0
n_fast0 = 1e10 / V
t_final = 500

print_data(fuelCompo)


t, y, P, u = reactorModel(fuelCompo, FPCompo, t_final, n_th0, n_fast0, m_fuel)

plot_factors(t, y)
plot_power(t, P, u)
plot_results(t, y)


# claude for optimisaion
# from scipy.optimize import minimize
#
# class FixedPID:
#     """PID factice : garde u constant (test en boucle ouverte)."""
#     integral = 0.0
#     def update(self, error, dt):
#         return 0.0
#
# def simulate(f, y0, t0, tf, P_set, u0, args, gains=None):
#     """gains=None -> u constant = u0 ; sinon gains=(Kp, Ki, Kd)."""
#     pid = FixedPID() if gains is None else PID(*gains)
#     return euler_explicite(f, y0, t0, tf, u0, P_set, pid, *args)
#
# def plot_runs(runs, P_set, title="", logx=False, logy=False):
#     """runs : liste de (label, t, P, u). Puissance en haut, barres en bas."""
#     fig, (axP, axU) = plt.subplots(2, 1, sharex=True, figsize=(10, 7),
#                                    gridspec_kw={"height_ratios": [2, 1]})
#     for label, t, P, u in runs:
#         axP.plot(t, P, label=label)
#         axU.plot(t, u, label=label)
#     axP.axhline(P_set, color="k", ls=":", label="Consigne")
#     axP.set(ylabel="Thermal Power (MW)", title=title)
#     axU.set(xlabel="Time (s)", ylabel="Control rods u", ylim=(-0.05, 1.05))
#     if logx: axP.set_xscale("log")
#     if logy: axP.set_yscale("log")
#     for ax in (axP, axU):
#         ax.grid(True, which="both")
#     axP.legend()
#     plt.tight_layout()
#     plt.show()
#
# def plot_open_loop(f, y0, t0, tf, P_set, args, u_values=(0.0, 0.2, 0.5, 0.8, 1.0)):
#     runs = []
#     for uf in u_values:
#         t, y, P, u = simulate(f, y0, t0, tf, P_set, uf, args)
#         runs.append((f"u = {uf}", t, P, u))
#     plot_runs(runs, P_set, "Boucle ouverte", logy=True)
#
# def cost(log_gains, f, y0, t0, tf, P_set, u0, args, use_kd=False, u_eq=None):
#     Kp, Ki = 10 ** log_gains[0], 10 ** log_gains[1]
#     Kd = 10 ** log_gains[2] if use_kd else 0.0
#
#     pid = PID(Kp, Ki, Kd)
#     if u_eq is not None:
#         pid.integral = (u_eq - u0) / Ki
#
#     try:
#         t, y, P, u = euler_explicite(f, y0, t0, tf, u0, P_set, pid, *args)
#     except (FloatingPointError, ValueError, OverflowError):
#         return 1e6
#     if not (np.all(np.isfinite(P)) and np.all(np.isfinite(y))):
#         return 1e6
#
#     e = np.clip((P - P_set) / P_set, -1, 5)          # évite les coûts énormes et plats
#     itae = np.sum(t * np.abs(e)) * dt / tf**2
#     overshoot = max(0.0, np.max(P) / P_set - 1.0)
#     chatter = np.sum(np.abs(np.diff(u))) / tf
#     e_final = np.mean(np.abs(e[int(0.8 * len(e)):]))
#     return itae + 5.0 * overshoot + 0.01 * chatter + 10.0 * e_final
#
#
# def tune_pid(f, y0, t0, tf, P_set, u0, args=(), use_kd=False, u_eq=None,
#              x0=(-0.5, -1.0, -3.0), plot=True):
#     n = 3 if use_kd else 2
#     x0 = np.array(x0[:n], dtype=float)
#     history = []                                      # (Kp, Ki, coût) à chaque évaluation
#
#     def fun(x):
#         c = cost(x, f, y0, t0, tf, P_set, u0, args, use_kd, u_eq)
#         history.append((10 ** x[0], 10 ** x[1], c))
#         return c
#
#     simplex = np.vstack([x0] + [x0 + 0.7 * np.eye(n)[i] for i in range(n)])
#     res = minimize(fun, x0, method="Nelder-Mead",
#                    options={"initial_simplex": simplex, "xatol": 0.05,
#                             "fatol": 1e-3, "maxiter": 60})
#     gains = 10 ** res.x
#     out = {"Kp": gains[0], "Ki": gains[1],
#            "Kd": gains[2] if use_kd else 0.0, "cost": res.fun}
#
#     if plot:
#         # 1) convergence de l'optimiseur
#         c = np.array([h[2] for h in history])
#         plt.figure(figsize=(8, 4))
#         plt.semilogy(np.minimum.accumulate(c), label="Meilleur coût")
#         plt.semilogy(c, ".", alpha=0.4, label="Coût évalué")
#         plt.xlabel("Évaluation"); plt.ylabel("Coût"); plt.grid(True, which="both")
#         plt.legend(); plt.title("Convergence du réglage"); plt.show()
#
#         # 2) régulation : gains initiaux vs gains optimisés
#         g0 = (10 ** x0[0], 10 ** x0[1], 10 ** x0[2] if use_kd else 0.0)
#         g1 = (out["Kp"], out["Ki"], out["Kd"])
#         runs = []
#         for lab, g in ((f"Initial Kp={g0[0]:.2g}, Ki={g0[1]:.2g}", g0),
#                        (f"Optimisé Kp={g1[0]:.2g}, Ki={g1[1]:.2g}", g1)):
#             t, y, P, u = simulate(f, y0, t0, tf, P_set, u0, args, gains=g)
#             runs.append((lab, t, P, u))
#         plot_runs(runs, P_set, "Régulation de la puissance")
#
#     return out
#
# _, N_init = compute_initial_conditions(fuelCompo, m_fuel)
# y0 = [N_init["U5"], N_init["U8"], 0, 0, N_init["Pu9"], 0, n_fast0, n_th0, 0, 0, 0, 0, 0]
#
# plot_open_loop(function, y0, 1e-4, 15, 3000, (FPCompo,))          # diagnostic d'abord
# r = tune_pid(function, y0, 1e-4, 60, 3000, 0.5, args=(FPCompo,)) # tf court pour le réglage
# print(r)