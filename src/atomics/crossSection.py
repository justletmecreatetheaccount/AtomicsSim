import numpy as np
import matplotlib.pyplot as plt
import json

def load_endf_section(file_name):
    """Load an IAEA WebEndfTabSect JSON file and return (E, Sig) arrays."""
    with open(file_name) as f:
        data = json.load(f)

    # A file can contain several datasets; take the first (or pick by LIBRARY)
    ds = data["datasets"][0]
    pts = ds["pts"]

    E    = np.array([p["E"]   for p in pts])   # [eV]
    Sig  = np.array([p["Sig"] for p in pts])   # [barn]
    lin = False
    if ds.get("defaultInterpolation") == "Lin-Lin":
        lin = True
    return E, Sig, ds, lin


def interpolate_cross_section(E, Sig, E_query, lin):
    """Log-log interpolation, robust across many decades of magnitude.

    E_query: scalar, list or ndarray of energies in [eV]
    Returns sigma [barn] with the same shape as E_query.
    """
    E_query = np.atleast_1d(np.asarray(E_query, dtype=float))
    assert E_query.min() >= E[0] and E_query.max() <= E[-1], \
        f"Energies out of range [{E[0]:.1e}, {E[-1]:.1e}] eV"

    # np.interp does linear interpolation; do it in log-log space so that
    # the 1/sqrt(E) low-energy tail and decades-wide resonances behave well
    Sig_safe = np.maximum(Sig, 1e-30)  # évite log10(0)
    if lin:
        sigma = np.interp(E_query, E, Sig)          # linear in E and sigma
    else:
        logSig = np.interp(np.log10(E_query), np.log10(E), np.log10(Sig_safe))
        sigma = 10 ** logSig
    sigma[sigma < 1e-20] = 0.0  # les vrais zéros restent des zéros
    return sigma


def crossSection(X, Transfo, E_neutron):
    """
    Computes the cross section for a specific energy level
    ENDF database: https://www-nds.iaea.org/exfor/endf.htm

    ----------------
    :param X: string
        nuclide or nucleon (for a neutron), that follows the atomic notation of the element,
        e.g.: for the Uranium 235, X = 'U235'
    :param Transfo: string
        name of the considered transformation, should be one of the following in the list
        ['Fission', 'Capture']
    :param E_neutron: array, list
        value(s) of the cross section for an incident neutron of energy level equal to E_neutron in [eV]
        the value should be in the range [1e-5; 2e7] [eV]
    :return: array, list
        values of the cross section in [barn] corresponding to the input parameters
    """

    # Your work : here
    file_name = format("data/" + X.upper() + "_" + Transfo + ".json")
    
    E, Sig, ds, lin = load_endf_section(file_name)
    sigma  = interpolate_cross_section(E, Sig, E_neutron, False)

    
    
    # ==================================  Check arguments  ==================================
    #  Check that the nucleon/nuclide asked, and that the associated transformation exists in the database
    elements = ['Th232', 'Th233', 'Pa233',
                'U233', 'U235', 'U236', 'U237', 'U238', 'U239',
                'Np239',
                'Pu239', 'Pu240', 'Pu241', 'Pu242', 'Pu243',
                'Am241', 'Am242', 'Am243', 'Am244', 'Am245',
                'Cm242', 'Cm243', 'Cm244', 'Cm245',
                'Xe135']

    if X not in elements:
        print('\n WARNING : There is no database for element ', X, '. \n Please check function information')
    
    # sigma = 0.

    return sigma

# Try the function:
# cs = crossSection(X='U235', Transfo='Fission', E_neutron=np.logspace(-4,6,10000).tolist())
# fig, ax = plt.subplots(figsize=(8, 5))
# ax.plot(np.logspace(-4,6,10000).tolist(), cs)
# ax.set_xscale("log")
# ax.set_yscale("log")
# plt.show()

def plot_fission_thresholds():
    """Fission cross sections vs energy: U235 (fissile), U238/Th232 (threshold
    fissioners), Pa233 (no data at thermal, sigma_f := 0 there)."""
    E_th, E_fast = 0.025, 1e6
    fig, ax = plt.subplots(figsize=(8, 5))

    for nuclide in ["U235", "U238", "Th232", "Pa233"]:

        E, Sig, ds, lin = load_endf_section(f"data/{nuclide.upper()}_Fission.json")
        Sig = np.where(Sig > 0, Sig, np.nan)  # channel closed: break the line, don't bridge

        if E[0] > E_th:
            # No data at the thermal group: the reaction does not exist there.
            # Show the curve only from its first real point and say so.
            ax.plot(E, Sig, "C3",
                    label=f"{nuclide}  [no data below {E[0]:.0f} eV]")
            ax.plot(E[0], Sig[0], "o", color="C3", ms=5)
            ax.annotate(r"$\sigma_f := 0$ at $E_{th}$",
                        xy=(E[0], Sig[0]),
                        xytext=(2e-2, 3e-3),
                        arrowprops=dict(arrowstyle="->", color="C3"),
                        fontsize=9, color="C3")
        else:
            ax.plot(E, Sig,
                    label=f"{nuclide}  [{E[0]:.1e} - {E[-1]:.1e} eV]")

    ax.axvline(E_th,  color="black", ls="--", lw=1)
    ax.axvline(E_fast, color="black", ls="--", lw=1)
    ax.text(E_th,  1e7, " $E_{th}$",   ha="left", va="top")
    ax.text(E_fast, 1e7, " $E_{fast}$", ha="left", va="top")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-3, 2e7)
    ax.set_xlabel("energy [eV]")
    ax.set_ylabel(r"$\sigma_f$ [b]")
    ax.legend(loc="lower right")
    plt.tight_layout()
    plt.show()

