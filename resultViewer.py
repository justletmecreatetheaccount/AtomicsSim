import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 14,           # taille de base (texte, ticks par défaut)
    "axes.titlesize": 18,      # titre
    "axes.labelsize": 13,      # labels des axes
    "xtick.labelsize": 12,     # graduations x
    "ytick.labelsize": 12,     # graduations y
    "legend.fontsize": 12,     # légende
    "figure.titlesize": 20,    # suptitle
})



filename = "ResultTH.csv"
data = pd.read_csv(filename)
t = data["t"]
Th2 = data["Th2"]
Th3 = data["Th3"]
Pa3 = data["Pa3"]
U3 = data["U3"]
U6 = data["U6"]
U7 = data["U7"]
U8 = data["U8"]
U9 = data["U9"]
Np9 = data["Np9"]
Pu9 = data["Pu9"]
Pu0 = data["Pu0"]
n_th = data["n_th"]
n_fast = data["n_fast"]
P = data["P"]

plt.figure()
plt.title("95% Thorium + 5% U5")
plt.xlabel("Time (s)")
plt.ylabel("N(t)")
# plt.plot(t, Th2, label='Th2')
plt.plot(t, Th3, label="Th3")
plt.plot(t, Pa3, label="Pa3")
plt.plot(t, U3, label="U3")
# plt.plot(t, U6, label="U6")
# plt.plot(t, U7, label="U7")
plt.plot(t, U8, label="U8")
# plt.plot(t, U9, label="U9")
# plt.plot(t, Np9, label="Np9")
plt.plot(t, Pu9, label="Pu9")

plt.plot(t, n_th, label="n_th")
plt.plot(t, n_fast, label="n_fast")
plt.plot(t, P, label="Power", color='red', linestyle=':')

# plt.plot(t, U6, label='U6')
# plt.plot(t, U7, label='U7')
# plt.plot(t, U9, label='U9')
# plt.plot(t, Pu9, label='Pu9')
# plt.plot(t, Pu0, label='Pu0')
plt.legend(loc='center left', bbox_to_anchor=(1.02, 0.5), ncol=1, frameon=True)
plt.grid()
plt.loglog()
plt.tight_layout()
plt.savefig("transmutationTh.pdf")
plt.show()