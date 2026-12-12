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



filename = "Results.csv"
data = pd.read_csv(filename)
t = data["t"]
U6 = data["U6"]
U7 = data["U7"]
U9 = data["U9"]
Pu9 = data["Pu9"]
Pu0 = data["Pu0"]


plt.figure()
plt.title("Transmutation of fissible element")
plt.xlabel("Time (s)")
plt.ylabel("N(t)")
plt.plot(t, U6, label='U6')
plt.plot(t, U7, label='U7')
plt.plot(t, U9, label='U9')
plt.plot(t, Pu9, label='Pu9')
plt.plot(t, Pu0, label='Pu0')
plt.legend()
plt.grid()
plt.loglog()
plt.savefig("transmitation.pdf")
plt.show()