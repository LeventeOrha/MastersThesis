import matplotlib.pyplot as plt
import numpy as np

dSecUnit = 806.727
change = 21.5
out = "Cross_mod_stab.pdf"

def read(file):
    t = []
    epot = []
    with open(file, "rt") as inp:
        for line in inp:
            if len(line) <= 1 or line[0] == "#":
                continue
            parts = line.strip().split(" ")
            t.append(float(parts[0]))
            epot.append(float(parts[4]))
    return np.array(t), np.array(epot)

GD_t, GD_E = read("./Stab_test_5.log")
T_t, T_E = read("./Stab_T.log")

fig, ax = plt.subplots(figsize=(8,4))
ax.axvline(change * dSecUnit / 3600, ls="--", c="k")
ax.plot(GD_t * dSecUnit / 3600, GD_E, c="green")
ax.plot(T_t * dSecUnit / 3600, T_E, color="orange")
ax.set_xlabel("t [hr]")
ax.set_ylabel(r"$E_{pot}$")

fig.tight_layout()
fig.savefig(out)