import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import readtipsy as rt
import astropy.constants as c
import Animation as ani
import Analyse as an
import os

files = {
    "Target_source": "../CreatePlanet/testplanet_2layer.dat",
    "Target_relaxed": "./Relax/Earth.00200",
    "Target_log": "./Relax/Earth.log",
    "Impactor_source": "../CreatePlanet/theia_multipleT13ms.dat",
    "Impactor_relaxed": "./Relax/Theia.00200",
    "Impactor_log": "./Relax/Theia.log",
    "Radial_profile": "Rad_prof.pdf",
    "Log_plot": "Log_plot.pdf",
    "Init_impact": "./impact.00000", # "./Results/GD_1e6/datafiles/impact.00000"
    "Nr_mat": 4,
    "Init_impact_fig": "Initial_impact.png",
    "Results_dir": "GD_1e5",
    "Long_relax": "./Relax/Relax_500.log"
}

def log_relax_length(files: dict, dSecUnit: float = 806.727, relax: int = 215):
    # Log file for relaxation length (1000 steps)
    data = np.genfromtxt(files["Long_relax"], skip_header=36, delimiter=' ')

    t = data[:,0] * 10 # Times ten gives the number of steps
    t = t * dSecUnit # Converts to seconds
    t = t / 3600 # Converting to hours

    relax *= dSecUnit # Converting to seconds
    relax /= 3600 # Converting to hours

    fig, ax = plt.subplots(1,2, figsize=(10,5))
    ax[0].plot(t, data[:,4], "g-")
    ax[0].set_ylabel(r"$E_{pot}$")

    ax[1].plot(t, data[:,3], "g-")
    ax[1].set_ylabel(r"$E_{kin}$")

    for a in ax:
        a.set_xlabel(r"$t$ [hours]")
        a.axvline(relax, color="k", linestyle='--')

    fig.tight_layout()
    fig.savefig("Log_500.pdf")

def rad_prof(files: dict):
    # Radial profile of planets, with particles
    # Target
    data = np.genfromtxt(files["Target_source"], skip_header=1, delimiter=" ")
    r_t = data[:,0] / c.R_earth.value # Radius of target - converting to Earth units
    rho_t = data[:,1] / (c.M_earth.value / (c.R_earth.value**3)) # Density of target - converting to Earh units

    data = rt.readtipsy(files["Target_relaxed"])[0]
    r_t_p = np.sqrt(data[:,1]**2 + data[:,2]**2 + data[:,3]**2) # Radius of target particles
    rho_t_p = data[:,7] # Density of target particles

    # Impactor
    data = np.genfromtxt(files["Impactor_source"], skip_header=1, delimiter=" ")
    r_i = data[:,0] / c.R_earth.value # Radius of impactor
    rho_i = data[:,1] / (c.M_earth.value / (c.R_earth.value**3)) # Density of impactor

    data = rt.readtipsy(files["Impactor_relaxed"])[0]
    r_i_p = np.sqrt(data[:,1]**2 + data[:,2]**2 + data[:,3]**2) # Radius of impactor particles
    rho_i_p = data[:,7] # Density of impactor particles

    fig, ax = plt.subplots(1, 2, figsize=(10,5))

    ax[0].plot(r_t, rho_t, "g-", label="Original data")
    ax[0].plot(r_t_p, rho_t_p, "bo", label="Relaxed particles", alpha=0.7)
    ax[0].set_title("Target")

    ax[1].plot(r_i, rho_i, "g-", label="Original data")
    ax[1].plot(r_i_p, rho_i_p, "bo", label="Relaxed particles", alpha=0.7)
    ax[1].set_title("Impactor")

    for a in ax:
        a.set_xlabel(r"r [$R_{\oplus}$]")
        a.set_ylabel(r"$\rho$ [$M_{\oplus}/R_{\oplus}^3$]")
        a.legend()

    fig.tight_layout()
    fig.savefig(files["Radial_profile"])

def log_rel(files: dict):
    # Log file for relaxation length
    data = np.genfromtxt(files["Target_log"], skip_header=36, delimiter=' ') # Target
    time_t = data[:,0]
    E_pot_t = data[:,4]

    data = np.genfromtxt(files["Impactor_log"], skip_header=36, delimiter=' ') # Impactor
    time_i = data[:,0]
    E_pot_i = data[:,4]

    fig, ax = plt.subplots(1,2, figsize=(10,5))
    ax[0].plot(time_t, E_pot_t, "g-", label="Target")
    ax[1].plot(time_i, E_pot_i, "b:", label="Impactor")
    for a in ax:
        a.set_xlabel("t")
        a.set_ylabel(r"$E_{pot}$")

    fig.tight_layout()
    fig.savefig(files["Log_plot"])

def init_setup(files: dict, imshow = False):
    # Initial impact setup
    data = rt.readtipsy(files["Init_impact"])[0]
    mat = ani.read_material(files["Init_impact"], files["Nr_mat"])

    # Custom colormap
    cmap = "inferno"
    if files["Nr_mat"] == 4:
        colors = ["#fa0202", "#02fa4d", "#02faee", "#9f02fa"]
    elif files["Nr_mat"] == 6:
        colors = ["#fa0202", "#02fa4d", "#a3fa02", "#02faee", "#9f02fa", "#2b02fa"]

    if files["Nr_mat"] in [4, 6]:
        cmap = ListedColormap(colors, name="Custom_cmap")

    fig, ax = plt.subplots(1, 1, figsize=(5,5))

    if imshow:
        from scipy.stats import binned_statistic_2d
        stat, xe, ye, _ = binned_statistic_2d(data[:,1], data[:,2], mat, statistic="min", bins=150)
        ax.imshow(stat.T, origin="lower", cmap=cmap)
        fig.tight_layout()
        fig.savefig(files["Init_impact_fig"])
        return


    # Creating a cutout at z = 0
    # First, need to sort them
    order = np.argsort(data[:,3])
    x = data[:,1][order]
    y = data[:,2][order]
    z = data[:,3][order]
    mat = mat[order]

    # Masking
    mask = (z >= -0.1) & (z <= 0.1)
    x, y, mat = x[mask], y[mask], mat[mask]

    print(f"Number of particles in z cutout: {len(x)}")

    ax.scatter(x, y, c=mat, cmap=cmap, alpha=0.2)

    # Modify limits
    mult = 1.2
    xlim = [np.min(data[:,1]) * mult, np.max(data[:,1]) * mult]
    ylim = [np.min(data[:,2]) * mult, np.max(data[:,2]) * mult]

    ax.set_xlim(xlim[0], xlim[1])
    ax.set_ylim(ylim[0], ylim[1])
    ax.set_aspect("equal")

    ax.set_xlabel(r"x [$R_{\odot}$]")
    ax.set_ylabel(r"y [$R_{\odot}$]")

    fig.tight_layout()
    fig.savefig(files["Init_impact_fig"])

def plot_results(files: dict):
    # Create a 2×3 figure of the first, last, and other, evenly spaced timesteps
    nums = []
    for file in os.listdir("./Results/" + files["Results_dir"]):
        if ("Material" not in file) and ("log" not in file) and ("." in file) and ("gif" not in file) and ("pdf" not in file):
            nums.append(int(file.split(".")[1]))

    nums = np.array(sorted(nums))
    targets = np.logspace(np.log10(nums[0]), np.log10(nums[-1]), 6)

    act_files = [min(nums, key=lambda x: abs(x-t)) for t in targets]
    
    # Plot that six file
    fig, axes = plt.subplots(3,2, figsize=(10,15))
    axes = axes.flatten().tolist()

    cmap = "inferno"

    if files["Nr_mat"] == 4:
        colors = ["#fa0202", "#02fa4d", "#02faee", "#9f02fa"]
    elif files["Nr_mat"] == 6:
        colors = ["#fa0202", "#02fa4d", "#a3fa02", "#02faee", "#9f02fa", "#2b02fa"]

    if files["Nr_mat"] in [4, 6]:
        cmap = ListedColormap(colors, name="Custom_cmap")

    for i in range(6):
        ax = axes[i]
        file = f"./Results/{files['Results_dir']}/{files['Results_dir']}.{act_files[i]:05d}"
        
        x, y, z, v_x, v_y, v_z, mass = an.read_data(file)
        if i == 0:
            mult = 2.0 # Multiplier for the axes
            x_lim = (-6, 3) #(min(x) * mult, max(x) * mult)
            y_lim = (-6, 3) #(min(y) * mult, max(y) * mult)

        mat = ani.read_material(file, nr_mat=files["Nr_mat"])

        # Sort particles by their z position
        order = np.argsort(z)
        x = x[order]
        y = y[order]
        z = z[order]
        mat = mat[order]

        # Filtering to only plot particles which -0.2 <= z <= 0.2
        mask = (z >= -0.1) & (z <= 0.1)
        x = x[mask]
        y = y[mask]
        mat = mat[mask]
        z = z[mask]

        ax.scatter(x, y, c=mat, cmap=cmap)

        ax.text(
            0.95, 0.95, f"t = {act_files[i]}",
            transform=ax.transAxes,
            ha="right", va='top',
            bbox=dict(boxstyle="round", fc="white", ec="#e4e4e4", alpha=0.8)
        )

        # ax.set_title(f"t = {act_files[i]}")
        ax.set_xlim(x_lim[0], x_lim[1])
        ax.set_ylim(y_lim[0], y_lim[1])
        ax.set_aspect("equal")
        ax.set_xlabel(r"x [$R_{\oplus}$]")
        ax.set_ylabel(r"y [$R_{\oplus}$]")

    fig.tight_layout()
    fig.savefig(f"./Results/{files['Results_dir']}/6_timestep.pdf")

# plot_results(files)
# log_relax_length(files)
init_setup(files)
