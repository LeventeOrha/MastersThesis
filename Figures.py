import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import readtipsy as rt
import astropy.constants as c
import Animation as ani
import Analyse as an
import os

files = {
    "Target_source": "./datafiles/Earth_PES095_2layer.dat",
    "Target_relaxed": "./Relax//Earth_5.00215",
    "Target_log": "./Relax/Earth.log",
    "Impactor_source": "./datafiles/theia_multipleT13ms.dat",
    "Impactor_relaxed": "./Relax/Theia_5.00215",
    "Impactor_log": "./Relax/Theia.log",
    "Radial_profile": "./Figures/Rad_prof.pdf",
    "Log_plot": "Log_plot.pdf",
    "Init_impact": "./impact.00000", # "./Results/GD_1e6/datafiles/impact.00000"
    "Nr_mat": 4,
    "Init_impact_fig": "./Figures/Initial_impact.pdf",
    "Results_dir": "IGD_1e6_b70",
    "Long_relax": "./Relax/Relax_500.log"
}

def log_relax_length(files: dict, dSecUnit: float = 806.727, relax: int = 21.5):
    # Log file for relaxation length (1000 steps)
    data = np.genfromtxt(files["Long_relax"], skip_header=36, delimiter=' ')

    t = data[:,0]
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
    fig.savefig("Figures/Log_500.pdf")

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
        colors =  ["#1f3a5f", "#5bc0eb", "#7b1e1e", "#f4a261"]
    elif files["Nr_mat"] == 6:
        colors = ["#fa0202", "#02fa4d", "#a3fa02", "#02faee", "#9f02fa", "#2b02fa"]

    if files["Nr_mat"] in [4, 6]:
        cmap = ListedColormap(colors, name="Custom_cmap")

    fig, ax = plt.subplots(1, 1, figsize=(5,5))

    if imshow:
        from scipy.stats import binned_statistic_2d
        stat, xe, ye, _ = binned_statistic_2d(data[:,1], data[:,2], mat, statistic="min", bins=300)
        ax.imshow(stat.T, origin="lower", cmap=cmap, extent=[data[:,1].min(), data[:,1].max(), data[:,2].min(), data[:,2].max()])
        ax.set_xlabel(r"$R_{\oplus}$")
        ax.set_ylabel(r"$R_{\oplus}$")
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
        if ("Material" not in file) and ("log" not in file) and ("." in file) and ("gif" not in file) and ("pdf" not in file) and ("png" not in file) and ("md" not in file):
            nums.append(int(file.split(".")[1]))

    nums = np.array(sorted(nums))
    targets = np.logspace(np.log10(nums[0]), np.log10(nums[-1]), 6)

    act_files = [min(nums, key=lambda x: abs(x-t)) for t in targets]
    
    # Plot that six file
    fig, axes = plt.subplots(3,2, figsize=(10,15))
    axes = axes.flatten().tolist()

    cmap = "inferno"

    if files["Nr_mat"] == 4:
        colors = ["#1f3a5f", "#5bc0eb", "#7b1e1e", "#f4a261"]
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
            x_lim = (-8, 5) #(min(x) * mult, max(x) * mult)
            y_lim = (-8, 5) #(min(y) * mult, max(y) * mult)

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

        ax.scatter(x, y, c=mat, cmap=cmap, s=2)

        ax.text(
            0.95, 0.95, f"t = {(float(act_files[i]) * 806.727 / 36000):.2f}", # Converted to actual hours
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
    fig.savefig(f"./Results/{files['Results_dir']}/6_timestep.png", dpi=600)

def Np_comp(file):
    data = np.genfromtxt(file, skip_header=0, delimiter=";")

    # Filter out to only b=0.7
    data = data[data[:,2] == 0.7071]
    T = data[data[:,0] == 1]
    GD = data[data[:,0] == 2]
    IT = data[data[:,0] == 3]
    IGD = data[data[:,0] == 4]
    N_p = np.unique(data[:,1])

    fig, ax = plt.subplots(2,2, figsize=(10,6))

    ax[0,0].plot(N_p, T[:,10], "P", color="green", alpha=0.8, label="T")
    ax[0,0].plot(N_p, GD[:,10], "s", color="orange", alpha=0.8, label="GD")
    ax[0,0].plot(N_p, IT[:,10], "*", color="cyan", alpha=0.8, label="IT")
    ax[0,0].plot(N_p, IGD[:,10], ".", color="blue", alpha=0.8, label="IGD")
    ax[0,0].legend()
    ax[0,0].set_xscale("log")
    ax[0,0].set_xlabel(r"$N_p$")
    ax[0,0].set_ylabel(r"$M_m\;[M_M]$")

    ax[0,1].plot(N_p, T[:,4], "P", color="green", alpha=0.8)
    ax[0,1].plot(N_p, GD[:,4], "s", color="orange", alpha=0.8)
    ax[0,1].plot(N_p, IT[:,4], "*", color="cyan", alpha=0.8)
    ax[0,1].plot(N_p, IGD[:,4], ".", color="blue", alpha=0.8)
    ax[0,1].set_ylabel(r"$L_{sys}\;[L_{EM}]$")
    ax[0,1].set_xlabel(r"$N_p$")
    ax[0,1].set_xscale("log")

    ax[1,0].plot(N_p, T[:,9], "P", color="green", alpha=0.8, label="T")
    ax[1,0].plot(N_p, GD[:,9], "s", color="orange", alpha=0.8, label="GD")
    ax[1,0].plot(N_p, IT[:,9], "*", color="cyan", alpha=0.8, label="IT")
    ax[1,0].plot(N_p, IGD[:,9], ".", color="blue", alpha=0.8, label="IGD")
    ax[1,0].set_xlabel(r"$N_p$")
    ax[1,0].set_ylabel(r"$\delta f_T$")
    ax[1,0].set_xscale("log")

    ax[1,1].plot(N_p, T[:,7], "P", color="green", alpha=0.8, label="T")
    ax[1,1].plot(N_p, GD[:,7], "s", color="orange", alpha=0.8, label="GD")
    ax[1,1].plot(N_p, IT[:,7], "*", color="cyan", alpha=0.8, label="IT")
    ax[1,1].plot(N_p, IGD[:,7], ".", color="blue", alpha=0.8, label="IGD")
    ax[1,1].set_xlabel(r"$N_p$")
    ax[1,1].set_ylabel(r"$\delta FE$")
    ax[1,1].set_xscale("log")

    fig.tight_layout()
    fig.savefig("Figures/Comp_Np.pdf")

def b_comp(file: str):
    """
    Create results comparison for the different b values - M_M, df, dFE, L_D - M_D
    
    :param file: Source file - ";" separated values
    :type file: str
    """
    data = np.genfromtxt(file, skip_header=0, delimiter=";")

    # Filter out to only N_p = 1e5
    data = data[data[:,1] == 1e5]
    T = data[data[:,0] == 1]
    GD = data[data[:,0] == 2]
    IT = data[data[:,0] == 3]
    IGD = data[data[:,0] == 4]
    b = np.unique(data[:,2])

    # L_D is column 5, M_D is 6
    fig, ax = plt.subplots(3,2, figsize=(10, 8))

    ax[0,0].plot(b, T[:,10], "P", color="green", alpha=0.8, label="T")
    ax[0,0].plot(b, GD[:,10], "s", color="orange", alpha=0.8, label="GD")
    ax[0,0].plot(b, IT[:,10], "*", color="cyan", alpha=0.8, label="IT")
    ax[0,0].plot(b, IGD[:,10], ".", color="blue", alpha=0.8, label="IGD")
    ax[0,0].legend()
    ax[0,0].set_xlabel("b")
    ax[0,0].set_ylabel(r"$M_m\;[M_M]$")

    ax[0,1].plot(T[:,6], T[:,5], "P", color="green", alpha=0.8)
    ax[0,1].plot(GD[:,6], GD[:,5], "s", color="orange", alpha=0.8)
    ax[0,1].plot(IT[:,6], IT[:,5], "*", color="cyan", alpha=0.8)
    ax[0,1].plot(IGD[:,6], IGD[:,5], ".", color="blue", alpha=0.8)
    ax[0,1].set_ylabel(r"$L_D\;[L_{EM}]$")
    ax[0,1].set_xlabel(r"$M_D\;[M_M]$")

    ax[1,0].plot(b, T[:,5], "P", color="green", alpha=0.8, label="T")
    ax[1,0].plot(b, GD[:,5], "s", color="orange", alpha=0.8, label="GD")
    ax[1,0].plot(b, IT[:,5], "*", color="cyan", alpha=0.8, label="IT")
    ax[1,0].plot(b, IGD[:,5], ".", color="blue", alpha=0.8, label="IGD")
    ax[1,0].set_xlabel("b")
    ax[1,0].set_ylabel(r"$L_D\;[L_{EM}]$")
    ax[1,0].legend()

    ax[1,1].plot(b, T[:,6], "P", color="green", alpha=0.8)
    ax[1,1].plot(b, GD[:,6], "s", color="orange", alpha=0.8)
    ax[1,1].plot(b, IT[:,6], "*", color="cyan", alpha=0.8)
    ax[1,1].plot(b, IGD[:,6], ".", color="blue", alpha=0.8)
    ax[1,1].set_xlabel("b")
    ax[1,1].set_ylabel(r"$M_D\;[M_M]$")

    ax[2,0].plot(b, T[:,9], "P", color="green", alpha=0.8, label="T")
    ax[2,0].plot(b, GD[:,9], "s", color="orange", alpha=0.8, label="GD")
    ax[2,0].plot(b, IT[:,9], "*", color="cyan", alpha=0.8, label="IT")
    ax[2,0].plot(b, IGD[:,9], ".", color="blue", alpha=0.8, label="IGD")
    ax[2,0].set_xlabel("b")
    ax[2,0].set_ylabel(r"$\delta f_T$")
    ax[2,0].legend()

    ax[2,1].plot(b, T[:,7], "P", color="green", alpha=0.8)
    ax[2,1].plot(b, GD[:,7], "s", color="orange", alpha=0.8)
    ax[2,1].plot(b, IT[:,7], "*", color="cyan", alpha=0.8)
    ax[2,1].plot(b, IGD[:,7], ".", color="blue", alpha=0.8)
    ax[2,1].set_xlabel("b")
    ax[2,1].set_ylabel(r"$\delta FE$")

    fig.tight_layout()
    fig.savefig("Figures/Results_comparison3.pdf")

def plot_disk(files: list, out_name: str):
    """
    Creating a 2×2 figure out of four files
    Using .csv results from Analyse.py
    First line is M_t;R_t;M_i;R_i;R_p (after impact)
    Second is header for the rest
    
    :param files: List of four source files
    :type files: list[str]

    :param out_name: Output file name
    :type out_name: str
    """
    def read_file(file: str):
        with open(file, "rt") as inp:
            M_p, R_p, M_s, R_s = map(float, inp.readline().strip().split(";"))
        rho_p = M_p / (4.0/3.0 * np.pi * R_p**3)
        rho_s = M_s / (4.0/3.0 * np.pi * R_s**3)

        R_roche = R_p * (2.0 * rho_p / rho_s)**(1.0/3.0)

        data = np.genfromtxt(file, delimiter=";", skip_header=2)

        x = data[:,0]
        y = data[:,1]
        z = data[:,2]
        status = data[:,13]

        return x, y, z, status, R_roche
    
    colors = ["green", "blue", "red"]
    states = ["Planet", "Disk", "Escaped"]

    fig, axes = plt.subplots(2,2, figsize=(8,8))

    axes = [axes[0,0], axes[0,1], axes[1,0], axes[1,1]]

    # Adding this so I have a better legend (anyways these points are "hidden" = under the planet)
    axes[0].scatter([0], [0], color = colors[0], label=states[0])
    axes[0].scatter([0], [0], color = colors[1], label=states[1])
    axes[0].scatter([0], [0], color = colors[2], label=states[2])

    for i in range(len(axes)):
        ax = axes[i]
        x, y, z, status, R_r = read_file(files[i])

        for j in range(len(states)):
            x_mask = x[status == j]
            y_mask = y[status == j]
            z_mask = z[status == j]
            mask = (z_mask > -1.0) & (z_mask < 1.0)
            x_mask = x_mask[mask]
            y_mask = y_mask[mask]
            ax.scatter(x_mask, y_mask, s=0.5, color=colors[j]) # , label=states[j]

        circ = plt.Circle((0,0), R_r, fill=False, color="orange")

        limit = 5
        ax.add_artist(circ)
        ax.set_xlabel(r"x [$R_{\oplus}$]")
        ax.set_ylabel(r"y [$R_{\oplus}$]")
        ax.set_xlim(-limit*1.4, limit)
        ax.set_ylim(-limit*1.4, limit)
        ax.set_aspect("equal")
        ax.set_title(files[i].split("_")[0] + "SPH")

    axes[0].legend()

    fig.tight_layout()
    fig.savefig("./Figures/" + out_name, dpi=600)

def plot_time(files: list[str], out: str = "./Figures/runtimes.pdf"):
    fig, ax = plt.subplots(2,1, figsize=(8,6))

    for i in range(0,2):
        data = []
        with open(files[i], "rt") as inp:
            for line in inp:
                data.append(float(line.strip()))
        data = np.array(data)

        ax[i].plot(data * 1000) # As time is in seconds, need in ms
        ax[i].set_xlabel("Nr. function calls")
        ax[i].set_ylabel("t [ms]")

    fig.tight_layout()
    fig.savefig(out)

def compare(results_dirs: list[str], titles: list[str]):
    # Create a 2×3 figure of two different simulations, but at the exact same timesteps

    nums = []
    for file in os.listdir("./Results/" + results_dirs[0]):
        if ("Material" not in file) and ("log" not in file) and ("." in file) and ("gif" not in file) and ("pdf" not in file) and ("png" not in file) and ("md" not in file):
            nums.append(int(file.split(".")[1]))

    nums = np.array(sorted(nums))
    targets = np.logspace(np.log10(nums[0]), np.log10(nums[-1]), 4)

    act_files = [min(nums, key=lambda x: abs(x-t)) for t in targets] # Connects ideal timepoint to actual files (closes to that)

    act_files = act_files * 2
    act_files.sort()
    
    # Plot that six file
    fig, axes = plt.subplots(3,2, figsize=(10,15))
    axes = axes.flatten().tolist()

    cmap = "inferno"

    if files["Nr_mat"] == 4:
        colors = ["#1f3a5f", "#5bc0eb", "#7b1e1e", "#f4a261"]
    elif files["Nr_mat"] == 6:
        colors = ["#fa0202", "#02fa4d", "#a3fa02", "#02faee", "#9f02fa", "#2b02fa"]

    if files["Nr_mat"] in [4, 6]:
        cmap = ListedColormap(colors, name="Custom_cmap")

    for i in range(6):
        ax = axes[i]

        if i % 2 == 0:
            file = f"./Results/{results_dirs[0]}/{results_dirs[0]}.{act_files[i]:05d}"
        else:
            file = f"./Results/{results_dirs[1]}/{results_dirs[1]}.{act_files[i]:05d}"
        
        x, y, z, v_x, v_y, v_z, mass = an.read_data(file)
        if i == 0:
            mult = 2.0 # Multiplier for the axes
            x_lim = (-8, 5) #(min(x) * mult, max(x) * mult)
            y_lim = (-8, 5) #(min(y) * mult, max(y) * mult)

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

        ax.scatter(x, y, c=mat, cmap=cmap, s=2)

        ax.text(
            0.95, 0.95, f"t = {(float(act_files[i]) * 806.727 / 36000):.2f}", # Converted to actual hours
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

    axes[0].set_title(titles[0])
    axes[1].set_title(titles[1])
    fig.tight_layout()
    fig.savefig(f"./Figures/Lat-Rel_comp.png", dpi=600)

rad_prof(files)
# plot_results(files)
# log_relax_length(files)
# init_setup(files, imshow=True)
# Np_comp("Results.csv")
# b_comp("Results.csv")
# plot_disk(["T_1e6_b70.csv", "GD_1e6_b70.csv", "IT_1e6_b70.csv", "IGD_1e6_b70.csv"], "Disk2.png")
# plot_time(["runtimes1e4.dat", "runtimes1e5.dat"])
# compare(["IGD_1e5_b70_t", "IGD_1e5_b70_lat"], ["Relaxed", "Non-relaxed"])