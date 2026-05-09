import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from matplotlib.colors import ListedColormap
import os
import Analyse as an
import numpy as np
import readtipsy as rt

def read_material(file: str, nr_mat: int): # Number of materials
    # Read in material files and create one array of them
    material = rt.readtipsyaux(file, f"Material{1}")[0] * 0

    for i in range(1, nr_mat):
        mat_part = rt.readtipsyaux(file, f"Material{i+1}")[0]
        material += mat_part * i
    
    return material


def animate_results(init_file: str, impact_name: str, cmap: str = "rainbow", results_dir: str = "./Results/"):
    files = [f"{results_dir}{impact_name}/datafiles/{init_file}"] # Initial file (different place, name)

    for file in os.listdir(f"{results_dir}{impact_name}"): # Resulting files from Gasoline
        if (impact_name in file) and ("Material" not in file) and ("log" not in file) and ("anim" not in file) and ("smooth" not in file) and ("pres" not in file) and ("acc" not in file):
            files.append(f"{results_dir}{impact_name}/{file}")

    files = sorted(files, key=lambda s: int(s.split(".")[-1]))

    # Get the maximum number of materials
    nr_mat = an.get_nr_material(f"{results_dir}{impact_name}") - 1 # Need this here for some reason

    # Create own colormap (for specific number of materials)
    if nr_mat == 4:
        colors = ["#1f3a5f", "#5bc0eb", "#7b1e1e", "#f4a261"] # ["#fa0202", "#02fa4d", "#02faee", "#9f02fa"]
    elif nr_mat == 6:
        colors = ["#fa0202", "#02fa4d", "#a3fa02", "#02faee", "#9f02fa", "#2b02fa"]

    if nr_mat in [4, 6]:
        cmap = ListedColormap(colors, name="Custom_cmap")

    # Get limits for axes
    x, y, z, v_x, v_y, v_z, mass = an.read_data(files[0])
    mult = 2.0 # Multiplier for the axes
    x_lim = (-(32.0-32.0/2.4), 32.0/2.4) # Extending plot to the bottom left, as that's the directon the tail might go (min(x) * mult*3.0, max(x) * mult)
    y_lim = (-(18.0 - (18.0 / (16.0/7.0))), 18.0 / (16.0/7.0)) # min(y) * mult*3.0, max(y) * mult

    # Create base figure
    fig, ax = plt.subplots(figsize=(16,9))

    # Coloring to black background
    fig.patch.set_facecolor('black')
    ax.set_facecolor('black')
    ax.tick_params(colors="white")
    ax.xaxis.label.set_color("white")
    ax.yaxis.label.set_color("white")
    ax.title.set_color("white")

    sc = ax.scatter([], [], c=[], cmap=cmap, s=5)
    ax.set_xlim(x_lim[0], x_lim[1])
    ax.set_ylim(y_lim[0], y_lim[1])
    ax.set_aspect("equal")
    ax.set_xlabel("x")
    ax.set_ylabel("y")

    # Init function
    def init():
        sc.set_offsets(np.empty((0,2)))
        sc.set_array(np.array([]))
        return sc,

    # Update function
    def update(frame):
        x, y, z, v_x, v_y, v_z, mass = an.read_data(files[frame])
        material = read_material(files[frame], nr_mat=nr_mat)

        # Sort particles by their z position
        order = np.argsort(z)
        x = x[order]
        y = y[order]
        z = z[order]
        material = material[order]

        # Only plot points below the z=0 plane
        mask = z <=0
        x, y, material = x[mask], y[mask], material[mask]

        points = np.column_stack((x, y))
        sc.set_offsets(points)
        sc.set_array(material)
        time = float(files[frame].split(".")[-1]) * 806.727 / 36000
        ax.set_title(f"t = {time:.2f} hr")
        return sc,

    # Create animation
    ani = FuncAnimation(fig, update, frames=len(files), init_func=init, interval=100, blit=True, repeat=False)

    # Save animation
    print("Animation created, saving...")
    ani.save(f"./{results_dir}/{impact_name}/{impact_name}_anim.gif", writer='pillow', fps=10)

    return files

if __name__ == "__main__":
    # Example usage
    impact_name = "IGD_1e6_b70"
    init_file = "impact.00000"
    animate_results(init_file, impact_name, results_dir="../../../../../../../../mn/stornext/d5/data/leventeo/")