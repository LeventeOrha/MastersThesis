import readtipsy as rt
import numpy as np
import Animation as ani
import sys
import os
import astropy.constants as c

# To have the analyzation based on the center of mass or lowest potential (center of planet)
potential = True

class Particle:
    def __init__(self, mass, x, y, z, v_x, v_y, v_z, mat):
        self.r = np.array([x, y, z])        # Position vector
        self.v = np.array([v_x, v_y, v_z])  # Velocity vector
        self.mass = mass                    # Particle mass
        self.mat = mat                      # Material
        self.eps = 0.0                      # Potential energy
        self.periapsis = 0.0                # Periapsis distance
        self.h = np.cross(self.r, self.v)   # Specific angular momentum
        self.status = ''                    # Status (escaped, disk, planet)

    def calc_eps(self, G: float, M_pl: float):
        # Calculate potential of particle
        kinetic = 0.5 * np.dot(self.v, self.v)
        potential = - (G * (M_pl + self.mass)) / np.linalg.norm(self.r)
        self.eps = kinetic + potential

    def calc_periapsis(self, G: float, M_pl: float):
        # Calculate periapsis of orbit
        r_per = - (G * M_pl) / (2.0 * self.eps) * (1.0 - (1.0 - np.sqrt(1.0 + (self.eps**2 * np.dot(self.h, self.h))/((G * M_pl)**2))))
        self.periapsis = r_per

    def get_status(self, G: float, M_pl: float, a: float):
        # Get the status of a particle, if escaped, disk or planet
        self.calc_eps(G, M_pl)
        self.calc_periapsis(G, M_pl)

        if self.eps >= 0:
            status = 'escaped'
        else:
            if self.periapsis > a:
                status = 'disk'
            else:
                status = 'planet'
        
        self.status = status
        return status
    
def get_params(params: str = "./datafiles/Analyse_params.dat"):
    # Read in parameters from file
    vars = {}
    with open(params, 'rt') as inp:
        for line in inp:
            line = line.split('#')[0].strip() # Remove comments
            parts = line.split("=")
            if len(parts) == 2:
                vars[parts[0].strip()] = float(parts[1].strip())
    return vars

def read_data(file: str):
    # Read in data and shift to center of mass frame
    try:
        data = rt.readtipsy(file)[0]
    except ValueError as VE:
        raise ValueError(f"{VE}\nHappened with file {file}")

    mass = data[:,0]
    x = data[:,1]
    y = data[:,2]
    z = data[:,3]
    v_x = data[:,4]
    v_y = data[:,5]
    v_z = data[:,6]

    if potential == True:
        phi = data[:,11]

        idx = np.argmin(phi)
        R_cm = [x[idx], y[idx], z[idx]]
        V_cm = [v_x[idx], v_y[idx], v_z[idx]]

    else:
        # Mass of system
        M_sys = mass.sum()

        # # Center of mass properties
        R_cm = [np.sum(mass * x) / M_sys, np.sum(mass * y) / M_sys, np.sum(mass * z) / M_sys]           # Position
        V_cm = [np.sum(mass * v_x) / M_sys, np.sum(mass * v_y) / M_sys, np.sum(mass * v_z) / M_sys]     # Velocity

    # Modify original arrays to shift to the center of mass
    x = x - R_cm[0]
    y = y - R_cm[1]
    z = z - R_cm[2]

    v_x = v_x - V_cm[0]
    v_y = v_y - V_cm[1]
    v_z = v_z - V_cm[2]

    return x, y, z, v_x, v_y, v_z, mass

def get_nr_material(dir: str):
    # Get the maximum number of materials
    nr_mat = 0
    for file in os.listdir(dir):
        if "Material" in file:
            num = int(file.split("Material")[1])
            if (num > nr_mat):
                nr_mat = num
    return nr_mat

def get_iron_fraction(particles: list[Particle], mat: tuple = (0, 2)):
    '''
    Calculate the iron fraction in a particle list

    Parameters
    ----------
    particles: `list[Particle]`
        List of particles
    mat: `tuple(int)`
        All integers that are iron

    Return
    ------
    d_FE: `float`
        The fraction of iron particles - percentage
    '''

    N_mat = 0
    N_tot = 0

    for part in particles:
        N_tot += 1
        if part.mat in mat:
            N_mat += 1
    
    return (N_mat / N_tot) * 100.0

def calc_L(particles: list[Particle]):
    """
    Calculate angular momentum from a list of particles

    Parameters
    ----------
    particles: `list[Particle]`
        List of particles

    Returns
    -------
    L: `float`
        Length of angular momentum vector
    """
    L = np.array([0.0, 0.0, 0.0]) # Creating an empty array for it

    for part in particles:
        L += part.h * part.mass

    return np.linalg.norm(L)

def calc_mixing(all_particles: list[Particle], material: int = 1):
    # Separate particles
    planet_particles = []
    disk_particles = []
    for part in all_particles:
        if part.status == "planet":
            planet_particles.append(part)
        if part.status == "disk":
            disk_particles.append(part)

    m_d = 0.0 # Mass of material x in disk
    M_d = 0.0
    for part in disk_particles:
        M_d += part.mass
        if part.mat == material:
            m_d += part.mass

    m_p = 0.0 # Mass of material x in planet
    M_p = 0.0
    for part in planet_particles:
        M_p += part.mass
        if part.mat == material:
            m_p += part.mass

    F_D = m_d / M_d # Mass fraction of material x in disk
    F_P = m_p / M_p # Mass fraction of material x in planet

    df = ((F_D / F_P) - 1.0) * 100 # Mixing of material

    return df

def plot_disk(all_particles: list, file: str, rho_t: float, rho_i: float, R_p: float):
    '''
    Create a figure of particles in the last step, different coloring for the different types
    
    :param all_particles: All particles, class Particle
    :type all_particles: list

    :param file: Filename to save figure
    :type file: str
    '''
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1,1, figsize=(8,8))

    colors = ["red", "blue", "green"]
    states = ["escaped", "disk", "planet"]

    for i in range(len(states)):
        x = []
        y = []
        for part in all_particles:
            if part.status == states[i]:
                x.append(part.r[0])
                y.append(part.r[1])
        
        ax.scatter(x, y, color=colors[i], label=states[i])

    R_roche = R_p * (2.0 * rho_t / rho_i)**(1.0/3.0)
    circ = plt.Circle((0,0), R_roche, fill = False)

    ax.add_artist(circ)
    ax.set_xlabel(r"x [$R_{\oplus}$]")
    ax.set_ylabel(r"y [$R_{\oplus}$]")
    ax.legend()
    ax.set_xlim(-12.56, 12.56)
    ax.set_ylim(-12.56, 12.56)
    ax.set_aspect("equal")

    fig.tight_layout()
    fig.savefig(file, dpi=500)

def write_particles(all_particles: list[Particle], file: str, M_p: float, R_p: float, M_s: float, R_s: float):
    '''
    Write out particle data to a file - 0 for planet, 1 for disk, 2 for escaped
    
    :param all_particles: List of all particles
    :type all_particles: list[Particle]

    :param file: Destination to write all particles into
    :type file: str

    :param M_p: Mass of planet
    :type M_p: float
    
    :param R_p: Radius of planet
    :type R_p: float
    
    :param M_s: Mass of satellite
    :type M_s: float
    
    :param R_s: Radius of satellite
    :type R_s: float
    '''

    with open(file, "wt") as out:
        out.write(f"{M_p};{R_p};{M_s};{R_s}\n")
        out.write("# x ; y ; z ; vx ; vy ; vz ; m ; material ; epsilon ; r ; hx ; hy ; hz ; status\n")
        for part in all_particles:
            out.write(f"{part.r[0]};{part.r[1]};{part.r[2]};")
            out.write(f"{part.v[0]};{part.v[1]};{part.v[2]};")
            out.write(f"{part.mass};{part.mat};{part.eps};{part.periapsis};")
            out.write(f"{part.h[0]};{part.h[1]};{part.h[2]};")
            if part.status == "planet":
                out.write(f"0\n")
            elif part.status == "disk":
                out.write("1\n")
            elif part.status == "escaped":
                out.write("2\n")
            else:
                out.write("-1\n")

def analyse(file: str, M_pi: float, R_pi: float, M_pi_i: float, R_pi_i: float, f: float = 0.8, res_file: str = "Results.md"):
    '''
    Code to analyse the results of the impact simulation
    
    Parameters
    ----------
    file: `string`
        Input tipsy file to analyse
    M_pi: `float`
        Pre-impact mass of target
    R_pi: `float`
        Pre-impact radius of target
    M_pi_i: `float`
        Pre-impact mass of impactor
    R_pi_i: `float`
        Pre-impact radius of impactor
    f: `float`
        Initial flattening guess
    res_file: `string`
        File to append the results to (assuming existing file, with table setup)
    
    '''

    # Constants
    G = 1.0
    K = 0.35 # Gyration constant
    EPS = 1e-12
    imax = 1000
    M_Moon_orig = 0.0123031469 # Moon mass in units of Earth mass
    L_EM = 3.61e34 # Earth-Moon system angular momentum in kg m^2 / s
    dSecUnit = 806.727
    L_EM = (L_EM * dSecUnit) / (c.M_earth.value * c.R_earth.value**2) # The same in code units
    rho_s = 3346.4 / (c.M_earth.value / c.R_earth.value**3) # Bulk density of actual Moon, from kg/m^3 to code units

    # Estimate total system mass (guess for iteration)
    M_pl = (M_pi + M_pi_i) * 0.8 # 80% of the total system mass

    # Read in data
    x, y, z, v_x, v_y, v_z, mass = read_data(file)

    # Material data
    nr_mat = get_nr_material("/".join(file.split("/")[:-1]) + "/")
    material = ani.read_material(file, nr_mat)

    # Total mass of system
    M_sys = mass.sum()

    # Create particles
    all_particles = []
    for i in range(len(mass)):
        all_particles.append(Particle(mass[i], x[i], y[i], z[i], v_x[i], v_y[i], v_z[i], material[i]))

    # Maximum angular momentum possible
    L_max = M_sys**(5.0/3.0) * K * np.sqrt(G) * (R_pi / M_pi)**(1.0 / 6.0)

    # Array of resulting values
    fs = [f]
    Ms = [M_pl]

    # Initial calculation for a, b
    a = ((R_pi**3) / (1.0 - f))**(1.0/3.0) # So consistent with f=(a-b)/a and a^2 b = R^3
    b = a * (1.0 - f)

    # Calculation loop
    i = 0
    cont_cond = True

    # Just to be able to stop it if needed
    try: 
        while cont_cond and i < imax:
            # Reset variables
            M_esc = 0.0  # Escaping mass
            M_disk = 0.0 # Disk mass
            L_z = 0.0    # Angular momentum in z direction

            # Categorize particles
            for part in all_particles:
                stat = part.get_status(G, M_pl, a)
                if stat == 'escaped':
                    M_esc += part.mass
                elif stat == 'disk':
                    M_disk += part.mass
                else:
                    L_z += part.h[2] * part.mass
            
            # Recalculate planet mass
            M_pl = M_sys - M_disk - M_esc

            # Maximum angular momentum possible
            L_max = M_sys**(5.0/3.0) * K * np.sqrt(G) * ((a*a*b)*(1.0/3.0) / M_pl)**(1.0 / 6.0)

            # Recalculate flatness
            f = 5.0 / 2.0 * (np.abs(L_z) / L_max)**2 / (1.0 + (5.0 / 2.0 - (15.0 * K) / 4.0)**2)

            # Check if new loop needed
            if np.abs(f - fs[-1]) < EPS and np.abs(M_pl - Ms[-1]) < EPS:
                cont_cond = False

            # Save results
            fs.append(f)
            Ms.append(M_pl)

            i += 1

            # Calculate new ellipse parameters
            a = ((a * a * b) / (1.0 - f))**(1.0/3.0)
            b = a * (1.0 - f)
            
    except KeyboardInterrupt:
        pass

    # Calculate mass of resulting Moon (Wissing & Hobbs 2020 II.)
    L_d = np.array([0.0, 0.0, 0.0]) # Angular momentum of the disk

    disk_part = [] # To separate disk particles (for material later)

    for part in all_particles:
        if part.status == "disk":
            L_d += part.h * part.mass
            disk_part.append(part)

    M_Earth = 1.0
    R_Earth = 1.0

    M_disk_esc = M_disk * 0.05 # 5% of disk mass is escaping

    M_Moon = (1.9 * np.linalg.norm(L_d))/(np.sqrt(2.9 * G * M_Earth * R_Earth)) - 1.1 * M_disk - 1.9 * M_disk_esc

    # Calculate mixing fraction
    df = calc_mixing(all_particles, material=1)

    # Get iron fraction
    d_FE = get_iron_fraction(disk_part)

    # Bound system angular momentum
    bound_part = []
    for part in all_particles:
        if part.status == "escaped":
            continue
        bound_part.append(part)
    L_sys = calc_L(bound_part)

    # Get new planet radius
    R_p = (a*a*b)**(1.0/3.0)

    # Printing out results
    print(f"Final flattening: {fs[-1]:.3f}\nFinal planet mass: {Ms[-1]:.3f}\tNr of particles: {Ms[-1]//all_particles[0].mass:.3f}")
    print(f"Final planet radius: {R_p:.3f}")
    print(f"Final escaped mass: {M_esc:.3f}\tNr of particles: {M_esc//all_particles[0].mass:.3f}")
    print(f"Final disk mass: {M_disk:.3f}\tNr. of particles: {M_disk//all_particles[0].mass:.3f}")
    print(f"Material mixing: |df| = {(df):.3f} %")
    print(f"Iron fraction in disk: {d_FE:.3f} %")
    print(f"Disk angular momentum: {np.linalg.norm(L_d)/L_EM:.3f}")
    print(f"System angular momentum: {L_sys/L_EM:.3f}")
    if M_Moon < 0:
        print("\nThis setup does not form a Moon - or longer simulation needed.\n")
    else:
        print(f"\nMass of the resulting Moon: {(M_Moon / M_Moon_orig):.4f}\n")
    print(f"All done in {i} iterations.")

    # Print out results, can also avoid to print if res_file is non-existing
    if os.path.exists(res_file):
        with open(res_file, 'a') as res:
            res.write(f" {np.linalg.norm(L_sys)/L_EM:24.4f} | {np.linalg.norm(L_d)/L_EM:20.4f} | {(M_disk / M_Moon_orig):17.4f} | {d_FE:15.4f} | {(M_esc / M_Moon_orig):21.4f} | {df:14.4f} | {np.max([M_Moon / M_Moon_orig, 0.0]):17.4f} |\n")

    # plot_disk(all_particles, "./Figures/Disk.png")
    R_s = ((3.0 * M_Moon) / (4.0 * np.pi * rho_s))**(1.0/3.0) # Calculate radius of satellite assuming normal Moon bulk density
    csv_file = file.split("/")[-1].split(".")[0] + ".csv"
    write_particles(all_particles, csv_file, M_pl, R_p, M_Moon, R_s)


if __name__ == "__main__":
    if len(sys.argv) == 2:
        file = sys.argv[1]
        if "mn" in sys.argv[1]:
            file = "../../../../../../../../mn/stornext/d5/data/leventeo" + file.replace("mn", "") # Only works on the servers, and inside "Summa"/"MastersThesis" directory
        analyse(file, 0.9314, 0.9683, 0.1385, 0.5310, res_file='')
    else:
        print(f"Usage: python {sys.argv[0]} <tipsy_file>\n")
        print("Analysing impact results from the given tipsy file.")