import matplotlib.pyplot as plt
import numpy as np
import astropy.constants as c
import os
import readtipsy as rt
import subprocess
import sys
import time
import itertools

gasoline = '/uio/hume/student-u07/leventeo/Thesis/gasoline/gasoline_GD' # Path to gasoline executable

# Number of processes to run mpi on
hostname = subprocess.run(["hostname"], capture_output=True)
if "hyades" in f"{hostname.stdout}":
    num_cores = os.cpu_count()//2 # use half on Hyades - OTHERWISE SEGMENTATION FAULT
else:
    num_cores = os.cpu_count() - 1 # Leave one for free to use

h_value = 0.01 # Value of smoothing length

eta = 1.4 # Smoothing length in units of mean particle spacing

C = 1

class Planet:

    # Planetary structure - split up to each layer
    r: list[np.ndarray]       # Radius (m)
    rho: list[np.ndarray]     # Density (kg/m^3)
    mass: list[np.ndarray]    # Mass (kg)
    T: list[np.ndarray]       # Temperature
    h: list[np.ndarray]       # Smoothing length
    material: list[np.ndarray]# Showing the different materials

    disconts: list[int]       # Density discontinuity points (in original list)

    # Particle data
    x: np.ndarray             # x coordinates of particles
    y: np.ndarray             # y coordinates of particle
    z: np.ndarray             # z coordinates of particles

    v_x: np.ndarray           # Velocity in x direction
    v_y: np.ndarray           # Velocity in y direction
    v_z: np.ndarray           # Velocity in z direction

    part_h: np.ndarray         # Smoothing length of each particle
    part_mass: np.ndarray      # Mass of each particle
    part_rho: np.ndarray       # Density of each particle
    part_T: np.ndarray         # Temperature of each particle
    part_mat: np.ndarray       # Material

    Ns: list[int]             # Number of particles in each shell

    N_tot: int                # Total number of particles

    name: str                 # Name of planet

    def __init__(self, file: str = "../CreatePlanet/testplanet_2layer.dat", name: str = "Earth"):
        # Read in planetary structure from file, slicing it to layers
        # Assuming data is in SI units (m, kg, K)
        data = np.genfromtxt(file, skip_header=1, delimiter=' ', dtype=float)

        if ("sod" in name.lower()) or ("sod" in file.lower()):
            # Sod shock tube initial conditions (different initial file format)
            r_whole = data[:,0]
            rho_whole = data[:,1]
            mass_whole = data[:,2]
            T_whole = data[:,3]
            material_whole = np.zeros_like(data[:,1]) # Same material then everywhere (no material difference there)
        elif ("planetstuff" in file.lower()):
            # Different file format in the planetstuff folder
            r_whole = data[:,0]
            rho_whole = data[:,1]
            mass_whole = data[:,3]
            T_whole = data[:,16]
            material_whole = np.zeros_like(data[:,1]) # Same material then everywhere (no material difference there)
        else:
            # CreatePlanet files
            r_whole = data[:,0]
            rho_whole = data[:,1]
            mass_whole = data[:,3]
            T_whole = data[:,7]
            material_whole = data[:,8]

        self.name = name

        # Find the discontinuities by searching for same radius points (specific file format needed)
        def findDiscont(r: np.ndarray):
            result = []
            for i in range(1, len(r)):
                if r[i] == r[i-1]:
                    result.append(i)
            result.append(len(r)) # Needed for slicing later
            return result

        self.disconts = findDiscont(r_whole)

        # Slicing it into layers
        self.r = [r_whole[:self.disconts[0]]]
        self.rho = [rho_whole[:self.disconts[0]]]
        self.mass = [mass_whole[:self.disconts[0]]]
        self.T = [T_whole[:self.disconts[0]]]
        self.h = [h_value]
        self.material = [material_whole[:self.disconts[0]]]

        for i in range(1, len(self.disconts)):
            self.r.append(r_whole[self.disconts[i-1]:self.disconts[i]])
            self.rho.append(rho_whole[self.disconts[i-1]:self.disconts[i]])
            self.mass.append(mass_whole[self.disconts[i-1]:self.disconts[i]])
            self.T.append(T_whole[self.disconts[i-1]:self.disconts[i]])
            self.h.append(np.full(T_whole[self.disconts[i-1]:self.disconts[i]].shape, h_value))
            self.material.append(material_whole[self.disconts[i-1]:self.disconts[i]])

        print(f"{name} with {len(self.disconts)} layers succesfully read in!")
        print(f" M: {(self.mass[-1][-1] / c.M_earth.value):.2f} M_E\n R: {(self.r[-1][-1] / c.R_earth.value):.2f} R_E")
        
        self.part_h = []
        self.part_mass = []
        self.part_rho = []
        self.part_T = []
        self.part_mat = []

    def update_data(self, r: float, theta: float, phi: float, i: int, m0: float):
        # Update particle data arrays (coordinates and properties)
        # Just getting it out here, so I don't have to write it down several times
        self.x.append(r * np.sin(theta) * np.cos(phi))
        self.y.append(r * np.sin(theta) * np.sin(phi))
        self.z.append(r * np.cos(theta))

        # Interpolate particle properties from the layer data
        self.part_rho.append(np.interp(r, self.r[i], self.rho[i]))
        self.part_mass.append(m0)
        self.part_T.append(np.interp(r, self.r[i], self.T[i]))
        self.part_h.append(np.interp(r, self.r[i], self.h[i]))
        self.part_mat.append(np.interp(r, self.r[i], self.material[i]))
    
    def build_planet(self, N_tot: int = 1e6//2, add_more_particles: bool = False, const_h: float = None):
        # Distributing particles for the shells
        # Based on Canup et al. 2001
        m0 = self.mass[-1][-1] / N_tot # Particle mass

        if const_h is None:
            # Calculating the smoothing length from the density distribution
            rho_max = np.max(10 * np.concatenate(self.rho))
            h_whole = eta * ((m0) / rho_max)**(1.0/3.0) # with what is my maximum density I let /  eta * ((m0) / np.concatenate(self.rho))**(1.0/3.0) 
            h_whole = np.full(np.concatenate(self.rho).shape, h_whole)
        else:
            # Using a constant value to all particles
            h_whole = np.full(np.concatenate(self.rho).shape, const_h)

        # Slicing it up, as other variables are sliced to layers (same size)
        self.h = [h_whole[:self.disconts[0]]]

        for i in range(1, len(self.disconts)):
            self.h.append(h_whole[self.disconts[i-1]:self.disconts[i]])
        
        # Array of number of particles per layer
        self.Ns = []

        N_tot = 0 # Rewrite total number of particles

        self.x = []
        self.y = []     # Will later convert to numpy arrays, just making them empty now
        self.z = []

        for i in range(len(self.disconts)): # For each layer

            dl = ((C * m0)/(np.average(self.rho[i])))**(1.0/3.0) # Mean particle spacing

            r_l = self.r[i].max() - self.r[i].min() # Width of layer

            n_s = max(round(r_l / dl), 1) # Number of shells in layer (int) - having at least one shell everywhere

            l_i = r_l / (n_s) # Distance of layers

            r0 = self.r[i][0]

            Ns = []

            for j in range(n_s): # For each shell

                r = r0 + j * l_i # Radius of shell
                M_j = np.interp(r, self.r[i], self.mass[i]) # Get mass at current radius (interpolate, if needed)
                M_j = 1 if np.isnan(M_j) else M_j # Set its value to 1 if the result is nan

                M_jp1 = np.interp(r+l_i, self.r[i], self.mass[i]) # Get mass at next radius (interpolate, if needed)
                M_jp1 = 1 if np.isnan(M_jp1) else M_jp1 # Set its value to 1 if the result is nan (Will give N = 0)

                N = round((M_jp1 - M_j) / m0) # Number of particles in the shell (int)

                if N == 0:
                    if add_more_particles: # if there are no particles on the shell, still add 6 (equal spacing around on a spherical surface)
                        N = 6
                    else: 
                        continue

                # Save number of particles in shell
                N_tot += N

                Ns.append(N)

                r += l_i/2 # To have them halfway between the mass boundaries

                # Distributing particles on the shell
                # k = 1
                h_k = -1
                theta = np.arccos(h_k)
                phi_k = 0

                self.update_data(r, theta, phi_k, i, m0)

                # 2 <= k < N
                for k in range(2, N):
                    h_k = - 1 + (2 * (k-1)) / (N - 1)
                    theta = np.arccos(h_k)
                    phi_kp1 = (phi_k + (3.6)/(np.sqrt(N)) * (1)/(np.sqrt(1 - h_k**2))) % (2 * np.pi)
                    phi_k = phi_kp1

                    self.update_data(r, theta, phi_k, i, m0)
                
                # k = N
                h_k = 1
                theta = np.arccos(h_k)
                phi_k = 0

                # Saving particle data
                self.update_data(r, theta, phi_k, i, m0)

                print(f"{(i+1):2}/{len(self.disconts):2}, {(j+1):2}/{n_s:2}", end="\r") # To just see the process


            self.Ns.append(Ns) # Save number of particles/shell/layer
        
        print()

        # Transferring them to numpy arrays
        self.x = np.array(self.x)
        self.y = np.array(self.y)
        self.z = np.array(self.z)
        self.part_rho = np.array(self.part_rho)
        self.part_mass = np.array(self.part_mass)
        self.part_T = np.array(self.part_T)
        self.part_h = np.array(self.part_h)
        self.part_mat = np.array(self.part_mat)

        self.N_tot = N_tot # Saving the total number of particles

        # Creating velocity arrays
        self.v_x = np.zeros_like(self.x)
        self.v_y = np.zeros_like(self.y)
        self.v_z = np.zeros_like(self.z)

        return m0, self.part_h[0] # Return particle mass, and h value

    def shift_coordinates(self, x: float, y: float, z: float):
        # Shift the planet's coordinates in all 3 directions (given in m, FLOAT)
        # if x is not float or y is not float or z is not float:
        #     raise ValueError("Shift values must be floats!")
        
        self.x = self.x + x
        self.y = self.y + y
        self.z = self.z + z

    def shift_distance(self, r: float, phi: float, R_other: float):
        # Shift the planet's coordinates only on the x,y plane (r given in m, phi in degree)
        r_0 = np.sqrt(self.x**2 + self.y**2 + self.z**2)[-1] + R_other

        y = r_0 * np.sin(np.deg2rad(phi))

        x = np.sqrt((r + r_0)**2 - y**2)

        self.x = self.x + x
        self.y = self.y + y

    def cutout(self, z_cut: float, error: float = 1e-6):
        # To create a cut view at z=z_cut
        x_cut = []
        y_cut = []
        vx_cut = []
        vy_cut = []

        for i in range(len(self.x)):
            if z_cut - error < self.z[i] and self.z[i] < z_cut + error:
                x_cut.append(self.x[i])
                y_cut.append(self.y[i])
                vx_cut.append(self.v_x[i])
                vy_cut.append(self.v_y[i])
        
        return x_cut, y_cut, vx_cut, vy_cut
    
    def add_vel(self, v_x: float, v_y: float, v_z: float, reset: bool = False):
        # Add velocity to all particles (either float or array of same size as number of particles)

        # Check if input arrays are of correct size
        if v_x is np.ndarray and v_x.shape != self.v_x.shape:
            raise ValueError("v_x array must be same size as number of particles!")
        if v_y is np.ndarray and v_y.shape != self.v_y.shape:
            raise ValueError("v_y array must be same size as number of particles!")
        if v_z is np.ndarray and v_z.shape != self.v_z.shape:
            raise ValueError("v_z array must be same size as number of particles!")
        
        if reset:
            self.v_x = np.full(self.v_x.shape, v_x)
            self.v_y = np.full(self.v_y.shape, v_y)
            self.v_z = np.full(self.v_z.shape, v_z)
        else:
            self.v_x = self.v_x + v_x
            self.v_y = self.v_y + v_y
            self.v_z = self.v_z + v_z

    def read_from_tipsy(self, file: str):
        # Read in relaxed file, and overwrite data
        # This is now Earth units!!!
        data = rt.readtipsy(file)[0]
        
        self.part_mass = data[:,0]
        self.x = data[:,1]
        self.y = data[:,2]
        self.z = data[:,3]
        self.v_x = data[:,4]
        self.v_y = data[:,5]
        self.v_z = data[:,6]
        self.part_rho = data[:,7]
        self.part_T = data[:,8]
        self.part_h = data[:,9]
        self.part_mat = np.zeros_like(self.part_mass) # Reset material array

        self.N_tot = len(self.part_mass)

        # Get material data
        for i in range(len(self.material)):
            mat = rt.readtipsyaux(file, f"Material{i+1}")[0]
            self.part_mat += mat * i


    def write_tipsy(self, out: str):
        # Write out one body data to a tipsy file

        # Transfering them to Earth units
        part_mass = self.part_mass / c.M_earth.value # M_Earth

        x = self.x / c.R_earth.value
        y = self.y / c.R_earth.value # R_Earth
        z = self.z / c.R_earth.value

        h = 0.1 * self.part_h / c.R_earth.value

        v_x = self.v_x / (c.R_earth.value) 
        v_y = self.v_y / (c.R_earth.value) # R_Earth/s
        v_z = self.v_z / (c.R_earth.value)

        # Create data arrays (last two is unknown, set to zero)
        tipsygdata = np.column_stack((part_mass, x, y, z, v_x, v_y, v_z, self.part_rho, self.part_T, h, np.zeros_like(self.x), np.zeros_like(self.x)))
        tipsyddata = np.zeros((0,9))
        tipsysdata = np.zeros((0,11))

        # Data header
        data_header = np.array([self.x.shape[0], 3, self.x.shape[0], 0, 0, 0])
        
        rt.writetipsy(tipsygdata, tipsyddata, tipsysdata, "./Relax/datafiles/" + out, data_header)

        # Split to different material files
        # Original material array: (0, 0, 0, 1, 1, 2)
        # Mat1 file:               (1, 1, 1, 0, 0, 0)
        # Mat2 file:               (0, 0, 0, 1, 1, 0)
        # Mat3 file:               (0, 0, 0, 0, 0, 1)
        for i in range(len(np.unique(self.part_mat))):
            mat = (self.part_mat == i).astype(float)
            rt.writetipsyaux(mat, f"Material{i+1}", "Relax/datafiles/" + out)
    
    def relax(self, N_tot: float):
        # Write out to a tipsy file, then run Gasoline on it

        exp = int(np.floor(np.log10(abs(N_tot))))

        # Write out to tipsy file
        output_file = f"{self.name}_{exp}.00000"

        if os.path.isfile(f"./Relax/datafiles/{output_file}"): # Overwriting if it is already existing
            os.remove(f"./Relax/datafiles/{output_file}")

        self.write_tipsy(output_file)

        # Rewrite params file
        with open("./Relax/datafiles/Relax.param", "rt") as inp:
            with open("./Relax/datafiles/Relax2.param", "wt") as out:
                for line in inp:
                    if "achInFile" in line:
                        line = f"achInFile \t = {output_file} \n"
                    if "achOutName" in line:
                        line = f"achOutName \t = {output_file[:-6]} \n"
                    out.write(line)
        os.remove("./Relax/datafiles/Relax.param")
        os.rename("./Relax/datafiles/Relax2.param", "./Relax/datafiles/Relax.param")

        # Create Gasoline running command        
        run_gas = f"mpirun -np {num_cores} "       # Just to have one processor left for other useage - hyades only works with half of the cores (more - error (?) )
        run_gas += f"{gasoline} "                    # Name of executable
        run_gas += f"-s 64 "                         # Number of smoothing particles
        run_gas += f"-o Relax/{self.name}_{exp} "          # Output file base name
        run_gas += f"-I Relax/datafiles/{output_file} "      # Initial conditions file
        # run_gas += f"-ICR0 1.0 -n 4800 -oi 4800 -ICRLOOP0 0.5 -ICrhopow 2.0 -ICR0Rate 1.5 " # ??
        run_gas += f"Relax/datafiles/Relax.param" # Parameters file

        print(f"Running: \n > {run_gas}")

        # Run Gasoline
        if os.path.isfile(gasoline):
            # subprocess.run(run_gas.split(" "))
            proc = subprocess.Popen(run_gas.split(" "), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

            spinner = itertools.cycle(["-", "\\", "|", "/"])
            while proc.poll() is None: # While gasoline is still running
                sys.stdout.write(f"\rRunning Gasoline {next(spinner)}")
                sys.stdout.flush()
                time.sleep(0.2)
            sys.stdout.write("\rGasoline finished!\n")
            
        else:
            raise FileNotFoundError(f"{gasoline} is not an executable!")
        
        # Read back relaxed file
        files = os.listdir("./Relax")
        item = None
        for file in files:
            if f"{self.name}_{exp}.0" in file and file.count(".") == 1:
                item = file
        if item is not None:
            self.read_from_tipsy(f"./Relax/{item}")
        else:
            raise FileNotFoundError(f"Could not find file ./Relax/{item}")

    def write_data(self):
        # Write data in csv format
        with open(f"{self.name}.dat", "wt") as out:
            out.write("r;x;y;z;v_x;v_y;v_z\n")
            for i in range(len(self.x)):
                out.write(f"{np.sqrt(self.x[i]**2 + self.y[i]**2 + self.z[i]**2)};{self.x[i]};")
                out.write(f"{self.y[i]};{self.z[i]};{self.v_x[i]};{self.v_y[i]};{self.v_z[i]}\n")

    def add_rotation(self, omega: float):
        # To add rotation to the planet, omega: angular velocity
        self.v_x -= omega * self.y
        self.v_y += omega * self.x


def calc_esc_vel(target: Planet, impactor: Planet):
    # Calculate escape velocity of the system (Barr 2016)
    M_tot = ((target.part_mass[0] * len(target.part_mass)) + (impactor.part_mass[0] * len(impactor.part_mass))) * c.M_earth.value # Total mass of system (kg)

    R_i = np.max(np.sqrt(impactor.x**2 + impactor.y**2 + impactor.z**2)) * c.R_earth.value # Radius of impactor (m)
    R_t = np.max(np.sqrt(target.x**2 + target.y**2 + target.z**2)) * c.R_earth.value # Radius of target (m)

    G = c.G.value # Gravitational constant in (R_Earth^3 / (M_Earth * s^2))

    v_esc = np.sqrt((2 * G * M_tot) / (R_i + R_t)) # Escape velocity in (m/s)

    v_esc /= 1000.0 # km/s

    return v_esc

def calc_esc_vel_old(target: Planet, impactor: Planet):
    # Calculate escape velocity of the system (Barr 2016)
    M_tot = target.mass[-1][-1] + impactor.mass[-1][-1] # Total mass of system (kg)

    R_i = impactor.r[-1][-1] # Radius of impactor (m)
    R_t = target.r[-1][-1] # Radius of target (m)

    v_esc = np.sqrt((2 * c.G.value * M_tot) / (R_i + R_t)) # Escape velocity in (m/s)

    return v_esc

def calc_impactor_vel(v_imp: float, v_esc: float):
    # Calculate impactor velocity at infinity (Barr 2016)
    v_inf = np.sqrt(v_imp**2 - v_esc**2)
    return v_inf

def write_tipsy_all(target: Planet, impactor: Planet, out: str):
    # Write out the joined data to a tipsy file
    mass = np.concatenate((target.part_mass, impactor.part_mass))

    x = np.concatenate((target.x, impactor.x))
    y = np.concatenate((target.y, impactor.y))
    z = np.concatenate((target.z, impactor.z))

    v_x = np.concatenate((target.v_x, impactor.v_x))
    v_y = np.concatenate((target.v_y, impactor.v_y))
    v_z = np.concatenate((target.v_z, impactor.v_z))

    rho = np.concatenate((target.part_rho, impactor.part_rho))
    T = np.concatenate((target.part_T, impactor.part_T))
    h = np.concatenate((target.part_h, impactor.part_h))

    gdata = np.column_stack((mass, x, y, z, v_x, v_y, v_z, rho, T, h, np.zeros_like(x), np.zeros_like(x)))
    ddata = np.zeros((0,9))
    sdata = np.zeros((0,11))

    data_header = np.array([x.shape[0], 3, x.shape[0], 0, 0, 0])

    rt.writetipsy(gdata, ddata, sdata, out, data_header)

    # Material files

    # Assuming an imput file: [Planet name];[Layer 1 material];[Layer 2 material]
    planets = {target.name: target, impactor.name: impactor}
    with open("./datafiles/materials.dat", "rt") as inp:
        for line in inp:
            if "#" in line:
                continue
            parts = line.strip().split(";")
            planet = planets.get(parts[0], None)

            if planet is None:
                raise KeyError(f"Planet {parts[0]} is not recognized here!")
            
            temp = planet.part_mat.copy()

            for i in range(1, len(parts)):
                planet.part_mat[temp == (i-1)] = float(parts[i])

    # Printing out joined material files
    for i in range(np.max(np.concatenate((target.part_mat, impactor.part_mat)).astype(int)) + 1):
        mat_t = (target.part_mat == i).astype(float)
        mat_i = (impactor.part_mat == i).astype(float)
        mat = np.concatenate((mat_t, mat_i))
        rt.writetipsyaux(mat, f"Material{i+1}", out)

if __name__ == "__main__":
    t = Planet(name = "P1")
    i = Planet(name = "P2")

    t.build_planet(5000)
    i.build_planet(5000)

    write_tipsy_all(t, i, "test_materials.00000")

    exit()


    N_tot = 10000
    v_imp = 0.5 # R_Earth/s
    v_imp = v_imp * c.R_earth.value # m/s

    # t = Planet("./sodshock_initial.txt", "Sod_Shock")
    # t = Planet("../planetstuff/earth_multiple3.dat", "Earth")
    t = Planet("../planetstuff/theia_multipleT.dat", "Theia")
    t.build_planet(int(N_tot/2), add_more_particles=True)
    
    fig, ax = plt.subplots(1,2, figsize=(10,5))
    ax[0].plot(np.concatenate(t.r), np.concatenate(t.rho), "b-", label="Target")
    ax[0].plot(np.sqrt(t.x**2 + t.y**2 + t.z**2), t.part_rho, "go", label="Particles")
    r = np.sqrt(t.x**2 + t.y**2 + t.z**2).round()
    r, nums = np.unique(r, return_counts=True)
    ax[1].plot(r, nums, "go", label="Original")

    t.relax()
    r = np.sqrt(t.x**2 + t.y**2 + t.z**2).round()
    r, nums = np.unique(r, return_counts=True)
    ax[0].plot(np.sqrt(t.x**2 + t.y**2 + t.z**2), t.part_rho, "ro", alpha=0.5, label="Relaxed")
    ax[1].plot(r, nums, "ro", alpha=0.5, label="Relaxed")

    ax[0].set_xlabel("r (m)")
    ax[0].set_ylabel(r"Density $(kg/m^3)$")
    ax[1].legend()
    ax[1].set_xlabel("r (m)")
    ax[1].set_ylabel("Number of particles")
    fig.tight_layout()

    fig.savefig(f"Relax_test_{t.name}.png", dpi=300)

    exit()

    ############################
    #          Target          #
    ############################
    print("Reading target file")
    target = Planet("../planetstuff/earth_multiple3.dat", "Earth")

    print("Building target:")
    target.build_planet(int(N_tot/2))

    print("Relaxing planet")
    target.relax()

    ############################
    #         Impactor         #
    ############################
    print("Reading impactor file")
    impactor = Planet("../planetstuff/theia_multipleT.dat", "Theia")

    print("Building impactor:")
    impactor.build_planet(int(N_tot/2))

    print("Relaxing impactor")
    impactor.relax()

    ############################
    #       Impact setup       #
    ############################
    v_esc = calc_esc_vel(target, impactor)
    vinf = calc_impactor_vel(v_imp, v_esc)

    impactor.add_vel(-vinf, 1e-6, 1e-6)
    target.add_vel(1e-6, 1e-6, 1e-6)    

    print("Shifting impactor")
    impactor.shift_distance(3 * target.r[-1][-1], 45.0, target.r[-1][-1])

    print("Writing out to tipsy file")
    write_tipsy_all(target, impactor, "Impact_setup.00000")