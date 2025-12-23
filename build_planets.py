"""
To handle easier the different impact setups
Using Planet.py as base, this is just user interface
"""

from Planet import *
import sys
import copy
from scipy.optimize import newton

def read_file(file: str):
    # Read data from a file
    params = {}
    with open(file, "rt") as inp:
        for line in inp:
            if line[0] == "#":
                continue
            line = line.strip()
            parts = line.split(" = ")
            params[parts[0]] = parts[1]
    return params

def interactive():
    params = {}
    params["target_file"] = input("File of target: ")
    params["target_name"] = input("Name of target: ")
    params["impact_file"] = input("File of impactor: ")
    params["impact_name"] = input("Name of impactor: ")
    params["N_tot"] = float(input("Total number of particles: "))
    params["add_more_particles"] = bool(input("Add more particles (if N_shell = 0): (bool) "))
    if input("Shift impactor in 3D (y/n) ") == 'y':
        print(" In untis of R_Earth: ")
        params["xshift"] = float(input(" Shift in x: "))
        params["yshift"] = float(input(" Shift in y: "))
        params["zshift"] = float(input(" Shift in z: "))
    else:
        params["r"] = float(input(" Distance of bodies (R_Earth): "))
        params["phi"] = float(input(" Impact angle (deg): "))
    params['v_imp'] = float(input("Impact velocity (in units of km/s): "))
    params["output"] = input("Output file name: ")
    return params

def calc_vimp(L_col: float, phi: float, v_esc: float, L_EM: float, target: Planet, impactor: Planet):
    M_i = impactor.part_mass[0] * len(impactor.part_mass)
    M_tot = (target.part_mass[0] * len(target.part_mass)) + M_i
    gamma = M_i / M_tot

    v_imp = L_col / (1.3 * L_EM * np.sin(np.deg2rad(phi)) * M_tot**(5.0 / 3.0) * (gamma / 0.1) * v_esc)

    return v_imp

def calc_L(p: Planet):
    L = np.array([0.0, 0.0, 0.0])
    r = np.column_stack((p.x, p.y, p.z))
    v = np.column_stack((p.v_x, p.v_y, p.v_z))

    L = (p.part_mass[:, None] * np.cross(r, v)).sum(axis=0)

    return L

def fmt_short_e(x):
    if x == 0:
        return "0.0e0"
    exp = int(np.floor(np.log10(abs(x))))
    mant = x / 10**exp
    return f"{mant:.1f}e{exp}"

def build_planets(input_file: str = None, distr: str = "equal", results_file: str = "Results.md"):
    L_EM = 3.61e34 # Earth-Moon system angular momentum in kg m^2 / s
    dSecUnit = 806.727
    L_EM = (L_EM * dSecUnit) / (c.M_earth.value * c.R_earth.value**2) # The same in code units

    if input_file:
        if os.path.exists(input_file):
            params = read_file(input_file)
        else:
            raise FileNotFoundError(f"Input file {input_file} not found")
    else:
        params = interactive()

    target = Planet(params["target_file"], params["target_name"])
    impactor = Planet(params["impact_file"], params["impact_name"])

    if distr == "same-mass":
        N_tot = float(params["N_tot"]) # Total number of particles
        M_t = target.mass[-1][-1] # Mass of the bodies
        M_i = impactor.mass[-1][-1]

        N_t = int((M_t * N_tot) / (M_i + M_t)) # Number of target particles
        N_i = int((M_i * N_tot) / (M_i + M_t)) # Number of impactor particles

        print(f"Building {target.name}")
        h = target.build_planet(N_t, add_more_particles=bool(params["add_more_particles"]))[1]

        print(f"Building {impactor.name}")
        impactor.build_planet(N_i, add_more_particles=bool(params["add_more_particles"]), const_h=h)
    else:
        print(f"Building {target.name}")
        h = target.build_planet(int(float(params["N_tot"])/2), add_more_particles=bool(params["add_more_particles"]))[1]

        print(f"Building {impactor.name}")
        impactor.build_planet(int(float(params["N_tot"])/2), add_more_particles=bool(params["add_more_particles"]), const_h=h)

    print("Relaxing planets")
    target.relax(float(params["N_tot"]))
    impactor.relax(float(params["N_tot"]))

    # Need to get the escape velocity before shifting coordinate system
    v_esc = calc_esc_vel(target, impactor) / 7.90519

    R_i = np.max(np.sqrt(impactor.x**2 + impactor.y**2 + impactor.z**2))
    R_t = np.max(np.sqrt(target.x**2 + target.y**2 + target.z**2))

    print("Shifting impactor")
    if "r" in params.keys():
        impactor.shift_distance(float(params['r']), float(params['phi']), np.sqrt(target.x**2 + target.y**2 + target.z**2)[-1])
    else:
        impactor.shift_coordinates(float(params["xshift"]), float(params['yshift']), float(params["zshift"]))

    # Move everything to center of mass
    mass = np.concatenate((target.part_mass, impactor.part_mass))
    x = np.concatenate((target.x, impactor.x))
    y = np.concatenate((target.y, impactor.y))
    z = np.concatenate((target.z, impactor.z))
    M_sys = np.sum(mass)
    R_cm = [np.sum(mass * x) / M_sys, np.sum(mass * y) / M_sys, np.sum(mass * z) / M_sys]

    target.shift_coordinates(-R_cm[0], -R_cm[1], -R_cm[2])
    impactor.shift_coordinates(-R_cm[0], -R_cm[1], -R_cm[2])

    print("Setting velocities")
    if 'v_imp' in params:
        v_imp = float(params['v_imp']) / 7.90519 # Converting to code units
    else:
        # Add impact velocity in a way that the total angular momentum is the desired (including planetary movement)
        # Iterating until the final angular momentum is the desired
        # Other method didn't work
        
        # L_i = np.linalg.norm(calc_L(impactor))
        # L_t = np.linalg.norm(calc_L(target))

        # L_imp = float(params["L_imp"]) * L_EM

        # L_col = L_imp - (L_i + L_t)

        # v_imp = calc_vimp(L_col, float(params["phi"]), v_esc, L_EM, target, impactor)

        def get_v_from_L(L_imp, phi, target, impactor, v_esc, L_EM):
            impactor_cop = copy.deepcopy(impactor)
            target_cop = copy.deepcopy(target)

            L_i = np.linalg.norm(calc_L(impactor_cop))
            L_t = np.linalg.norm(calc_L(target_cop))

            L_imp = L_imp * L_EM

            L_col = L_imp - (L_i + L_t)

            v_imp = calc_vimp(L_col, phi, v_esc, L_EM, target_cop, impactor_cop)

            M_tar = np.sum(target_cop.part_mass)
            M_imp = np.sum(impactor_cop.part_mass)
            v_ximp = - (M_tar / (M_tar + M_imp)) * v_imp
            v_xtar = (M_imp / (M_tar + M_imp)) * v_imp

            impactor_cop.add_vel(v_ximp, 0.0, 0.0)
            target_cop.add_vel(v_xtar, 0.0, 0.0)

            L_i = np.linalg.norm(calc_L(impactor_cop))
            L_t = np.linalg.norm(calc_L(target_cop))

            L_sys = (L_i + L_t) / L_EM

            return L_sys, v_imp
        
        def f(L_imp, L_des, phi, target, impactor, v_esc, L_EM):
            L_sys, _ = get_v_from_L(L_imp, phi, target, impactor, v_esc, L_EM)
            return L_sys - L_des
        
        L_imp = newton(f, x0 = float(params["L_imp"]), args=(float(params["L_imp"]), float(params["phi"]), target, impactor, v_esc, L_EM),  tol=1e-6, maxiter=50)

        L_sys, v_imp = get_v_from_L(L_imp, float(params["phi"]), target, impactor, v_esc, L_EM)

    # Center the impact velocity
    M_tar = np.sum(target.part_mass)
    M_imp = np.sum(impactor.part_mass)
    v_ximp = - (M_tar / (M_tar + M_imp)) * v_imp
    v_xtar = (M_imp / (M_tar + M_imp)) * v_imp

    impactor.add_vel(v_ximp, 0.0, 0.0)
    target.add_vel(v_xtar, 0.0, 0.0)

    L_i = np.linalg.norm(calc_L(impactor))
    L_t = np.linalg.norm(calc_L(target))

    if os.path.exists(results_file):
        with open(results_file, 'a') as res:
            res.write(f" {fmt_short_e(float(params['N_tot'])):5} | {np.sin(np.deg2rad(float(params['phi']))):15.4f} | {(L_i + L_t)/L_EM:24.4f} |")
    else:
        print(f"L_sys = {((L_i + L_t) / L_EM):.4f}, v_imp = {(v_imp*7.90519):.4f}, v_esc = {(v_esc * 7.90519):.4f}")
        M_i = impactor.part_mass[0] * len(impactor.part_mass)
        M_t = target.part_mass[0] * len(target.part_mass)
        print(f"M_i = {M_i:.4f}, M_t = {M_t:.4f}, M_tot = {(M_i + M_t):.4f}")
        print(f"R_i = {R_i:.4f}, R_t = {R_t:.4f}")
        

    write_tipsy_all(target, impactor, params["output"])

    M_pi_t = (target.part_mass[0] * len(target.part_mass)) # Pre-impact mass of target
    R_pi_t = np.max(np.sqrt(target.x**2 + target.y**2 + target.z**2)) # Pre-impact radius of target
    M_pi_i = (impactor.part_mass[0] * len(impactor.part_mass)) # Pre-impact mass of impactor

    return M_pi_t, R_pi_t, M_pi_i

if __name__ == "__main__":
    if len(sys.argv) > 1:
        input_file = sys.argv[1]
        build_planets(input_file, results_file="", distr="same-mass")
    else:
        build_planets()