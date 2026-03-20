from Planet import *
import os

target_file = "./datafiles/Earth_PES095_2layer.dat"
target_name = "Earth"
impactor_file = "./datafiles/theia13ms.dat"
impactor_name = "Theia"
output = "impact.00000"
r = 0.0
phi = 45 #np.rad2deg(np.arcsin(0.80))

def relax(planet: Planet, N_tot: float):
    # Only relaxing a planet, if there is no relaxed version already
    exp = int(np.floor(np.log10(abs(N_tot))))
    filename = f"./Relax/{planet.name}_{exp}"
    if os.path.exists(filename + ".00215"):
        planet.read_from_tipsy(filename + ".00215")
        print(f"Relaxation file found for {planet.name}. Reading existing file instead...")
    else:
        planet.relax(N_tot)

def dist_part(M_t: float, M_i: float, N_tot: float):
    # Have equal massed particles in both planets
    N_t = int((M_t * N_tot) / (M_i + M_t))
    N_i = int((M_i * N_tot) / (M_i + M_t))

    return N_t, N_i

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

def calc_vimp_L(L_col: float, M_t: float, M_i: float, phi: float, v_esc: float, L_EM: float):
    M_T = M_i + M_t
    gamma = M_i / M_T
    b = np.sin(np.deg2rad(phi))

    v_imp = L_col / (13.0 * L_EM * b * M_T**(5.0/3.0) * gamma * v_esc)

    return v_imp

def build_planets(N_tot: float, v_imp: float, res_file: str = "./Results.md"):
    L_EM = 3.61e34 # Earth-Moon system angular momentum in kg m^2 / s
    dSecUnit = 806.727 # Second unit in Gasoline
    L_EM = (L_EM * dSecUnit) / (c.M_earth.value * c.R_earth.value**2) # The same in code units

    # Creating planets
    target = Planet(target_file, target_name)
    impactor = Planet(impactor_file, impactor_name)

    # Get their masses
    M_t = target.mass[-1][-1]
    M_i = impactor.mass[-1][-1]

    # Calculate number of particles for them
    N_t, N_i = dist_part(M_t, M_i, N_tot)

    # Build planets with same particle mass AND smoothing length
    print("Building target: ")
    m0, h = target.build_planet(N_t, add_more_particles=True)

    print("Builting impactor: ")
    impactor.build_planet(N_i, add_more_particles=True, const_h=h)

    # Relax
    relax(target, N_tot)
    relax(impactor, N_tot)

    # Calculate escape velocity
    v_esc = calc_esc_vel(target, impactor)

    # Recalculate mass, get radius
    M_t = target.part_mass[0] * len(target.part_mass)
    M_i = impactor.part_mass[0] * len(impactor.part_mass)

    R_t = np.max(np.sqrt(target.x**2 + target.y**2 + target.z**2))
    R_i = np.max(np.sqrt(impactor.x**2 + impactor.y**2 + impactor.z**2))

    # Shift impactor
    impactor.shift_distance(r, phi, R_t)

    # Move everythin to the center of mass
    mass = np.concatenate((target.part_mass, impactor.part_mass))
    x = np.concatenate((target.x, impactor.x))
    y = np.concatenate((target.y, impactor.y))
    z = np.concatenate((target.z, impactor.z))
    M_sys = np.sum(mass)
    R_cm = [np.sum(mass * x) / M_sys, np.sum(mass * y) / M_sys, np.sum(mass * z) / M_sys]

    target.shift_coordinates(-R_cm[0], -R_cm[1], -R_cm[2])
    impactor.shift_coordinates(-R_cm[0], -R_cm[1], -R_cm[2])

    # Add velocity to the system - centering to COM
    v_imp = v_imp / 7.90519 # Converting km/s to code units

    # L_imp = 1.26 * L_EM
    # v_imp = calc_vimp_L(L_imp, M_t, M_i, phi, v_esc / 7.90519, L_EM)

    v_ximp = - (M_t / M_sys) * v_imp
    v_xtar = (M_i / M_sys) * v_imp

    L_i0 = calc_L(impactor)
    L_t0 = calc_L(target)

    impactor.add_vel(v_ximp, 0.0, 0.0, reset=False)
    target.add_vel(v_xtar, 0.0, 0.0, reset=False)

    # Calculate angular momentum
    L_i = calc_L(impactor)
    L_t = calc_L(target)

    # Write out results
    if os.path.exists(res_file):
        with open(res_file, 'a') as res:
            res.write(f" {fmt_short_e(N_tot):5} | {np.sin(np.deg2rad(phi)):15.4f} | {(np.linalg.norm(L_i) + np.linalg.norm(L_t))/L_EM:24.4f} |")
    else:
        print(f"L_sys = {((np.linalg.norm(L_i) + np.linalg.norm(L_t)) / L_EM):.4f}, v_imp = {(v_imp*7.90519):.4f}, v_esc = {(v_esc):.4f}")
        # print(f"L before = {L_i0 + L_t0}")
        # print(f"L after = {L_i + L_t}")

    write_tipsy_all(target, impactor, output)

    return M_t, R_t, M_i, R_i

if __name__ == "__main__":
    build_planets(1e6, 9.17, res_file='')