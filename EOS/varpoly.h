/*
Header for varpoly.c, the Equation of State of Wissing and Hobbs 2020a 

Author: Levente Orha
leventeorha@gmail.com
*/

#ifndef VARPOLY
#define VARPOLY

#define EPS 1e-6

// "Class" of varpoly, including all used variables
typedef struct {

    // Material constants
    double A0,
           A1,
           A2,
           B0,
           Bexp0,
           C, D, E,
           delta,
           eta_critic,
           G1, G2, 
           grun0, grun_q0,
           grun_c, grun_d, 
           grun_ideal,
           P_a, P_b, rho0,
           rho_crit,
           tmin,
           T,
           a_vap, b_vap,

    // Properties that change
           B, B_c,
           dBdP_c, d2BdP_c, 
           cs, 
           Cv,
           eta,
           grun, grun_q,
           P, P_c, P_vib, 
           rho,
           t,
           dtdP, d2tdP,
           U_c;

}varpoly;

// Finds the transition density for when to switch to TFD scheme (Vhigh pressure)
double findcrit(varpoly *s, double rho, double n_dyne);

// Function to create a new material
varpoly create_material(double rho0, double B0, double dBdP0, double AA, double ZZ, double tmin, double delta, double a, double b, double c);

// Checks if new rho or T is called
void checkmat(varpoly *s, double rho, double T);

// Codes for rho >= rho0
// Calculates the cold pressure 
void press_cont(varpoly *s);

// Cold bulk modulus and its derivatives
void bulk_cont(varpoly *s);

// Calculate t-parameter and its pressure derivatives
void t_param_cont(varpoly *s);

// Calculate gruneisen and derivative
void grun_cont(varpoly *s);

// Calculate internal energy at 0.0 temperature
void U_cont(varpoly *s);

// Code when rho < rho0 (expansion)
// Calculates the cold pressure 
void press_exp(varpoly *s);

// Cold bulk modulus and its derivatives
void bulk_exp(varpoly *s);

// Calculate gruneisen and derivative
void grun_exp(varpoly *s);

// Calculate internal energy at 0.0 temperature
void U_exp(varpoly *s);

// Other useful, wrapper functions
// Calculates vibrational pressure
void calc_P_vib(varpoly *s);

// Get whole pressure
double calculate_P(varpoly *s, double rho, double T);

// Calculate whole bulk modulus 
void calculate_B(varpoly *s, double rho, double T);

// Calculate speed of sound
double calculate_cs(varpoly *s, double rho, double T);

// Get the temperature from the internal energy
double calculate_T(varpoly *s, double rho, double U);

#endif