/*
Code to test if varpoly.c works like expected for specific densities and material

Author: Levente Orha
leventeorha@gmail.com

Compile with:
gcc main.c varpoly.c utils.c -o main.exe -lm

*/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <omp.h>
#include "utils.h"
#include "varpoly.h"

int main()
{
    double rho = 10000.0;
    double T = 0.0;

    int debug = 0; // For debugging, printing everything (1 - true, 0 - false)

    varpoly s = create_material(3300.0, 95e9, 4.2, 36.0, 18.0, 0.3, 0.001, 4.445, 5.0/3.0, 0.89);

    checkmat(&s, rho, T);
    if (rho >= s.rho0)
    {
        U_cont(&s);
    }
    else
    {
        U_exp(&s);
    }
    T = calculate_T(&s, rho, s.U_c * 5.0);

    

    double P, cs;

    P = calculate_P(&s, rho, T);
    cs = calculate_cs(&s, rho, T);

    if (debug == 1)
    {
        printf("%lg; %lg; %lg\n", s.A0, s.A1, s.A2);
        printf("%lg; %lg\n", s.B0, s.Bexp0);
        printf("%lg; %lg; %lg\n", s.C, s.D, s.E);
        printf("%lg; %lg\n", s.delta, s.eta_critic);
        printf("%lg; %lg\n", s.G1, s.G2);
        printf("%lg; %lg; %lg; %lg; %lg\n", s.grun0, s.grun_q0, s.grun_c, s.grun_d, s.grun_ideal);
        printf("%lg; %lg; %lg\n\n", s.rho_crit, s.tmin, s.T);

        printf("%lg; %lg; %lg; %lg\n", s.B, s.B_c, s.dBdP_c, s.d2BdP_c);
        printf("%lg; %lg\n", s.cs, s.Cv);
        printf("%lg\n", s.eta);
        printf("%lg; %lg\n", s.grun, s.grun_q);
        printf("%lg\n", s.rho);
        printf("%lg; %lg; %lg\n", s.t, s.dtdP, s.d2tdP);
        printf("%lg\n", s.U_c);
    }
    

    printf(" P/rho = %lg\n c_s = %lg\n", s.P / s.rho, s.cs);

    return 0;
}