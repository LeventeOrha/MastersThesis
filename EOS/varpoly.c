/*
Equation of State of Wissing and Hobbs 2020a 

Author: Levente Orha
leventeorha@gmail.com
*/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "varpoly.h"
#include "utils.h"

double findcrit(varpoly *s, double rho, double n_dyne)
{
    double result;

    double n_num = (25.0/9.0) * (s->C) * pow(rho, 5.0/3.0) - (16.0/9.0) * (s->D) * pow(rho, 4.0/3.0) - (s->E) * rho,
           n_denom = (5.0/3.0) * (s->C) * pow(rho, 5.0/3.0) - (4.0/3.0) * (s->D) * pow(rho, 4.0/3.0) - (s->E) * rho,
           n_guess = n_num/n_denom;

    s->A2 = n_guess - (n_dyne - n_guess) * pow((s->rho0)/rho, n_dyne/(n_dyne - n_guess));
    s->A1 = n_dyne / (n_dyne - (s->A2));
    s->A0 = n_dyne - (s->A2);

    double B_1 = n_denom,
           B_2 = log(s->B0) + ((s->A0)/(s->A1)) * (1 - pow((s->rho0) / rho, s->A1)) + (s->A2) * log(rho/(s->rho0));
    
    B_2 = exp(B_2);

    result = B_2 - B_1;

    return result;
}

varpoly create_material(double rho0, double B0, double dBdP0, double AA, double ZZ, double tmin, double delta, double a, double b, double c)
{
    varpoly self;

    self.rho0 = rho0;
    self.B0 = B0;
    self.tmin = tmin;
    self.delta = delta;
    self.T = 0.0;
    self.rho = rho0;
    self.eta = self.rho / self.rho0;
    self.Cv = 24943.0 / AA;

    // FindA function
    double AoZ = AA / ZZ;
    self.C = 5.16e12 / (pow(2690.0 * AoZ, 5.0/3.0));
    self.D = 5.16e12 / (pow(2690.0 * AoZ, 4.0/3.0)) * (0.20732 + 0.40726 * pow(ZZ, 2.0/3.0));
    self.E = 5.16e12 / (2690.0 * AoZ) * 0.01407;

    // Newton-Raphson to find critical density
    double rho_crit_n, fx, dfx,
           diff = 1.0,
           rho_crit_np1 = rho0 * 2e8,
           eps = 2.2e-16, // Machine precision epsilon for double
           h = sqrt(eps) * rho_crit_np1;

    int i = 0;

    while (diff > EPS && i <= 1000) // Maximum a thousand steps to make
    {
        rho_crit_n = rho_crit_np1;
        dfx = (findcrit(&self, rho_crit_n + h, dBdP0) - findcrit(&self, rho_crit_n - h, dBdP0)) / (2.0*h);
        fx = findcrit(&self, rho_crit_n, dBdP0);
        rho_crit_np1 = rho_crit_n - (fx / dfx);
        diff = rho_crit_n - rho_crit_np1;
        diff = fabs(diff);
        i += 1;
    }

    printf("Critical density iteration done in %d steps.\n", i);
    self.rho_crit = rho_crit_np1;

    self.eta_critic = self.rho_crit / self.rho0;

    double x2 = self.A0 / self.A1,
           n = (self.A1 + self.A2) / self.A1,
           d = 1.0 / self.A1;

    self.G1 = pow(x2, n-1) * gammainc(1.0-n, x2);
    self.G2 = (1.0 / d) * (pow(x2, d) * gammainc(1.0 - n, x2) - gammainc(1.0 - n + d, x2));

    // Initial gruneisen parameters, I know here that rho = rho0
    self.rho = rho0;
    self.eta = 1.0;
    press_cont(&self);
    bulk_cont(&self);
    t_param_cont(&self);
    grun_cont(&self);

    self.grun0 = self.grun;
    self.grun_q0 = self.grun_q;

    // Createexpstate function included here
    self.P_a = a;
    self.P_b = b;
    self.Bexp0 = self.B0 / (a - b);
    self.grun_c = c;
    self.grun_ideal = 1.0 / 3.0;

    double yk = 1.0 + self.grun0 - self.grun_ideal;

    self.grun_d = yk * c + self.grun_q0 * self.grun0;

    return self;
}

void checkmat(varpoly *s, double rho, double T)
{
       if (s->rho != rho || s->T != T)
       {
              s->rho = rho;
              s->T = T;
              s->eta = s->rho / s->rho0;
       }
}

// Contraction (rho >= rho_0)
void press_cont(varpoly *s)
{
       double x2 = s->A0 / s->A1,
              x1 = x2 * pow(s->eta, -s->A1),
              n = (s->A1 + s->A2) / s->A1,
              g1 = pow(x1, n - 1.0) * gammainc(1.0 - n, x1),
              d = s->B0 * exp(x2) / (s->A1),
              P_poly = d * (pow(s->eta, s->A2) * g1 - s->G1);

       double eta, P1, P2;

       if (s->rho > s->rho_crit)
       {
              eta = s->eta_critic;
              P1 = s->C * pow(s->rho_crit, 5.0/3.0) - s->D * pow(s->rho_crit, 4.0/3.0) - s->E * s->rho_crit;
              P2 = s->C * pow(s->rho, 5.0/3.0) - s->D * pow(s->rho, 4.0/3.0) - s->E * s->rho;
       }
       else
       {
              eta = s->eta;
              P1 = 0.0;
              P2 = 0.0;
       }

       s->P_c = (P_poly - P1) + P2;
}

void bulk_cont(varpoly *s)
{
       if (s->rho > s->rho_crit)
       {
              // Cold bulk modulus
              s->B_c = 5.0 / 3.0 * s->C * pow(s->rho, 5.0/3.0);
              s->B_c -= 4.0 / 3.0 * s->D * pow(s->rho, 4.0/3.0);
              s->B_c -= s->E * s->rho;

              // First derivative of it
              double n_num, n_denom;

              n_num = 25.0 / 9.0 * s->C;
              n_num -= 16.0 / 9.0 * s->D * pow(s->rho, -1.0/3.0);
              n_num -= s->E * pow(s->rho, -2.0/3.0);

              n_denom = 5.0 / 3.0 * s->C;
              n_denom -= 4.0/3.0 * s->D * pow(s->rho, -1.0/3.0);
              n_denom -= s->E * pow(s->rho, -2.0/3.0);

              s->dBdP_c = n_num / n_denom;

              // Second derivative
              double dn_num, dn_denom;

              dn_num = 16.0 / 27.0 * s->D * pow(s->rho, -4.0/3.0);
              dn_num += 2.0 / 3.0 * s->E * pow(s->rho, -5.0/3.0);

              dn_denom = 4.0 / 9.0 * s->D * pow(s->rho, -4.0/3.0);
              dn_denom += 2.0 / 3.0 * s->E * pow(s->rho, -5.0/3.0);

              s->d2BdP_c = s->rho * s->dBdP_c / s->B_c;
              s->d2BdP_c *= dn_num / n_num - dn_denom / n_denom;
       }
       else
       {
              // Cold bulk modulus
              double B1 = log(s->B0);
              B1 += s->A0 / s->A1 * (1.0 - pow(s->rho0 / s->rho, s->A1));
              B1 += s->A2 * log(s->eta);

              s->B_c = exp(B1);

              // First derivative
              s->dBdP_c = s->A0 * pow(s->eta, -s->A1) + s->A2;

              // Second derivative
              s->d2BdP_c = - (s->A1 * (s->dBdP_c - s->A2))/(s->B_c);
       }
}

void t_param_cont(varpoly *s)
{
       // t-parameter
       s->t = (s->tmin - 2.5) * pow(s->rho0 / s->rho, s->delta) + 2.5;

       // First derivative
       s->dtdP = -s->delta * (s->t - 2.5) / s->B_c;

       // Second derivative
       s->d2tdP = s->dBdP_c * (2.5 - s->t);
       s->d2tdP += s->B_c * s->dtdP;
       s->d2tdP *= -(s->delta) / (s->B_c * s->B_c);

       // s->d2tdP = - (s->delta) / (s->B_c * s->B_c) * (s->dBdP_c * (2.5 - s->t) + s->B_c * s->dtdP);
}

void grun_cont(varpoly *s)
{
       // Gruneisen parameter
       double F, Ng, Tg, taug, Dg;

       F = s->P_c / s->B_c;

       Ng = s->dBdP_c / 2.0 - 1.0 / 6.0;
       Tg = (s->t / 3.0) * (1.0 - F / 3.0);
       taug = (s->P_c / 3.0) * s->dtdP;
       Dg = 1.0 - (2.0 * s->t / 3.0) * F;

       s->grun = (Ng - Tg - taug) / Dg;

       // Derivative (?)
       double dF, dD, dN, dT, dtau, dgrun;

       dF = 1.0 / s->B_c - (s->P_c * s->dBdP_c) / (s->B_c * s->B_c);

       dN = s->d2BdP_c / 2.0;
       dD = (-2.0 / 3.0) * (s->dtdP * F + dF * s->t);
       dtau = (1.0 / 3.0 ) * (s->dtdP + s->P_c * s->d2tdP);
       dT = ((s->dtdP) / 3.0) * (1.0 - F / 3.0) - (dF * s->t) / 9.0;

       dgrun = (1.0 / Dg) * ((dN - dtau - dT) - dD * s->grun);

       s->grun_q = (-s->B_c / s->grun) * dgrun;
}

void U_cont(varpoly *s)
{
       double d, xae, K, n, b, xe, C, Fc1, Fc2, Fc10, Fc20;

       d = (1.0 - s->A1) / s->A1;
       xae = s->A0 / s->A1;
       K = (s->B0 * exp(xae)/(s->A1 * s->A0 * s->rho0)) * pow(xae, -d);
       n = (s->A1 + s->A2) / s->A1;
       b = 1.0 / s->A1;
       xe = xae * pow(s->eta, -s->A1);
       C = pow(xae, n - 1.0) * gammainc(1.0 - n, xae);

       Fc1 = pow(xae, s->A2 / s->A1) * (1.0 / b * (pow(xe, b) * gammainc(1.0 - n, xe) - gammainc(1.0 - n + b, xe)));
       Fc2 = C * pow(xe, d + 1.0) / (d + 1.0);
       Fc10 = pow(xae, s->A2 / s->A1) * s->G2;
       Fc20 = C * pow(xae, d + 1.0) / (d + 1.0);

       s->U_c = - K * (Fc1 - Fc2 - Fc10 + Fc20);
}

// Expansion (rho < rho_0)
void press_exp(varpoly *s)
{
       s->P_c = s->Bexp0 * (pow(s->eta, s->P_a) - pow(s->eta, s->P_b));
}

void bulk_exp(varpoly *s)
{
       // Cold bulk modulus
       s->B_c = s->Bexp0 * (s->P_a * pow(s->eta, s->P_a) - s->P_b * pow(s->eta, s->P_b));

       // First derivative
       s->dBdP_c = (s->P_a * s->P_a) * pow(s->eta, s->P_a);
       s->dBdP_c -= (s->P_b * s->P_b) * pow(s->eta, s->P_b);
       s->dBdP_c *= s->Bexp0 / s->B_c;

       // Second derivative
       s->d2BdP_c = pow(s->P_a, 3) * pow(s->eta, s->P_a);
       s->d2BdP_c -= pow(s->P_b, 3) * pow(s->eta, s->P_b);
       s->d2BdP_c -= s->dBdP_c;
       s->d2BdP_c *= s->Bexp0 / (s->B_c * s->B_c);
}

void grun_exp(varpoly *s)
{
       double yk, K;

       // Gruneisen parameter
       yk = 1.0 + s->grun0 - s->grun_ideal;

       s->grun = yk * pow(s->eta, s->grun_c) - pow(s->eta, s->grun_d) + s->grun_ideal;

       // Derivative
       K = s->grun_d * pow(s->eta, s->grun_d);
       K -= s->grun_c * yk * pow(s->eta, s->grun_c);

       s->grun_q = K / s->grun;
}

void U_exp(varpoly *s)
{
       double K, a, b;

       K = s->B0 / (s->P_a - s->P_b);
       a = s->P_a;
       b = s->P_b;

       s->U_c = K * ((pow(s->rho, a - 1.0)) / (pow(s->rho, a) * (a - 1.0)) + (pow(s->rho, b - 1.0)) / (pow(s->rho, b) * (1.0 - b)));
}

// Other, wrapper functions
void calc_P_vib(varpoly *s)
{
       s->P_vib = s->Cv * s->T * s->grun * s->rho;
}

double calculate_P(varpoly *s, double rho, double T)
{
       checkmat(s, rho, T);
       if (rho >= s->rho0)
       {
              press_cont(s);
              bulk_cont(s);
              t_param_cont(s);
              grun_cont(s);
       }
       else
       {
              press_exp(s);
              bulk_exp(s);
              grun_exp(s);
       }
       calc_P_vib(s);
       s->P = s->P_c + s->P_vib;

       return s->P;
}

void calculate_B(varpoly *s, double rho, double T)
{
       checkmat(s, rho, T);

       if (rho >= s->rho0)
       {
              press_cont(s);
              bulk_cont(s);
              t_param_cont(s);
              grun_cont(s);
       }
       else
       {
              press_exp(s);
              bulk_exp(s);
              grun_exp(s);
       }
       calc_P_vib(s);

       s->B = s->B_c + s->P_vib * (1.0 - s->grun_q + s->grun);
}

double calculate_cs(varpoly *s, double rho, double T)
{
       calculate_B(s, rho, T);

       double r = s->B / s->rho;
       s->cs = 0.0;

       if (r > 0.0)
       {
              s->cs = sqrt(r);
       }
       else // From Wissing & Hobbs 2020 I.
       {
              double a, b, P_vap;
              
              a = 14.5;
              b = 56000.0;
              P_vap = exp(a - b / T);

              s->cs = sqrt(s->grun * P_vap / s->rho);
       }
       
       return s->cs;
}

double calculate_T(varpoly *s, double rho, double U)
{
       checkmat(s, rho, 0.0);

       if (rho >= s->rho0)
       {
              U_cont(s);
       }
       else
       {
              U_exp(s);
       }
       if (s->U_c < 0.0)
       {
              s->U_c = 0.0;
              return 0;
       }

       double T = (U - s->U_c) / s->Cv;

       return T;
}