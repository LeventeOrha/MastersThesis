#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <omp.h>

#define EPS 1e-6
#define MAX_STEP 10000

double gamma_my(double t, double z)
{
    double result = pow(t, z-1) * exp(-t);
    return result;
}

double gammainc(double z, double a)
{
    double b = log(1.0/EPS) + (a-1) * log(log(1.0/EPS)); // I want to have an ending point where e^{-b} * b^{a-1} <= epsilon -> good starting guess
    int N = MAX_STEP;
    double dx = (b-a) / ((double)N);
    double result = 0;

    #pragma omp parallel for reduction(+:result)
    for (int k = 0; k < N; k++)
    {
        double xk, xkp1, fk, fkp1;
        xk = a + (double)k * dx;
        xkp1 = a + ((double)k + 1) * dx;

        fk = gamma_my(xk, z);
        fkp1 = gamma_my(xkp1, z);

        result += (fk + fkp1)/(2.0) * dx;
    }

    return result;
}

int array_equal(double *a, double *b, int as, int bs) // 0 if false, 1 if true
{
    if (as != bs) return 0;
    else
    {
        for (int i = 0; i < as; i++)
        {
            if (a[i] != b[i]) return 0;
        }
    }
    return 1;
}

double *linspace(double a, double b, int c)
{
    double *result = (double*)malloc(c * sizeof(double));
    double h = (b - a) / ((double)c - 1.0);

    result[0] = a;

    for (int i = 0; i < c-1; i++)
    {
        result[i] = a + h * (double)i;
    }

    result[c-1] = b;

    return result;
}