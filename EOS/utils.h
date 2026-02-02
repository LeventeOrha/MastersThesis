/*
Header for some utility functions for varpoly.c

Author: Levente Orha
leventeorha@gmail.com
*/

#ifndef UTILS
#define UTILS

// Gamma function (my own version)
double gamma_my(double t, double z);

// Incomplete gamma function (ONLY upper)
double gammainc(double z, double a);

// Check if two arrays are equal (array a, array b, size of a, size of b)
int array_equal(double *a, double *b, int as, int bs);

// Numpy linspace function
double *linspace(double a, double b, int c);

#endif