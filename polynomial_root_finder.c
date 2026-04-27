#ifdef BASH
clang polynomial_root_finder.c -lm -std=c2x -o polynomial_root_finder && ./polynomial_root_finder "$@"
rm polynomial_root_finder
exit 0
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "root_finding.h"

enum {
    NEWTON_RAPHOSN = 1,
    SECANT         = 2,
    HALLEY         = 3,
    BAIRSTOW       = 4,
};

static Slicef64 current_poly;

f64 poly_wrapper_f64(f64 x) {
    return horner_derivative_f64(current_poly, x).fx;
}

c64 poly_wrapper_c64(c64 z) {
    return horner_derivative_c64(current_poly, z).pz;
}

void print_polynomial(Slicef64 poly) {
    printf("\nTarget Polynomial:\n P(x) = ");
    bool first = true;
    for (i64 i = poly.len - 1; i >= 0; i--) {
        f64 coef = poly.data[i];
        if (coef == 0) continue;
        if (!first && coef > 0) printf(" + ");
        if (coef < 0) printf(" - ");
        else if (first && coef < 0) printf("-");
        f64 abs_coef = fabs(coef);
        if (abs_coef != 1 || i == 0) printf("%g", abs_coef);
        if (i > 0) printf("x");
        if (i > 1) printf("^%ld", i);
        first = false;
    }
    printf("\n");
}

int main(int argc, char *argv[]) {
    if (argc <= 1) {
        printf("Usage: %s <a_n> <a_n-1> ... <a_0>\n", argv[0]);
        return 1;
    }

    int num_coeffs = argc - 1;
    int degree = num_coeffs - 1;
    f64 *coeffs_data = malloc(num_coeffs * sizeof(f64));
    for (int i = 0; i < num_coeffs; i++) {
        coeffs_data[i] = atof(argv[argc - 1 - i]);
    }

    current_poly = (Slicef64){ .data = coeffs_data, .len = num_coeffs };
    print_polynomial(current_poly);

    char input[256];
    while (1) {
        printf("\n========================================\n");
        printf("1. Newton (Complex) | 2. Secant (Real) | 3. Halley (Real) | 4. Bairstow (Complex) | q. Quit\n");
        printf("Choice: ");
        if (!fgets(input, sizeof(input), stdin) || input[0] == 'q') break;
        int choice = atoi(input);

        if (choice < NEWTON_RAPHOSN || choice > BAIRSTOW) continue;

        if (choice == NEWTON_RAPHOSN || choice == BAIRSTOW) {
            f64 re, im;
            printf("Initial complex guess (re im): ");
            fgets(input, sizeof(input), stdin);
            if (sscanf(input, "%lf %lf", &re, &im) < 2) im = 0;
            c64 z0 = re + im * I;

            if (choice == NEWTON_RAPHOSN) {
                NumericResultc64 res = newton_raphson_c64(z0, .f = poly_wrapper_c64, .polynomial = current_poly);
                if (res.code == NumericResultCode_.Converges) {
                    printf(">> Newton Found: " complex_fmt("%.8f") " (%lu iters)\n", complex_splat(res.value), res.iterations);
                } else {
                    printf(">> Newton failed to converge.\n");
                }
            } else if (choice == BAIRSTOW) {
                NumericResultsc64 roots = { .len = degree, .data = malloc(degree * sizeof(NumericResultc64)) };
                (void)bairstow_f64(current_poly, z0, roots);
                if (roots.code == NumericResultCode_.Converges) {
                    printf("\n>> Bairstow found %d roots:\n", degree);
                    for (int i = 0; i < roots.len; i++) 
                        printf("   [%d]: " complex_fmt("%.8f") "\n", i+1, complex_splat(roots.data[i].value));
                } else {
                    printf(">> Bairstow failed.\n");
                }
                free(roots.data);
            }
        } 
        // REAL-ONLY METHODS (Secant and Halley)
        else {
            f64 x0, x1;
            printf("Initial real guess: ");
            fgets(input, sizeof(input), stdin);
            x0 = atof(input);

            NumericResultf64 res = {0};

            if (choice == SECANT) {
                printf("Second real guess: ");
                fgets(input, sizeof(input), stdin);
                x1 = atof(input);
                res = secant_f64(poly_wrapper_f64, x0, x1);
            } else if (choice == HALLEY) {
                res = halley_f64(poly_wrapper_f64, x0);
            }

            if (res.code == NumericResultCode_.Converges) {
                printf(">> SUCCESS: Found real root: %.8f\n", res.value);
                printf(">> Iterations: %lu\n", res.iterations);
            } else {
                printf(">> ERROR: Failed to converge.\n");
            }
        }
    }

    free(coeffs_data);
    return 0;
}
