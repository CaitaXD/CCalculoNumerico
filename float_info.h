#ifdef BASH
#!/usr/bin/bash
clang -xc float_info.h -Dfloat_info_main=main -lm -std=c2x -o float_info && ./float_info
rm float_info
exit 0
#endif

#ifndef FLOAT_INFO_H_
#define FLOAT_INFO_H_

#include <math.h>
#include <stdio.h>
#include "primitives.h"

typedef u8 SignKind;
constexpr struct {
    SignKind TwosComplement;
    SignKind SignMagnitude;
} SignKind_ = {
    .TwosComplement = 0,
    .SignMagnitude  = 1,
};

typedef struct floating_point_type {
    u64 base, /* number base */ mantissa, exponent /* in bytes */;
    SignKind signm, signe; bool normalized;
} FloatingPointType;

void print_float_info(FloatingPointType f) {
    u64 p = f.normalized ? (f.mantissa + 1) : f.mantissa;

    const char* m_sign_str = (f.signm == SignKind_.SignMagnitude) ? "Sign-Magnitude" : "Two's Complement";
    const char* e_sign_str = (f.signe == SignKind_.SignMagnitude) ? "Sign-Magnitude" : "Two's Complement";

    printf("--- F(%lu, %lu, %lu) ---\n", f.base, f.mantissa, f.exponent);
    printf("Base     = %lu\n", f.base);
    printf("Mantissa = %lu bits (%s, %s)\n", 
            f.mantissa, m_sign_str, f.normalized ? "Normalized" : "Explicit");
    printf("Exponent = %lu bits (%s)\n", f.exponent, e_sign_str);
    printf("Precision (p) = %lu\n", p);
    printf("------------------------\n");

    f64 epsilon = pow((f64)f.base, 1.0 - (f64)p);
    
    i64 max_e, min_e;
    if (f.signe == SignKind_.SignMagnitude) {
        max_e =  (i64)pow(2, f.exponent - 1) - 1;
        min_e = -max_e                          ;
    } else {
        max_e =  (i64)pow(2, f.exponent - 1) - 1;
        min_e = -(i64)pow(2, f.exponent - 1)    ;
    }

    f64 min_m = 1.0   / ((f64)f.base)               ;
    f64 max_m = 1.0   - pow((f64)f.base, -(f64)p)   ;
    f64 minr  = min_m * pow((f64)f.base, (f64)min_e);
    f64 maxr  = max_m * pow((f64)f.base, (f64)max_e);
    
    printf("Machine Epsilon: %+.5e\n", epsilon)      ;
    printf("MAXE: %+ld | MINE: %+ld\n", max_e, min_e);
    printf("MINR: %+.5e\nMAXR: %+.5e\n", minr, maxr) ;
}

#endif // NUMBER_H_

#if defined(float_info_main) || defined(CLANGD)

#include <stdio.h>

int float_info_main(void) {
    FloatingPointType f;
    int choice;

    printf("--- Floating Point System Explorer ---\n");
    
    printf("Enter Base: ");
    scanf("%lu", &f.base);

    printf("Enter Mantissa Bits: ");
    scanf("%lu", &f.mantissa);

    printf("Enter Exponent Bits: ");
    scanf("%lu", &f.exponent);

    printf("Is the system normalized (implicit bit)? (0: No, 1: Yes): ");
    scanf("%d", &choice);
    f.normalized = (choice == 1);

    printf("Mantissa Sign (0: Two's Comp, 1: Sign-Mag): ");
    scanf("%d", &choice);
    f.signm = (choice == 1) ? SignKind_.SignMagnitude : SignKind_.TwosComplement;

    printf("Exponent Sign (0: Two's Comp, 1: Sign-Mag): ");
    scanf("%d", &choice);
    f.signe = (choice == 1) ? SignKind_.SignMagnitude : SignKind_.TwosComplement;

    printf("\n");
    print_float_info(f);

    return 0;
}

#endif
