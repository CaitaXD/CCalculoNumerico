#ifdef BASH
#!/usr/bin/bash
clang -Droot_finding_main=main -x c root_finding.h -lm -std=c2x -o root_finding && ./root_finding
rm root_finding
 exit 0
#endif

#ifndef ROOT_FINDING_H_
#define ROOT_FINDING_H_

#include <iso646.h>
#include <math.h>
#include <stdint.h>
#include <float.h>
#include <assert.h>
#include <string.h>
#include <alloca.h>
#include "vectors.h"

#define numeric_results_c64_new(N) ((NumericResultsc64) { .len = (N), .data = (NumericResultc64[N]){}})

f64 abs_error_f64(f64 real, f64 measured) {
    return fabs(real - measured);
}

f64 rel_error_f64(f64 real, f64 measured) {
    return abs_error_f64(real, measured)/measured;
}

c64 abs_error_c64(c64 base, c64 measured) {
    return cabs(base - measured);
}

c64 rel_error_c64(c64 base, c64 measured) {
    return abs_error_c64(base, measured)/measured;
}

#define complex_fmt(FMT) ""FMT" + "FMT"i"
#define complex_splat(Z) creal((Z)), cimag((Z))  

typedef u64 NumericResultCode;
constexpr struct {
    NumericResultCode Converges;
    NumericResultCode Diverges;
    NumericResultCode RangeError;
    NumericResultCode DivideByZero;
    NumericResultCode ArgumentError;
    NumericResultCode Count;
} NumericResultCode_ = { 
    .Converges              =  0,
    .Diverges               =  1,
    .RangeError             =  2,
    .DivideByZero           =  3,
    .ArgumentError          =  4,
    .Count                  = sizeof NumericResultCode_ / sizeof NumericResultCode_.Count,
};

const char *const NumericResultCodeString[] = {
    [NumericResultCode_.Converges]              = "Converges",
    [NumericResultCode_.Diverges]               = "Diverges",
    [NumericResultCode_.RangeError]             = "RangeError",
    [NumericResultCode_.DivideByZero]           = "DivideByZero",
    [NumericResultCode_.ArgumentError]          = "ArgumentError",
};

typedef struct numeric_result_f64 {
    NumericResultCode code;
    f64               value;
    u64               iterations;
} NumericResultf64;

typedef struct numeric_result_c64 {
    NumericResultCode code;
    c64               value;
    u64               iterations;
} NumericResultc64;

typedef struct numeric_results_c64 {
    NumericResultCode code;
    u64               iterations;
    SliceFields(NumericResultc64);
} NumericResultsc64;

#define print_numeric_result_f64(RESULT) do {                                                                                   \
    NumericResultf64 result = (RESULT);                                                                                         \
    printf("%s %s to %e in %lu iterations\n", #RESULT, NumericResultCodeString[result.code], result.value, result.iterations);  \
} while(0)

f64 sqrt_f64(f64 a) {
    f64 xk, xkp1;
    for(xk = a/2.0f; xkp1 = (xk + a/xk) / 2.0f,  fabs(xkp1 - xk) >= EPSILON_F64; xk = xkp1);
    return xkp1;
}

f64 exp_i64(i64 n) {
    f64 base = E;
    f64 result = 1.0;

    if (n < 0) {
        base = 1.0 / base;
        n = -n;
    }

    while (n > 0) {
        if (n & 1) {
            result *= base;
        }
        base *= base;
        n >>= 1;
    }

    return result;
}

f64 exp_f64(f64 x) {
    if (x < 0) return 1.0 / exp_f64(-x);
    
    f64 z = floor(x);
    f64 f = x - z;

    f64 ef = 1.0;
    for (int i = 16; i > 0; --i) {
        ef = 1.0 + (f / (f64)i) * ef;
    }

    return ef * exp_i64((i64)z); 
}

// Numeric Differentiation

typedef i32 Difference;
constexpr struct {
    Difference Forward, Backward, Central;
} Difference_ = { 
    .Forward  = 0,
    .Backward = 1,
    .Central  = 2,
};

typedef struct derivative_f64_opt {
    Difference difference;
    f64        step;
} Derivativef64Opt;

typedef struct derivative_c64_opt {
    Difference difference;
    c64        step;
} Derivativec64Opt;

#define DERIVATIVE_F64_DEFAULT        .difference=Difference_.Central, .step=SQRT_M_EPSILON_F64
#define SECOND_DERIVATIVE_F64_DEFAULT .difference=Difference_.Central, .step=CBRT_M_EPSILON_F64

#define DERIVATIVE_F64_OPT(...)        OPT(Derivativef64Opt, DERIVATIVE_F64_DEFAULT,          __VA_ARGS__)
#define SECOND_DERIVATIVE_F64_OPT(...) OPT(Derivativef64Opt, SECOND_DERIVATIVE_F64_DEFAULT,   __VA_ARGS__)

#define DERIVATIVE_C64_DEFAULT .difference=Difference_.Central, .step=SQRT_M_EPSILON_F64
#define DERIVATIVE_C64_OPT(...) OPT(Derivativec64Opt, DERIVATIVE_C64_DEFAULT, __VA_ARGS__)

NumericResultf64 derivative_f64_opt(func_f64_f64 *f, f64 x, Derivativef64Opt opt) {
    f64 h = opt.step;
    
    if (fabs(h) < EPSILON_F64) return (NumericResultf64) { 
        .code=NumericResultCode_.DivideByZero,  
        .value=NAN 
    };
    
    switch (opt.difference) {
    case Difference_.Forward: return (NumericResultf64) { 
        .code=NumericResultCode_.Converges,
        .value = (f(x + h) - f(x)) / h
    };
    case Difference_.Backward: return (NumericResultf64) { 
        .code=NumericResultCode_.Converges,
        .value = (f(x) - f(x - h))  / h
    };
    case Difference_.Central: return (NumericResultf64) { 
        .code=NumericResultCode_.Converges,       
        .value = (f(x + h) - f(x - h)) / (2*h) 
    };
    default: return (NumericResultf64) { 
        .code=NumericResultCode_.ArgumentError,   
        .value  = NAN 
    };
    }
}

#define derivative_f64(F, X, ...) derivative_f64_opt((F), (X), DERIVATIVE_F64_OPT(__VA_ARGS__))  

NumericResultf64 second_derivative_f64_opt(func_f64_f64 *f, f64 x, Derivativef64Opt opt) {
    f64 h = opt.step;
    
    if (fabs(h) < EPSILON_F64) return (NumericResultf64) { 
        .code=NumericResultCode_.DivideByZero, .value=NAN 
    };

    f64 value;

    switch (opt.difference) {
    case Difference_.Forward: 
        value = (f(x + 2.0*h) - 2.0*f(x + h) + f(x)) / (h * h);
        break;

    case Difference_.Backward: 
        value = (f(x) - 2.0*f(x - h) + f(x - 2.0*h)) / (h * h);
        break;

    case Difference_.Central: 
    default:
        value = (f(x + h) - 2.0*f(x) + f(x - h)) / (h * h);
        break;
    }

    return (NumericResultf64) {
        .code = NumericResultCode_.Converges,
        .value = value
    };
}

#define second_derivative_f64(F, X, ...) second_derivative_f64_opt((F), (X), SECOND_DERIVATIVE_F64_OPT(__VA_ARGS__))

NumericResultc64 derivative_c64_opt(func_c64_c64 *f, c64 z, Derivativec64Opt opt) {
    c64 h = opt.step;
    if (cabs(h) < EPSILON_F64) return (NumericResultc64){.code=NumericResultCode_.DivideByZero, .value=NAN};

    c64 val;
    switch (opt.difference) {
        case Difference_.Forward:  val = (f(z + h) - f(z)) / h; break;
        case Difference_.Backward: val = (f(z) - f(z - h)) / h; break;
        case Difference_.Central:  val = (f(z + h) - f(z - h)) / (2.0 * h); break;
        default: return (NumericResultc64){.code=NumericResultCode_.ArgumentError};
    }
    return (NumericResultc64){.code=NumericResultCode_.Converges, .value=val};
}

#define derivative_c64(F, Z, ...) derivative_c64_opt((F), (Z), DERIVATIVE_C64_OPT(__VA_ARGS__))

// =================== Plynomials ===================

typedef struct descartes_upper_bound {
    i32 positive, negative;
} DescartesUpperBound;
 
DescartesUpperBound descartes_upper_bounds_f64(Slicef64 coefficients) {                                                                
    DescartesUpperBound bounds = {};                                                                                                                       
    i32 degree                  = coefficients.len - 1,
        sign_changes            = 0,                                                                   
        pos                     = !!signbit(coefficients.data[0]),                                   
        neg                     = pos ^ (degree&1);                                                    
                                                                                                       
    for(u64 i = 1; i <= degree; ++i) {                                                                 
        f64 coefficient = coefficients.data[i];                                                     
        if (coefficient == 0) continue;                                                                
                                                                                                       
        i32  cur_pos = !!signbit(coefficient),                                                         
             cur_neg = cur_pos ^ ((degree - i) & 1);                                                   
                                                                                                       
        if (pos != cur_pos) {                                                                          
            pos = cur_pos;                                                                             
            bounds.positive += 1;                                                                       
        }                                                                                              
        if (neg != cur_neg) {                                                                          
            neg = cur_neg;                                                                             
            bounds.negative += 1;                                                                       
        }                                                                                              
    }                                                                                                  
    return bounds;                                                                                             
}
  
u64 du_gua_f64(Slicef64 coefficients) {                                                                               
    u64  degree                 =  coefficients.len - 1,                                  
         match                  =  0;                                                                  
    for (u64 i = 1; i < degree; ++i) {                                                                 
        f64 coeff = coefficients.data[i+0];                                                         
        if (coeff != 0) continue;                                                                      
                                                                                                       
        f64 prev  = coefficients.data[i-1],                                                         
            next  = coefficients.data[i+1];                                                         
                                                                                                       
        if (prev != 0 && next != 0 && signbit(prev) == signbit(next)) {                                
            match = i;                                                                                 
            break;                                                                                     
        }                                                                                              
    }                                                                                                  
    return match;                                                                                        
}

/**
 * Returns the index of the first term where a gap indicates the existence of complex roots.
 * Returns 0 if no determinant gap is found.
 */
[[nodiscard]]
u64 gap_rule_f64(Slicef64 coefficients) {
    u64 degree = coefficients.len - 1;

    for (u64 i = 1; i < degree; ++i) {
        if (coefficients.data[i] == 0) {
            f64 prev = coefficients.data[i - 1];
            f64 next = coefficients.data[i + 1];

            if (prev != 0 && next != 0) {
                if (signbit(prev) == signbit(next)) {
                    return i;
                }
            }

            if (next == 0) {
                return i;
            }
        }
    }

    return 0;
}

[[nodiscard]]
f64 kojima_bound_f64(Slicef64 coefficients) {                          
    u64 degree = coefficients.len - 1;                       
    f64 m1 = 0.0, m2 = 0.0;                                 
                                                            
    for (u64 i = 0; i < degree; ++i) {                      
        f64 ratio = fabs(coefficients.data[i] / coefficients.data[degree]);         
        f64 val   = pow(ratio, 1.0 / (degree - i));         
                                                            
        if (val > m1) {                                     
            m2 = m1;                                        
            m1 = val;                                       
        } else if (val > m2) {                              
            m2 = val;                                       
        }                                                   
    }                                                       
    return m1 + m2;                                              
}

typedef complex float  c32;
typedef complex double c64;

typedef struct horner_derivative_f64 {
    f64 fx, dfx; 
} HornerDerivativef64;

typedef struct horner_derivative_c64 {
    c64 pz, dpz; 
} HornerDerivativec64;

HornerDerivativec64 horner_derivative_c64(Slicef64 poly, c64 z) {
    u64 degree = poly.len - 1;
    c64 p  = (c64)poly.data[degree];
    c64 dp = 0.0;

    for (i64 i = (i64)degree - 1; i >= 0; --i) {
        dp = dp * z + p;
        p  = p  * z + (c64)poly.data[i];
    }

    return (HornerDerivativec64) { .pz = p, .dpz = dp };
}

HornerDerivativef64 horner_derivative_f64(Slicef64 poly, f64 x) {
    u64 degree = poly.len - 1;
    f64 fx  = (c64)poly.data[degree];
    f64 dfx = 0.0;

    for (i64 i = (i64)degree - 1; i >= 0; --i) {
        dfx = dfx * x + fx;
        fx  = fx  * x + poly.data[i];
    }

    return (HornerDerivativef64) { .fx = fx, .dfx = dfx };
}

Slicef64 polynomial_deflate_f64(const Slicef64 poly, f64 r, Slicef64 q) {
    const u64 degree = poly.len - 1;

    q.data[degree - 1] = poly.data[degree];

    for (i64 i = (i64)degree - 1; i > 0; i--) {
        q.data[i - 1] = poly.data[i] + r * q.data[i];
    }

    return subslice(q, 0, degree);
}

// ================== Root finding ===================

// === Bracketing ===

NumericResultf64 bissect_f64_opt(func_f64_f64 *f, f64 min, f64 max, Iterativef64Opt opt) {    
    f64 fa = f(min), fb = f(max), range, midpoint = NAN;
    
    if (fabs(fa) < EPSILON_F64) return (NumericResultf64){ .code=NumericResultCode_.Converges, .value=min, .iterations=1 };
    if (fabs(fb) < EPSILON_F64) return (NumericResultf64){ .code=NumericResultCode_.Converges, .value=max, .iterations=1 };

    if (signbit(fa) == signbit(fb)) {
        return (NumericResultf64) { .code=NumericResultCode_.RangeError, .value=NAN };
    }
    
    i32 i = 0;
    for (; opt.maxiter--; ++i) {
        range    = max - min;
        midpoint = min + range/2.0;
        f64 fx       = f(midpoint);
        if (fabs(fx) < opt.epsilon) {
            return (NumericResultf64) { .code=NumericResultCode_.Converges, .value=midpoint,  .iterations=i };
        }
        else if (fabs(range) < opt.delta) {
            return (NumericResultf64) { .code=NumericResultCode_.Converges, .value=midpoint, .iterations=i };
        }
        else if (signbit(fa) == signbit(fx)) {
            min = midpoint;
            fa  = fx;
        }
        else {
            max = midpoint;
            fb  = fx;
        }
    }
    return (NumericResultf64) { .code=NumericResultCode_.Diverges, .value=midpoint, .iterations=i };
}

#define bissect_f64(F, MIN, MAX, ...) bissect_f64_opt((F), (MIN), (MAX), ITERATIVE_OPT(__VA_ARGS__))

NumericResultf64 false_position_f64_opt(func_f64_f64 *f, f64 min, f64 max, Iterativef64Opt opt) { 
    f64 fa = f(min), fb = f(max), c = NAN;
    
    if (fabs(fa) < opt.epsilon) return (NumericResultf64) { .code=NumericResultCode_.Converges, .value=min };
    if (fabs(fb) < opt.epsilon) return (NumericResultf64) { .code=NumericResultCode_.Converges, .value=max };

    if (signbit(fa) == signbit(fb)) {
        return (NumericResultf64) { .code=NumericResultCode_.RangeError, .value=NAN };
    }
    
    i32 i = 0;
    for (;opt.maxiter--; ++i) {
        f64 t = (max - min)/(fb-fa);
        c = min - fa * t;
        f64 fc = f(c);

        if (fabs(fc) < opt.epsilon) {
            return (NumericResultf64) { .code=NumericResultCode_.Converges, .value=c, .iterations=i };    
        }
        else if (signbit(fc) == signbit(fa)) {
            min = c;
            fa  = fc;
        }
        else {
            max = c;
            fb  = fc;
        }
    }
    return (NumericResultf64) { .code=NumericResultCode_.Diverges, .value=c, .iterations=i };
}

#define false_position_f64(F, A, B, ...) false_position_f64_opt((F), (A), (B), ITERATIVE_OPT(__VA_ARGS__))

NumericResultf64 brent_f64_opt(func_f64_f64 *f, f64 min, f64 max, Iterativef64Opt opt) {
    f64 lower = min, upper = max;
    f64 flower = f(lower), fupper = f(upper);

    if (signbit(flower) == signbit(fupper)) {
        return (NumericResultf64){.code = NumericResultCode_.RangeError, .value = NAN};
    }

    f64 contra  = lower, fcontra = flower; 
    f64 cur     = upper - lower;
    f64 prev    = cur;

    for (i32 i = 0; i < opt.maxiter; ++i) {
        if (fabs(fcontra) < fabs(fupper)) {
            lower   = upper;    upper   = contra;   contra  = lower;
            flower  = fupper;   fupper  = fcontra;  fcontra = flower;
        }

        f64 tolerance   = 2.0 * EPSILON_F64 * fabs(upper) + opt.delta;
        f64 mid         = 0.5 * (contra - upper);

        if (fabs(mid) <= tolerance || fabs(fupper) < opt.epsilon) {
            return (NumericResultf64){.code = NumericResultCode_.Converges, .value = upper, .iterations = i};
        }

        if (fabs(prev) >= tolerance && fabs(flower) > fabs(fupper)) {
            f64 num, dem;
            
            f64 t1 = fupper/flower;

            if (lower == contra) {
                // Linear Interpolation (Secant)
                num = 2.0 * mid * t1;
                dem = 1.0 - t1;
            } else {
                // Inverse Quadratic Interpolation (IQI)
                f64 t2 = fupper / fcontra;
                f64 t3 = flower / fcontra;

                num = t1         * (2.0 * mid * t2 * (t2 - t3) - (upper - lower) * (t3 - 1.0));
                dem = (t2 - 1.0) * (t3 - 1.0) * (t1 - 1.0);
            }

            if (num > 0) dem = -dem;
            else         num = -num;

            bool reliable = (2.0 * num < (3.0 * mid * dem - fabs(tolerance * dem))) && (num < fabs(0.5 * prev * dem));

            if (reliable) {
                prev = cur;
                cur  = num/dem;
            } else {
                // Bisection
                cur  = mid; 
                prev = cur;
            }
        } else {
            // Bisection
            cur  = mid;
            prev = cur;
        }

        lower = upper; 
        flower = fupper;
        
        if (fabs(cur) > tolerance) upper += cur;
        else                       upper += (mid > 0 ? tolerance : -tolerance);
        
        fupper = f(upper);

        if (signbit(fupper) == signbit(fcontra)) {
            contra  = lower; fcontra = flower;
            cur = prev = upper - lower;
        }
    }

    return (NumericResultf64){.code = NumericResultCode_.Diverges, .value = upper, .iterations = opt.maxiter};
}

#define brent_f64(F, A, B, ...) brent_f64_opt((F), (A), (B), ITERATIVE_OPT(__VA_ARGS__))

// === Open ===

NumericResultf64 secant_f64_opt(func_f64_f64 *f, f64 x0, f64 x1, Iterativef64Opt opt) {
    f64 fx0 = f(x0), fx1 = f(x1), x2 = NAN;
    i32 i = 0;
    for (; opt.maxiter--; ++i) {
        
        if (fabs(fx1 - fx0) < EPSILON_F64) {
            return (NumericResultf64) { .code=NumericResultCode_.DivideByZero, .value=x2, .iterations=i };
        }

        x2 = x1 - fx1 * (x1-x0)/(fx1 - fx0); 
        f64 fx2 = f(x2);
        if (fabs(fx2)   < opt.epsilon)  return (NumericResultf64) { .code=NumericResultCode_.Converges, .value=x2, .iterations=i };
        if (fabs(x2-x1) < opt.delta)    return (NumericResultf64) { .code=NumericResultCode_.Converges, .value=x2, .iterations=i };

        x0 = x1; fx0 = fx1;
        x1 = x2; fx1 = fx2;
    }
    return (NumericResultf64) { .code=NumericResultCode_.Diverges, .value=x2, .iterations=i };
}

#define secant_f64(F, X0, X1, ...) secant_f64_opt((F), (X0), (X1), ITERATIVE_OPT(__VA_ARGS__))

typedef struct newton_raphson_c64_opt {
    IterativeOptFields(f64);
    struct {
        func_c64_c64    *f;
        func_c64_c64    *df;
        Derivativec64Opt derivative;
    };
    Slicef64 polynomial;
} NewtonRaphsonc64Opt;

[[nodiscard]]
NumericResultc64 newton_raphson_c64_opt(c64 z0, NewtonRaphsonc64Opt opt) {
    NumericResultc64 result;
    c64 z = z0;

    if (opt.f != nullptr)           goto NUMERICAL;
    if (opt.polynomial.len > 0)     goto POLYNOMIAL;

    result.code       = NumericResultCode_.ArgumentError;
    result.value      = NAN;
    result.iterations = 0;
    return result;

    NUMERICAL:
    for (u64 i = 0; i < opt.maxiter; i++) {
        c64 fz, dfz;
        fz = opt.f(z);
        if (opt.df) {
            dfz = opt.df(z);
        } 
        else {
            NumericResultc64 d = derivative_c64_opt(opt.f, z, opt.derivative);
            if (d.code != NumericResultCode_.Converges) {
                result.code       = d.code;
                result.value      = z;
                result.iterations = i;
                return result;
            }
            dfz = d.value;
        }

        if (cabs(fz) < opt.epsilon) {
            result.code       = NumericResultCode_.Converges;
            result.value      = z;
            result.iterations = i;
            return result;
        }

        if (cabs(dfz) < EPSILON_F64) {
            result.code       = NumericResultCode_.DivideByZero;
            result.value      = z;
            result.iterations = i;
            return result;
        }

        c64 z_prev = z;
        z = z - (fz / dfz);

        if (cabs(z - z_prev) < opt.delta) {
            result.code       = NumericResultCode_.Converges;
            result.value      = z;
            result.iterations = i;
            return result;
        }
    } 

    result.code       = NumericResultCode_.Diverges;
    result.value      = z;
    result.iterations = opt.maxiter;
    return result;

    POLYNOMIAL:
    for (u64 i = 0; i < opt.maxiter; i++) {
        c64 fz, dfz;

        HornerDerivativec64 h = horner_derivative_c64(opt.polynomial, z);
        fz  = h.pz;
        dfz = h.dpz;
        
        if (cabs(fz) < opt.epsilon) {
            result.code       = NumericResultCode_.Converges;
            result.iterations = i;
            result.value      = z;
            return result; 
        }

        if (cabs(dfz) < EPSILON_F64) {
            result.code       = NumericResultCode_.DivideByZero;
            result.iterations = i;
            result.value      = z;
            return result; 
        }

        c64 z_prev = z;

        z = z - (fz / dfz);

        if (cabs(z - z_prev) < opt.delta) {
            result.code       = NumericResultCode_.Converges;
            result.iterations = i;
            result.value      = z;
            return result;
        }
    }

    result.code       = NumericResultCode_.Diverges;
    result.iterations = opt.maxiter;
    result.value      = z;
    return result;
}
    
#define newton_raphson_c64(Z0, ...) newton_raphson_c64_opt(                                                 \
    (Z0),                                                                                                 \
    OPT(NewtonRaphsonc64Opt, ITERATIVE_OPT_DEFAULTS, .derivative = DERIVATIVE_C64_OPT(), __VA_ARGS__)      \
)

typedef struct halley_f64_opt {
    IterativeOptFields(f64);
    func_f64_f64 *dx;  
    func_f64_f64 *dx2;
    Derivativef64Opt derivative;
    Derivativef64Opt second_derivative;
} Halleyf64Opt;

NumericResultf64 halley_f64_opt(func_f64_f64 *f, f64 x0, Halleyf64Opt opt) {
    f64 x = x0;
    i32 i = 0;
    for (; opt.maxiter--; i++) {
        f64 fx = f(x);
        if (fabs(fx) < opt.epsilon) {
            return (NumericResultf64) { .code=NumericResultCode_.Converges, .value=x, .iterations=i };
        }

        f64 dfx, ddfx;
        
        if (opt.dx) dfx = opt.dx(x);
        else {
            NumericResultf64 dfx_result = derivative_f64_opt(f, x, opt.derivative);
            if (dfx_result.code != NumericResultCode_.Converges) {
                return dfx_result;
            }
            dfx = dfx_result.value;
        }

        if (opt.dx2) ddfx = opt.dx2(x);
        else {  
            NumericResultf64 ddfx_result = second_derivative_f64_opt(f, x, opt.second_derivative);
            if (ddfx_result.code != NumericResultCode_.Converges) {
                return ddfx_result;
            }
            ddfx = ddfx_result.value;
        }

        if (fabs(dfx) < EPSILON_F64) {
            return (NumericResultf64) { .code=NumericResultCode_.DivideByZero, .value=x, .iterations=i };
        }

        f64 denominator = 2.0 * dfx * dfx - fx * ddfx;
        if (fabs(denominator) < EPSILON_F64) {
            return (NumericResultf64) { .code=NumericResultCode_.DivideByZero, .value=x, .iterations=i };
        }

        x0 = x;
        x = x - (2.0 * fx * dfx) / denominator;

        if (fabs(x - x0) < opt.delta) {
            return (NumericResultf64) { .code=NumericResultCode_.Converges, .value=x, .iterations=i };
        }
    }
    return (NumericResultf64) { .code=NumericResultCode_.Diverges, .value=x, .iterations=i };
}

#define halley_f64(F, X0, ...) halley_f64_opt((F), (X0), \
    OPT(Halleyf64Opt, ITERATIVE_OPT_DEFAULTS, .derivative=DERIVATIVE_F64_OPT(), .second_derivative=SECOND_DERIVATIVE_F64_OPT(), __VA_ARGS__) \
)

NumericResultf64 muller_f64_opt(func_f64_f64 *f, f64 x0, f64 x1, f64 x2, Iterativef64Opt opt) {
    f64 fx0 = f(x0), fx1 = f(x1), fx2 = f(x2);
    f64 x3 = NAN;
    i32 i = 0;

    for (; opt.maxiter--; ++i) {
        f64 h1 = x1 - x0;
        f64 h2 = x2 - x1;
        
        if (fabs(h1) < EPSILON_F64 || fabs(h2) < EPSILON_F64) {
            return (NumericResultf64) { .code=NumericResultCode_.ArgumentError, .value=x2, .iterations=i };
        }

        f64 d1 = (fx1 - fx0) / h1;
        f64 d2 = (fx2 - fx1) / h2;
        
        f64 a = (d2 - d1) / (h2 + h1);
        f64 b = a * h2 + d2;
        f64 c = fx2;

        f64 discriminant = b * b - 4.0 * a * c;
        
        f64 sqrt_d = 0;
        if (discriminant >= 0) {
            sqrt_d = sqrt(discriminant);
        } else {
            // Complex root
            return (NumericResultf64) { .code=NumericResultCode_.RangeError, .value=x2, .iterations=i };
        }

        f64 den = (fabs(b + sqrt_d) > fabs(b - sqrt_d)) ? (b + sqrt_d) : (b - sqrt_d);

        if (fabs(den) < EPSILON_F64) {
             return (NumericResultf64) { .code=NumericResultCode_.DivideByZero, .value=x2, .iterations=i };
        }

        x3 = x2 - (2.0 * c) / den;
        f64 fx3 = f(x3);

        if (fabs(fx3) < opt.epsilon || fabs(x3 - x2) < opt.delta) {
            return (NumericResultf64) { .code=NumericResultCode_.Converges, .value=x3, .iterations=i };
        }

        x0 = x1; fx0 = fx1;
        x1 = x2; fx1 = fx2;
        x2 = x3; fx2 = fx3;
    }

    return (NumericResultf64) { .code=NumericResultCode_.Diverges, .value=x3, .iterations=i };
}

#define muller_f64(F, X0, X1, X2, ...) muller_f64_opt((F), (X0), (X1), (X2), ITERATIVE_OPT(__VA_ARGS__))

typedef struct quadratic_result_64 {
    union { 
        vf64(4) v4f64; 
        c64 v2c64[2]; 
    };
} QuadraticResult64;

[[nodiscard]]
QuadraticResult64 solve_quadratic(f64 u, f64 v) {
    QuadraticResult64 result = {};
    f64 discriminant = u*u - 4.0*v;
    if (discriminant >= 0) {
        f64 sqrtd    = sqrt(discriminant); 
        result.v4f64 = vec_new(f64, (-u+sqrtd)/2.0, 0, 
                                    (-u-sqrtd)/2.0, 0);
    }
    else {
        f64 sqrtd       = sqrt(-discriminant);
        c64 root        = CMPLX(-u/2.0, sqrtd/2.0);
        result.v2c64[0] = root;
        result.v2c64[1] = conj(root);
    }
    return result;
}

Slicef64 quadratic_polynomial_deflate_f64(const Slicef64 poly, f64 u, f64 v, Slicef64 q) {
    const u64 degree = poly.len - 1;
    
    q.data[degree]     = poly.data[degree];
    q.data[degree - 1] = poly.data[degree - 1] - u * q.data[degree];
    
    for (i64 i = (i64)degree - 2; i >= 0; i--)
        q.data[i] = poly.data[i] - u * q.data[i + 1] - v * q.data[i + 2];

    return subslice(q, 0, degree);
}

[[nodiscard]]
vf64(2) quadratic_coefficientsc64(c64 z) {
    return vec_new(f64, -2.0*creal(z), cabs(z));
}

[[nodiscard]]
NumericResultsc64 bairstow_f64_opt(const Slicef64 poly, c64 z0, NumericResultsc64 results, Iterativef64Opt opt) {
    vf64(2) uv = quadratic_coefficientsc64(z0);

    const u64 degree = poly.len - 1;
    if (degree < 1) {
        results.code = NumericResultCode_.ArgumentError;
        return results;
    }

    Slicef64 a = { .data = alloca(poly.len*sizeof(f64)), .len = poly.len };
    Slicef64 b = { .data = alloca(poly.len*sizeof(f64)), .len = poly.len };
    Slicef64 c = { .data = alloca(poly.len*sizeof(f64)), .len = poly.len };

    memcpy(a.data, poly.data, poly.len * sizeof(f64));

    u64 curr_deg = degree;
    u64 root_index = 0;
    u64 total_iters = 1;
    while (curr_deg > 2 && root_index < results.len) {
        u64 iter = 1;
        bool converged = false;
        for (; iter <= (u64)opt.maxiter; iter++) {
            total_iters++;
            
            quadratic_polynomial_deflate_f64(a, uv[0], uv[1], b);
            quadratic_polynomial_deflate_f64(b, uv[0], uv[1], c);
            
            f64 det = c.data[2] * c.data[2] - c.data[1] * c.data[3]; 
            if (fabs(det) < EPSILON_F64) {
                uv[0] += 0.1; uv[1] += 0.1;
                continue;
            }

            f64 du = (b.data[1] * c.data[2] - b.data[0] * c.data[3]) / det;
            f64 dv = (b.data[0] * c.data[2] - b.data[1] * c.data[1]) / det;
          
            uv[0] += du;
            uv[1] += dv;

            if (fabs(du) < opt.delta && fabs(dv) < opt.delta) {
                converged = true;
                break;
            }
        }

        if (!converged) {
            results.code        = NumericResultCode_.Diverges;
            results.iterations  = total_iters;
            return results;
        }

        QuadraticResult64 qr = solve_quadratic(uv[0], uv[1]);

        results.data[root_index]  .value      = qr.v2c64[0];
        results.data[root_index++].iterations = iter;
        if (root_index < results.len) {
            results.data[root_index].value        = qr.v2c64[1];
            results.data[root_index++].iterations = 0;
        }

        curr_deg -= 2;
        for (u64 i = 0; i <= curr_deg; i++) {
            a.data[i] = b.data[i + 2];
        }
        a.len = curr_deg + 1;
        b.len = a.len;
        c.len = a.len;
    }

    if (curr_deg == 2 && root_index < results.len) {
        QuadraticResult64 qr = solve_quadratic(a.data[1]/a.data[2], a.data[0]/a.data[2]);
        results.data[root_index++].value = qr.v2c64[0];
        if (root_index < results.len) {
            results.data[root_index].value        = qr.v2c64[1];
            results.data[root_index++].iterations = 0;
        }
    } else if (curr_deg == 1 && root_index < results.len) {
        results.data[root_index].value        = CMPLX(-a.data[0] / a.data[1], 0.0);
        results.data[root_index++].iterations = 1;
    }

    results.code       = NumericResultCode_.Converges;
    results.iterations = total_iters;
    return results;
}

#define bairstow_f64(POLY, Z0, ROOTS, ...) \
    bairstow_f64_opt((POLY), (Z0), (ROOTS), ITERATIVE_OPT(__VA_ARGS__))

#endif // ROOT_FINDING_H_

#if defined(root_finding_main) || defined(CLANGD)
#include <stdio.h>

// Funções de teste
f64 poly_test(f64 x)    { return x * x - 2.0; }
f64 cubic_test(f64 x)   { return x * x * x - x - 2.0; }
c64 complex_poly(c64 z) { return z * z + 1.0; }

int root_finding_main(void) {
    printf("--- Iniciando Testes de Root Finding ---\n\n");

    printf("[Bisseção]\n");
    NumericResultf64 res_bissect = bissect_f64(poly_test, 0.0, 2.0);
    print_numeric_result_f64(res_bissect);
    assert(res_bissect.code == NumericResultCode_.Converges);
    assert(fabs(res_bissect.value - sqrt(2.0)) < 1e-6);

    printf("\n[Brent]\n");
    NumericResultf64 res_brent = brent_f64(cubic_test, 1.0, 2.0);
    print_numeric_result_f64(res_brent);
    assert(res_brent.code == NumericResultCode_.Converges);

    printf("\n[Newton-Raphson Complexo]\n");
    f64 p_coeffs[] = {-1.0, 0.0, 1.0};
    Slicef64 p_slice = { .data = p_coeffs, .len = 3 };
    
    NumericResultc64 res_nr = newton_raphson_c64(CMPLX(0.5, 0.5), .polynomial = p_slice);
    printf("NR Convergiu para: "complex_fmt("%f")" em %lu iterações\n", 
            complex_splat(res_nr.value), res_nr.iterations);
    assert(res_nr.code == NumericResultCode_.Converges);

    printf("\n[Diferenciação Numérica]\n");
    NumericResultf64 deriv = derivative_f64(poly_test, 2.0);
    printf("Derivada de x^2 em x=2: %f (Erro: %e)\n", deriv.value, abs_error_f64(4.0, deriv.value));
    assert(fabs(deriv.value - 4.0) < 1e-7);

    printf("\n[Bairstow - Todas as raízes]\n");
    f64 p4_coeffs[] = {-1.0, 0.0, 0.0, 0.0, 1.0};
    Slicef64 p4_slice = { .data = p4_coeffs, .len = 5 };
    NumericResultsc64 roots = numeric_results_c64_new(4);
    
    NumericResultsc64 res_bairstow = bairstow_f64(p4_slice, CMPLX(0.1, 0.1), roots);
    
    if (res_bairstow.code == NumericResultCode_.Converges) {
        for(u64 i = 0; i < roots.len; i++) {
            printf("Raiz [%lu]: "complex_fmt("%f")"\n", i, complex_splat(roots.data[i].value));
        }
    } else {
        printf("Bairstow falhou em convergir.\n");
    }

    printf("\n[Descartes Upper Bound]\n");
    f64 d_coeffs[] = {1.0, -2.0, 1.0};
    DescartesUpperBound db = descartes_upper_bounds_f64((Slicef64){.data=d_coeffs, .len=3});
    printf("Possíveis raízes positivas: %d, negativas: %d\n", db.positive, db.negative);

    printf("\n--- ✅ Todos os testes passaram com sucesso! ---\n");
    return 0;
}

#endif
