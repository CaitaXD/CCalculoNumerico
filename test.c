#ifdef BASH
#!/usr/bin/bash
clang -Dtest_main=main -std=c2x test.c -ggdb -lm -mavx -fenable-matrix -fsanitize=address -o test && ./test 
exit 0
#endif

#include <complex.h>
#include <stdio.h>
#include <stdlib.h>

#include "numeric.c"

int compare_c64(const void *a, const void *b) {
    c64 ca = *(const c64 *)a;
    c64 cb = *(const c64 *)b;
    const f64 eps = 1e-9;
    if (creal(ca) < creal(cb) - eps) return -1;
    if (creal(ca) > creal(cb) + eps) return 1;
    if (cimag(ca) < cimag(cb) - eps) return -1;
    if (cimag(ca) > cimag(cb) + eps) return 1;
    return 0;
}

void sort_roots_c64(Slicec64 slice) {
    if (slice.len < 2) return;
    qsort(slice.data, slice.len, sizeof(c64), compare_c64);
}

#define MEASURE_ERROR_F64(BASELINE, RESULT) do {                                                        \
    f64 actual_             = (BASELINE);                                                               \
    NumericResultf64 result = (RESULT);                                                                 \
    printf("%s %s %lu iterations\n", #RESULT, NumericResultCodeString[result.code], result.iterations); \
    printf("result = %f (%e)\n", result.value, result.value);                                           \
    printf("rel error = %e\n", rel_error_f64(actual_, result.value));                                   \
    printf("abs error = %e\n", abs_error_f64(actual_, result.value));                                   \
    putchar('\n');                                                                                      \
} while(0) 

#define MEASURE_ERROR_C64(BASELINE, RESULT) do {                                                         \
    c64 actual_              = (BASELINE);                                                               \
    NumericResultc64 result  = (RESULT);                                                                 \
    printf("%s %s %lu iterations\n", #RESULT, NumericResultCodeString[result.code], result.iterations);  \
    printf("result = %f + %fi (%e + %ei)\n", creal(result.value), cimag(result.value), creal(result.value), cimag(result.value));\
    printf("rel error = "complex_fmt("%e")"\n", complex_splat(rel_error_c64(actual_, result.value)));    \
    printf("abs error = %e\n", creal(abs_error_c64(actual_, result.value)));                             \
    putchar('\n');                                                                                       \
} while(0) 

#define MEASURE_ERRORS_C64(BASELINE, RESULT) do {                           \
    Slicec64 actuals_orig = (BASELINE);                                     \
    NumericResultsc64 res_orig = (RESULT);                                  \
    u64 n = res_orig.len;                                                   \
                                                                            \
    c64 *act_tmp = alloca(sizeof(c64) * actuals_orig.len);                  \
    memcpy(act_tmp, actuals_orig.data, sizeof(c64) * actuals_orig.len);     \
    Slicec64 actuals = { .data = act_tmp, .len = actuals_orig.len };        \
    sort_roots_c64(actuals);                                                \
                                                                            \
    printf("%s (%s)\n", #RESULT, NumericResultCodeString[res_orig.code]);   \
    printf("Total Global Iterations: %lu\n\n", res_orig.iterations);        \
                                                                            \
    for (u64 i = 0; i < n; ++i) {                                           \
        c64 val = res_orig.data[i].value;                                   \
        u64 iters = res_orig.data[i].iterations;                            \
                                                                            \
        c64 closest_act = actuals.data[0];                                  \
        f64 min_dist = cabs(val - actuals.data[0]);                         \
        for(u64 j = 1; j < actuals.len; j++) {                              \
            f64 d = cabs(val - actuals.data[j]);                            \
            if(d < min_dist) { min_dist = d; closest_act = actuals.data[j]; }\
        }                                                                   \
                                                                            \
        printf("Root [%lu]: %f + %fi\n", i, creal(val), cimag(val));        \
        printf("  Local Iters: %lu\n", iters);                              \
        printf("  Abs Error:   %e\n\n", cabs(val - closest_act));           \
    }                                                                       \
} while(0)

#if defined(test_main) || defined(CLANGD)

#include <stdio.h>

f64 xxm4(f64 x) { return x*x - 4; }
f64 xxp1(f64 x) { return x*x + 1; }
f64 xxxxp8xxm4000(f64 x) { return x*x*x*x + 8*x*x - 4000; }
f64 xxxxxp2(f64 x) { return x*x*x*x*x + 2; }

int test_main(void) {
    printf("%s", "Hello, World!");
    return 0;
}

#endif
