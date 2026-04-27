#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#ifdef BASH
#!/usr/bin/bash
clang -Dlinear_systems_main=main -x c -g -fsanitize=address linear_systems.h -lm -std=c2x -o linear_systems && ./linear_systems
rm linear_systems
exit 0
#endif

#include "core.h"
#include "vectors.h"

typedef u64 LinearAlgebraResultCode;
constexpr struct {
    LinearAlgebraResultCode Success;
    LinearAlgebraResultCode Singular;
    LinearAlgebraResultCode Inconsistent;
    LinearAlgebraResultCode IllConditioned;
    LinearAlgebraResultCode Overflow;
    LinearAlgebraResultCode ArgumentError;
    LinearAlgebraResultCode ZeroDiagonal;
    LinearAlgebraResultCode Diverges;
    LinearAlgebraResultCode Count;
} LinearResultCode_ = {
    .Success        = 0,
    .Singular       = 1,
    .Inconsistent   = 2,
    .IllConditioned = 3,
    .Overflow       = 4,
    .ArgumentError  = 5,
    .ZeroDiagonal   = 6,
    .Diverges       = 7,
    .Count          = 8,
};

const char *const LinearResultCodeString[] = {
    [LinearResultCode_.Success]        = "Success",
    [LinearResultCode_.Singular]       = "Singular",
    [LinearResultCode_.Inconsistent]   = "Inconsistent",
    [LinearResultCode_.IllConditioned] = "IllConditioned",
    [LinearResultCode_.Overflow]       = "Overflow",
    [LinearResultCode_.ArgumentError]  = "ArgumentError",
    [LinearResultCode_.ZeroDiagonal]   = "ZeroDiagonal",
    [LinearResultCode_.Diverges]       = "Diverges",
};

typedef struct linear_algebra_result {
    LinearAlgebraResultCode code;
    u64 pivots, iterations;
} LinearAlgebraResult;

[[nodiscard]]
LinearAlgebraResult ref_mf64(Matrixf64 const A, f64 const *b, Matrixf64 U, f64 *y) {
    assert(A.rows == U.rows && A.cols == U.cols && "Matrix dimensions must match");
    
    const u64 m = A.rows;
    const u64 n = A.cols;
    
    memcpy(U.data, A.data, m * n * sizeof(f64));
    if (b && y) {
        memcpy(y, b, m * sizeof(f64));
    } 
    else if (b || y) {
        return (LinearAlgebraResult) { .code = LinearResultCode_.ArgumentError };
    }

    u64 pivot_row = 0;
    u64 pivot_col = 0;

    while (pivot_row < m && pivot_col < n) {
        u64 sel_row = pivot_row;
        f64 max_val = fabs(mat_at(U, pivot_row, pivot_col));

        for (u64 i = pivot_row + 1; i < m; i++) {
            f64 val = fabs(mat_at(U, i, pivot_col));
            if (val > max_val) {
                max_val = val;
                sel_row = i;
            }
        }

        if (max_val < EPSILON_F64) {
            pivot_col++;
            continue;
        }

        if (max_val < SQRT_M_EPSILON_F64) return (LinearAlgebraResult) { 
            .code = LinearResultCode_.IllConditioned, 
            .pivots = pivot_row 
        };

        if (sel_row != pivot_row) {
            for (u64 j = pivot_col; j < n; j++) {
                f64 temp = mat_at(U, pivot_row, j);
                mat_at(U, pivot_row, j) = mat_at(U, sel_row, j);
                mat_at(U, sel_row, j) = temp;
            }
            if (y) {
                f64 temp = y[pivot_row];
                y[pivot_row] = y[sel_row];
                y[sel_row] = temp;
            }
        }

        for (u64 i = pivot_row + 1; i < m; i++) {
            f64 multiplier = mat_at(U, i, pivot_col) / mat_at(U, pivot_row, pivot_col);
            
            mat_at(U, i, pivot_col) = 0.0; 
            
            for (u64 j = pivot_col + 1; j < n; j++) {
                mat_at(U, i, j) -= multiplier * mat_at(U, pivot_row, j);
            }
            
            if (y) {
                y[i] -= multiplier * y[pivot_row];
            }
        }

        pivot_row++;
        pivot_col++;
    }
    
    if (y) for (u64 i = pivot_row; i < m; i++) if (fabs(y[i]) > EPSILON_F64) return (LinearAlgebraResult) {
        .code = LinearResultCode_.Inconsistent,
        .pivots = pivot_row
    };

    return (LinearAlgebraResult) {
        .code = LinearResultCode_.Success,
        .pivots = pivot_row
    };
}

void backsub_mf64(Matrixf64 const U, u64 pivots, f64 *x) {
    for (u64 k = pivots; k < U.cols; k++) {
        x[k] = 0.0;
    }
    for (i64 i = (i64)pivots - 1; i >= 0; i--) {
        f64 sum = 0.0;
        
        for (u64 j = (u64)i + 1; j < U.cols; j++) {
            sum += mat_at(U, (u64)i, j) * x[j];
        }
        if(fabs(mat_at(U, i, i)) < EPSILON_F64) {
            x[i] = 0.0;
            continue;
        }
        x[i] = (x[i] - sum) / mat_at(U, (u64)i, (u64)i);
    }
}

[[nodiscard]]
LinearAlgebraResult lu_factorize_mf64(Matrixf64 const A, Matrixf64 LU, u64 *p) {
    assert(A.rows == A.cols && "Not a square matrix");
    const u64 n = A.rows;
    memcpy(LU.data, A.data, n * n * sizeof(f64));
    for (u64 i = 0; i < n; i++) p[i] = i;

    for (u64 i = 0; i < n; i++) {
        f64 max_val = 0.0;
        u64 pivot_row = i;

        for (u64 k = i; k < n; k++) {
            f64 abs_val = fabs(mat_at(LU, k, i)); 
            if (abs_val > max_val) {
                max_val = abs_val;
                pivot_row = k;
            }
        }

        if (max_val < EPSILON_F64) {
            return (LinearAlgebraResult) { .code=LinearResultCode_.Singular, .pivots=i};
        }

        if (max_val < SQRT_M_EPSILON_F64) {
            return (LinearAlgebraResult) { .code=LinearResultCode_.IllConditioned, .pivots=i };
        }

        if (pivot_row != i) {
            for (u64 k = 0; k < n; k++) {
                f64 temp = mat_at(LU, i, k);
                mat_at(LU, i, k)         = mat_at(LU, pivot_row, k);
                mat_at(LU, pivot_row, k) = temp;
            }
            u64 p_temp = p[i];
            p[i] = p[pivot_row];
            p[pivot_row] = p_temp;
        }

        for (u64 j = i + 1; j < n; j++) {
            mat_at(LU, j, i) /= mat_at(LU, i, i);
            for (u64 k = i + 1; k < n; k++) {
                mat_at(LU, j, k) -= mat_at(LU, j, i) * mat_at(LU, i, k);
            }
        }
    }
    return (LinearAlgebraResult){.code = LinearResultCode_.Success, .pivots = n};
}

void lu_solve_mf64(Matrixf64 const LU, u64 const *p, f64 const *b, f64 *x) {
    assert(LU.rows == LU.cols && "Not a square matrix");
    const u64 n = LU.rows;
    f64 y[n];
    
    // Ly = Pb
    for (u64 i = 0; i < n; i++) {
        f64 sum = 0.0;
        for (u64 j = 0; j < i; j++) {
            sum += mat_at(LU, i, j) * y[j];
        }
        y[i] = b[p[i]] - sum;
    }

    // Ux = y
    for (i64 i = n - 1; i >= 0; i--) {
        f64 sum = 0.0;
        for (u64 j = (u64)i + 1; j < n; j++) {
            sum += mat_at(LU, (u64)i, j) * x[j];
        }
        x[i] = (y[i] - sum) / mat_at(LU, (u64)i, i);
    }
}

void lu_solveT_mf64(Matrixf64 const LU, u64 const *p, f64 const *b, f64 *x) {
    const u64 n = LU.rows;
    f64 y[n];

    // U^T * y = b
    for (u64 i = 0; i < n; i++) {
        f64 sum = 0.0;
        for (u64 j = 0; j < i; j++) {
            sum += mat_at(LU, j, i) * y[j];
        }
        y[i] = (b[i] - sum) / mat_at(LU, i, i);
    }

    // L^T * z = y
    f64 z[n];
    for (i64 i = (i64)n - 1; i >= 0; i--) {
        f64 sum = 0.0;
        for (u64 j = (u64)i + 1; j < n; j++) {
            sum += mat_at(LU, j, (u64)i) * z[j];
        }
        z[i] = y[i] - sum; 
    }

    // 3. x = P^T * z
    for (u64 i = 0; i < n; i++) {
        x[p[i]] = z[i];
    }
}

f64 inv_norm_one_lower_bound_mf64_opt(Matrixf64 LU, u64 const *p, MaxIterOpt opt) {
    const u64 n = LU.rows;
    f64 x[n], y[n], z[n], s[n];
    u64 j = 0, j_prev = 0;

    for (u64 i = 0; i < n; i++) x[i] = 1.0 / (f64)n;

    f64 est = 0.0, est_old = 0.0;

    for (int iter = 0; iter < opt.maxiter; iter++) {
        lu_solve_mf64(LU, p, x, y);
        
        est = 0.0;
        for (u64 i = 0; i < n; i++) est += fabs(y[i]);
        
        if (iter > 0 && est <= est_old) break;
        est_old = est;

        for (u64 i = 0; i < n; i++) s[i] = (y[i] >= 0) ? 1.0 : -1.0;

        lu_solveT_mf64(LU, p, s, z);

        j_prev = j;
        j = 0;
        f64 max_z = fabs(z[0]);
        for (u64 i = 1; i < n; i++) {
            if (fabs(z[i]) > max_z) {
                max_z = fabs(z[i]);
                j = i;
            }
        }

        if (iter > 0 && j == j_prev) break;

        memset(x, 0, n * sizeof(f64));
        x[j] = 1.0;
    }
    return est;
}

#define inv_norm_one_lower_bound_mf64(LU, P, ...) \
    inv_norm_one_lower_bound_mf64_opt((LU), (P), OPT(MaxIterOpt, .maxiter=5, __VA_ARGS__))

f64 cond_one_lower_bound_mf64_opt(Matrixf64 m, MaxIterOpt opt) {
    const u64 n = m.rows;
    f64 norm_A = norm_one_mf64(m);
    
    Matrixf64 LU = mat_alloca(f64, n, n);
    u64 p[n];
    
    LinearAlgebraResult res = lu_factorize_mf64(m, LU, p);
    if (res.code != LinearResultCode_.Success) {
        return INFINITY; 
    }

    return norm_A * inv_norm_one_lower_bound_mf64_opt(LU, p, opt);
}

#define cond_one_lower_bound_mf64(M, ...) cond_one_lower_bound_mf64_opt((M), OPT(MaxIterOpt, .maxiter=5, __VA_ARGS__))

LinearAlgebraResult solve_jacobi_mf64_opt(Matrixf64 A, f64 const *b, f64 *x, Iterativef64Opt opt) {
    const u64 n = A.rows;
    f64 x_new[n];

    for (u32 iter = 0; iter < opt.maxiter; iter++) {
        for (u64 i = 0; i < n; i++) {
            f64 sum = 0.0;
            for (u64 j = 0; j < n; j++) {
                if (i != j) {
                    sum += mat_at(A, i, j) * x[j];
                }
            }
            
            if (fabs(mat_at(A, i, i)) < EPSILON_F64) 
                return (LinearAlgebraResult) { .code=LinearResultCode_.ZeroDiagonal, .iterations=iter };

            x_new[i] = (b[i] - sum) / mat_at(A, i, i);
        }

        f64 diff = 0.0;
        for (u64 i = 0; i < n; i++) {
            f64 diff_ = x_new[i] - x[i];
            diff += diff_*diff_;
            x[i] = x_new[i];
        }
 
        if (sqrt(diff) < opt.epsilon) {
            return (LinearAlgebraResult) { .code=LinearResultCode_.Success, .iterations=iter };
        }
    }

    return (LinearAlgebraResult) {.code=LinearResultCode_.Diverges, .iterations=opt.maxiter };
}

#define solve_jacobi_mf64(A, B, X, ...) solve_jacobi_mf64_opt((A), (B), (X), ITERATIVE_OPT(__VA_ARGS__))

LinearAlgebraResult solve_gauss_seidel_mf64_opt(Matrixf64 A, f64 const *b, f64 *x, Iterativef64Opt opt) {
    const u64 n = A.rows;

    for (u32 iter = 0; iter < opt.maxiter; iter++) {
        f64 max_diff = 0.0;

        for (u64 i = 0; i < n; i++) {
            f64 old_xi = x[i];
            f64 sum = 0.0;

            for (u64 j = 0; j < n; j++) {
                if (i != j) {
                    sum += mat_at(A, i, j) * x[j];
                }
            }

            if (fabs(mat_at(A, i, i)) < EPSILON_F64) 
                return (LinearAlgebraResult) { .code = LinearResultCode_.ZeroDiagonal, .iterations=iter };

            x[i] = (b[i] - sum) / mat_at(A, i, i);
            
            f64 diff = fabs(x[i] - old_xi);
            if (diff > max_diff) max_diff = diff;
        }

        if (max_diff < opt.epsilon) {
            return (LinearAlgebraResult) { .code=LinearResultCode_.Success, .iterations=iter };
        }
    }
    return (LinearAlgebraResult) { .code=LinearResultCode_.Diverges, .iterations=opt.maxiter };
}

#define solve_gauss_seidel_mf64(A, B, X, ...) \
    solve_gauss_seidel_mf64_opt((A), (B), (X), ITERATIVE_OPT(__VA_ARGS__))

LinearAlgebraResult solve_sor_mf64_opt(Matrixf64 A, f64 const *b, f64 *x, f64 omega, Iterativef64Opt opt) {
    const u64 n = A.rows;
    if (omega <= 0.0 || omega >= 2.0) return (LinearAlgebraResult){.code = LinearResultCode_.ArgumentError};

    for (u32 iter = 0; iter < opt.maxiter; iter++) {
        f64 max_diff = 0.0;

        for (u64 i = 0; i < n; i++) {
            f64 old_xi = x[i];
            f64 sum = 0.0;

            for (u64 j = 0; j < n; j++) {
                if (i != j) sum += mat_at(A, i, j) * x[j];
            }

            f64 diag = mat_at(A, i, i);
            if (fabs(diag) < EPSILON_F64) 
                return (LinearAlgebraResult) { .code = LinearResultCode_.ZeroDiagonal, .iterations=iter };

            x[i] = (1.0 - omega) * old_xi + (omega / diag) * (b[i] - sum);
            
            f64 diff = fabs(x[i] - old_xi);
            if (diff > max_diff) max_diff = diff;
        }

        if (max_diff < opt.epsilon) {
            return (LinearAlgebraResult) { .code=LinearResultCode_.Success, .iterations=iter };
        }
        
        if (isnan(max_diff) || isinf(max_diff)) return (LinearAlgebraResult) { .code=LinearResultCode_.Diverges, .iterations=iter };
    }
    return (LinearAlgebraResult) { .code=LinearResultCode_.Diverges, .iterations=opt.maxiter };
}

#define solve_sor_mf64(A, B, X, ...) \
    solve_sor_mf64_opt((A), (B), (X), ITERATIVE_OPT(__VA_ARGS__))


#if defined(linear_systems_main) || defined(CLANGD)
#include <stdio.h>

void test_row_echelon(void) {
    printf("\n=== Testing Row Echelon Form ===");
    f64 b[] = {6.0, 3.0, 5.0};
    f64 x[3] = {0};
    Matrixf64 A = mat_new(f64, 3, 3, 
        { 4.0,  1.0,  1.0 },
        { 1.0,  3.0, -1.0 },
        { 1.0, -1.0,  5.0 }
    );
    Matrixf64 REF = mat_alloca(f64, 3, 3);
    
    LinearAlgebraResult res = ref_mf64(A, b, REF, x);
    
    print_matrix_mf64raw(REF, "Matrix in REF");
    
    backsub_mf64(REF, res.pivots, x);
    printf("x = [");
    for (u64 i = 0; i < 3; ++i) printf(" %f", x[i]);
    printf("]\n");
    
    printf("Detected Rank: %lu\n", res.pivots);
}

void test_lu_and_condition(void) {
    printf("\n=== Testing LU Solver & Condition Estimation ===");
    
    Matrixf64 A = mat_new(f64, 3, 3, 
        { 4.0,  1.0,  1.0 },
        { 1.0,  3.0, -1.0 },
        { 1.0, -1.0,  5.0 }
    );
    print_matrix_mf64(A);

    f64 b[] = {6.0, 3.0, 5.0};
    f64 x[3] = {0};
    Matrixf64 LU = mat_alloca(f64, 3, 3);
    u64 p[3];

    LinearAlgebraResult res = lu_factorize_mf64(A, LU, p);
    if (res.code == LinearResultCode_.Success) {
        print_matrix_mf64raw(LU, "LU Decomposition (Packed)");
        
        lu_solve_mf64(LU, p, b, x);
        
        Matrixf64 sol = { .data = x, .rows = 3, .cols = 1 };
        print_matrix_mf64raw(sol, "Solution Vector x");

        f64 kappa = cond_one_lower_bound_mf64(A);
        printf("Condition Number (κ₁): %f\n", kappa);
        
        assert(fabs(x[0] - 1.0) < 1e-9);
    }
}

void test_inconsistent_and_singular(void) {
    printf("\n=== Testing Inconsistency & Rank ===");
    
    // 0x + 0y = 5 (Inconsistent)
    Matrixf64 A = mat_new(f64, 2, 2, {1, 2}, {2, 4});
    f64 b[] = {5, 11}; 
    f64 x[2] = {0};
    Matrixf64 REF = mat_alloca(f64, 2, 2);

    LinearAlgebraResult res = ref_mf64(A, b, REF, x);
    
    printf("\nResult Code: %s", LinearResultCodeString[res.code]);
    printf("\nDetected Rank: %lu", res.pivots);
    
    assert(res.code == LinearResultCode_.Inconsistent);
    assert(res.pivots == 1);
}

void test_jacobi_performance(void) {
    printf("\n=== Testing Jacobi: Convergence Limits ===");
    
    Matrixf64 A = mat_new(f64, 3, 3, 
        {10, 1, 1}, 
        {1, 10, 1}, 
        {1, 1, 10}
    );
    f64 b[] = {12, 12, 12};
    f64 x[3] = {0, 0, 0}; 

    LinearAlgebraResult res = solve_jacobi_mf64(A, b, x, .maxiter = 10, .epsilon = 1e-10);
    
    print_matrix_mf64(A);
    printf("\nConvergence: %s after %lu iterations", LinearResultCodeString[res.code], res.iterations);
    
    if (res.code == LinearResultCode_.Success) {
        printf("\nx: [%f, %f, %f] (Expected near 1.0)", x[0], x[1], x[2]);
        assert(fabs(x[0] - 1.0) < 1e-8);
    }

    {
        Matrixf64 A = mat_new(f64, 3, 3, 
            {10.0, 2.0, 1.0}, 
            {1.0,  5.0, 1.0}, 
            {2.0,  3.0, 8.0}
        );

        f64 b[] = {17.0, 14.0, 32.0};
        f64 x[3] = {0.0, 0.0, 0.0}; // Initial guess

        Iterativef64Opt opt = { .maxiter = 100, .epsilon = 1e-7 };
        LinearAlgebraResult res = solve_jacobi_mf64_opt(A, b, x, opt);

        print_matrix_mf64(A);
        printf("\nConvergence: %s after %lu iterations", LinearResultCodeString[res.code], res.iterations);
        printf("\nResult: %s", LinearResultCodeString[res.code]);
        printf("\nIterations: %lu", res.iterations);
        printf("\nSolution: [%f, %f, %f]", x[0], x[1], x[2]);

        // Assertions
        assert(res.code == LinearResultCode_.Success);
        assert(res.iterations > 0);
        assert(fabs(x[0] - 1.0) < 1e-5);
        assert(fabs(x[1] - 2.0) < 1e-5);
        assert(fabs(x[2] - 3.0) < 1e-5);
    }
}

void test_transpose_solve_logic(void) {
    printf("\n=== Testing Transpose LU Solve ===");
    // If A = [1 2; 0 1], then A^T = [1 0; 2 1]
    // A^T * [1, 1] = [1, 3]
    Matrixf64 A = mat_new(f64, 2, 2, {1, 2}, {0, 1});
    f64 b[] = {1, 3};
    f64 x[2] = {0};
    
    Matrixf64 LU = mat_alloca(f64, 2, 2);
    u64 p[2];
    
    LinearAlgebraResult _ = lu_factorize_mf64(A, LU, p);
    lu_solveT_mf64(LU, p, b, x);
    
    printf("\nx1: [%f, %f] (Expected [1, 1])", x[0], x[1]);
    assert(fabs(x[0] - 1.0) < EPSILON_F64);
    assert(fabs(x[1] - 1.0) < EPSILON_F64);
    {
        Matrixf64 A = mat_new(f64, 2, 2, {4, 2}, {0, 1});
        f64 b[] = {1, 3};
        f64 x[2] = {0};
    
        Matrixf64 LU = mat_alloca(f64, 2, 2);
        u64 p[2];
    
        LinearAlgebraResult _ = lu_factorize_mf64(A, LU, p);
        lu_solveT_mf64(LU, p, b, x);
    
        printf("\nx2: [%f, %f] (Expected [.25, 2.5])", x[0], x[1]);
        assert(fabs(x[0] - 0.25) < EPSILON_F64);
        assert(fabs(x[1] - 2.5) < EPSILON_F64);
    }
}

void test_gauss_seidel(void) {
    printf("\n=== Testing Gauss-Seidel: Iterative Convergence ===");
    
    Matrixf64 A = mat_new(f64, 3, 3, 
        {10.0, 2.0, 1.0}, 
        {1.0,  5.0, 1.0}, 
        {2.0,  3.0, 8.0}
    );

    f64 b[] = {17.0, 14.0, 32.0};
    f64 x[3] = {0.0, 0.0, 0.0};

    Iterativef64Opt opt = { .maxiter = 100, .epsilon = 1e-9 };
    LinearAlgebraResult res = solve_gauss_seidel_mf64_opt(A, b, x, opt);

    printf("\nMatrix A (Strictly Diagonally Dominant):\n");
    print_matrix_mf64(A);
    
    printf("\nConvergence Result: %s", LinearResultCodeString[res.code]);
    printf("\nIterations taken: %lu", res.iterations);
    printf("\nFinal x: [%.10f, %.10f, %.10f]", x[0], x[1], x[2]);

    assert(res.code == LinearResultCode_.Success);
    assert(fabs(x[0] - 1.0) < 1e-7);
    assert(fabs(x[1] - 2.0) < 1e-7);
    assert(fabs(x[2] - 3.0) < 1e-7);   
}

void test_edge_cases(void) {
    printf("\n=== Testing Edge Cases ===");
    
    Matrixf64 S = mat_new(f64, 2, 2, {1, 2}, {2, 4});
    Matrixf64 LU_S = mat_alloca(f64, 2, 2);
    u64 p_s[2];
    
    LinearAlgebraResult res_s = lu_factorize_mf64(S, LU_S, p_s);
    printf("\nSingular Matrix Check: %s (Expected: Singular)\n", LinearResultCodeString[res_s.code]);
    assert(res_s.code == LinearResultCode_.Singular);

    Matrixf64 mI = mat_new(f64, 2, 2, {1, 0}, {0, 1});
    f64 kappa_i = cond_one_lower_bound_mf64(mI);
    printf("Identity Matrix κ₁: %f (Expected: 1.0)\n", kappa_i);
    assert(fabs(kappa_i - 1.0) < 1e-5);
}

int linear_systems_main(void) {
    test_row_echelon();
    test_lu_and_condition();
    test_edge_cases();
    test_inconsistent_and_singular();
    test_jacobi_performance();
    test_gauss_seidel();
    test_transpose_solve_logic();

    printf("\n✅ ALL LINEAR SYSTEM TESTS PASSED\n");
    return 0;
}
#endif
