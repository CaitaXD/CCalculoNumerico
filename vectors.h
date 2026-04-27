#ifdef BASH
#!/usr/bin/bash
clang -Dvectors_main=main -x c vectors.h -lm -std=c2x -o vectors && ./vectors
rm vectors
exit 0
#endif

#if !defined(__clang__)
#   error "Using clang Vector extensions"
#endif

#ifndef VECTORS_H_
#define VECTORS_H_

#include <math.h>
#include <stdio.h>
#include "core.h"
#include <assert.h>

#define elements(VEC) __builtin_vectorelements((VEC)) 

#define attribute_vector_type(N)    __attribute__ (( ext_vector_type((N)) ))
#define attribute_matrix_type(N, M) __attribute__ (( matrix_type((N), (M)) ))
   
#define vi8(N)  i8 attribute_vector_type((N))
#define vu8(N)  u8 attribute_vector_type((N))
      
#define vi16(N) i16 attribute_vector_type((N))
#define vu16(N) u16 attribute_vector_type((N))
      
#define vi32(N) i32 attribute_vector_type((N))
#define vu32(N) u32 attribute_vector_type((N))
      
#define vi64(N) i64 attribute_vector_type((N))
#define vu64(N) u64 attribute_vector_type((N))
      
#define vf32(N) f32 attribute_vector_type((N))
#define vf64(N) f64 attribute_vector_type((N))

#define vec(T, N)    TOKENPASTE(v, T)(N)

#define vec_new(T, ...) ((vec(T, COUNT_VARARGS(__VA_ARGS__))) { __VA_ARGS__ })

#define dot(U, V) ({                                                                    \
    auto dot_u_ = (U);                                                                  \
    auto dot_v_ = (V);                                                                  \
    assert(elements(dot_u_) == elements(dot_v_));                                       \
    typeof(dot_u_[0]) dot_acc_ = dot_u_[0] * dot_v_[0];                                 \
    for(u64 i_ = 1; i_ < elements(dot_u_); i_++) dot_acc_ += dot_u_[i_] * dot_v_[i_];   \
    dot_acc_;                                                                           \
})

#define norm_one_vf64(U) ({                                                             \
    auto norm_u_   = (U);                                                               \
    f64  norm_acc_ = 0.0;                                                               \
    for (u64 i = 0; i < elements(norm_u_); ++i) norm_acc_ += fabs(norm_u_[i]);          \
    norm_acc_;                                                                          \
})

#define norm_two_vf64(U) ({                                                             \
    auto norm_u_ = (U);                                                                 \
    sqrt(dot(norm_u_, norm_u_));                                                        \
})

#define norm_inf_vf64(U) ({                                                             \
    auto norm_u_   = (U);                                                               \
    f64  norm_acc_ = fabs(norm_u_[0]);                                                  \
    for (u64 i = 1; i < elements(norm_u_); ++i) norm_acc_ = fmax(norm_acc_, fabs(norm_u_[i]));  \
    norm_acc_;                                                                          \
})

#define abs_err_vf64(U, V) ({                                                           \
    auto abs_u_   = (U);                                                                \
    auto abs_v_   = (V);                                                                \
    norm_inf_vf64(abs_u_ - abs_v_);                                                     \
})

#define rel_err_vf64(U, V) ({                                                           \
    auto rel_u_   = (U);                                                                \
    auto rel_v_   = (V);                                                                \
    abs_err_vf64(rel_u_, rel_v_) / norm_inf_vf64(rel_u_);                               \
})

#define significant_figures_vf64(U, V) ({                                               \
    auto sf_u_ = (U);                                                                   \
    auto sf_v_ = (V);                                                                   \
    -log10(rel_err_vf64(sf_u_, sf_v_));                                                 \
})

typedef struct matrix_f64 {
    f64 *data;
    u64 rows, cols;
} Matrixf64;

#define mat_new(T, ROWS, COLS, ...)                                 \
    (Matrix ## T) {                                                 \
        .data=(void*)(T[(ROWS)][(COLS)]) { __VA_ARGS__ },           \
        .rows=(ROWS),                                               \
        .cols=(COLS)                                                \
    }

#include <alloca.h>
#define mat_alloca(T, ROWS, COLS)                                   \
    (Matrix ## T) {                                                 \
        .data=alloca(sizeof(T)*(ROWS)*(COLS)),                      \
        .rows=(ROWS),                                               \
        .cols=(COLS)                                                \
    }

#define mat_at(M, ROW, COL) (({                         \
    auto mat_at_m_ = (M);                               \
    &mat_at_m_.data[(ROW)*mat_at_m_.cols + (COL)];      \
})[0])


// Entrywise norm-2
f64 frobenius_norm_mf64(Matrixf64 m) {
    f64 acc = 0.0;
    for (u64 i = 0; i < m.rows; ++i)
        for (u64 j = 0; j < m.cols; ++j)
            acc += mat_at(m, i, j) * mat_at(m, i, j);
    return sqrt(acc);
}

// Induced norm-1
#define norm_one_mf64 max_col_sum_mf64
f64 max_col_sum_mf64(Matrixf64 m) {                                          
    f64 max = 0.0;                                                   
    for (u64 j = 0; j < m.cols; ++j) {                              
        f64 sum = 0.0;                                               
        for (u64 i = 0; i < m.rows; ++i) sum += fabs(mat_at(m, i, j));
        max = fmax(max, sum);                                  
    }                                                                   
    return max;                                                             
}

// Induced norm-inf
#define norm_inf_mf64 max_row_sum_mf64
f64 max_row_sum_mf64(Matrixf64 m) {
    f64 max = 0.0;                                                                   
    for (u64 i = 0; i < m.rows; ++i) {                                              
        f64 sum = 0.0;                                                               
        for (u64 j = 0; j < m.cols; ++j) sum += fabs(mat_at(m,i,j));                
        max= fmax(max, sum);                                                  
    }                                                                                   
    return max;                                                                             
}

#define min(A, B) ({                                                                    \
    auto min_a_ = (A);                                                                  \
    auto min_b_ = (B);                                                                  \
    min_a_ < min_b_ ? min_a_ : min_b_;                                                  \
})

#define max(A, B) ({                                                                    \
    auto max_a_ = (A);                                                                  \
    auto max_b_ = (B);                                                                  \
    max_a_ > max_b_ ? max_a_ : max_b_;                                                  \
})

// Induced norm-2 Upper bound
f64 spectral_norm_upper_bound_mf64(Matrixf64 m) {
    auto geomean = sqrt(max_col_sum_mf64(m) * max_row_sum_mf64(m));  
    auto normtwo = frobenius_norm_mf64(m);
    return min(normtwo, geomean);                                                      
}

#define B_TOP_L  "┌"
#define B_TOP_R  "┐"
#define B_BOT_L  "└"
#define B_BOT_R  "┘"
#define B_VERT   "│"

void print_matrix_mf64raw(Matrixf64 m, const char *label) {
    printf("\n%s (%lux%lu):\n", label, m.rows, m.cols);
    u64 internal_w = (m.cols * 10) + 1; 

    printf("  %s", B_TOP_L);
    for (u64 i = 0; i < internal_w; i++) printf(" ");
    printf("%s\n", B_TOP_R);

    for (u64 r = 0; r < m.rows; r++) {
        printf("  %s ", B_VERT); 
        for (u64 c = 0; c < m.cols; c++) {
            printf("%8.3f  ", mat_at(m, r, c)); 
        }
        printf("%s\n", B_VERT);
    }

    printf("  %s", B_BOT_L);
    for (u64 i = 0; i < internal_w; i++) printf(" ");
    printf("%s\n", B_BOT_R);
}

#define print_matrix_mf64(M) print_matrix_mf64raw((M), #M)

void print_matrix_flat_mf64raw(Matrixf64 m, const char *label) {
    u64 total_elements = (u64)m.rows * (u64)m.cols;
    printf("\n%s (Flat Memory, %zu elements):\n[ ", label, total_elements);
    
    for (u64 i = 0; i < total_elements; i++) {
        printf("%.3f%s", m.data[i], (i == total_elements - 1) ? "" : ", ");
    }
    
    printf(" ]\n");
}

#define print_matrix_flat_mf64(M) print_matrix_flat_mf64raw((M), #M)

#endif // VECTORS_H_

#if defined(vectors_main) || defined(CLANGD)

int vectors_main(void) {
    vf64(2) u = vec_new(f64, 1.235, 0.05128);
    vf64(2) v = vec_new(f64, 1.234, 0.05674);
    f64 abs = abs_err_vf64(u, v);   
    f64 rel = rel_err_vf64(u, v);
    printf("rel error %e, abs error %e\n", rel, abs);
    printf("sig figs %e\n", significant_figures_vf64(u, v));

    auto î = vec_new(u64, 1, 0);
    auto j̃ = vec_new(u64, 0, 1);
    auto x = dot(î, j̃);
    printf("dot(î,ĵ) = %zu\n", x);
    
    auto m_test = mat_new(f64, 2, 3, 
        {1.0, 3.0, 5.0}, 
        {2.0, 4.0, 6.0}
    );

    print_matrix_mf64(m_test);
    print_matrix_flat_mf64(m_test);

    return 0;
}

#endif
