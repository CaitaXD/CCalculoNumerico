#ifndef CORE_H_

#include <stdint.h>
#include <float.h>
#include <complex.h>

typedef int8_t          i8;
typedef uint8_t         u8;
typedef int16_t        i16;
typedef uint16_t       u16;
typedef int32_t        i32;
typedef uint32_t       u32;
typedef int64_t        i64;
typedef uint64_t       u64;
typedef float          f32;
typedef double         f64;
typedef long double     f128;

typedef float       complex c32;
typedef double      complex c64;
typedef long double complex c128;

typedef c32 (func_c32_c32)(c32 a);
typedef c64 (func_c64_c64)(c64 a);
typedef f32 (func_f32_f32)(f32 a);
typedef f64 (func_f64_f64)(f64 a);

#define EPSILON_F64         (DBL_EPSILON)
#define EPSILON_F32         (FLT_EPSILON)
#define E                   (2.7182818284590452353602874713526624977572470936999595749669676277)
#define SQRT_M_EPSILON_F64  (1.4901161193847656e-8)
#define CBRT_M_EPSILON_F64  (6.0554544523933391e-6)

#define bitcast   __builtin_bit_cast
#define may_alias __attribute__((__may_alias__))

#if !defined(__GNUC__)
#   error "Using GNU statement expressions and _Pragma"
#endif

#define OPT(CLITERAL, ...)                                      \
__extension__  ({                                               \
    _Pragma("GCC diagnostic push")                              \
    _Pragma("GCC diagnostic ignored \"-Woverride-init\"")       \
    ((CLITERAL) {__VA_ARGS__});                                 \
    _Pragma("GCC diagnostic pop")                               \
})

typedef struct maxiter_opt { i32 maxiter; } MaxIterOpt;

#define IterativeOptFields(T) struct {      \
    i32 maxiter;                            \
    T epsilon, delta;                       \
}

typedef struct iterative_f64_opt {
    IterativeOptFields(f64);
} Iterativef64Opt;

#define ITERATIVE_OPT_DEFAULTS .epsilon=10e-12, .delta=4e-16, .maxiter=100
#define ITERATIVE_OPT(...) OPT(Iterativef64Opt, ITERATIVE_OPT_DEFAULTS, __VA_ARGS__)

#define SliceFields(T) u64 len; T *data;

typedef struct slice_f64 { SliceFields(f64); } Slicef64;
typedef struct slice_c64 { SliceFields(c64); } Slicec64;

#define slice(T, ...)   ((Slice ## T) { .len = (sizeof((T[]) { __VA_ARGS__ })/sizeof(T)), .data = ((T[]) { __VA_ARGS__ }) })  
#define slice_new(T, N) ((Slice ## T) { .len = (N), (T[(N)]){} })

#define subslice(SLICE, SKIP, TAKE) ({      \
    auto slice = (SLICE);                   \
    i64 skip = (SKIP), take = (TAKE);       \
    if (skip < 0) skip += (i64)slice.len;   \
    if (take < 0) take += (i64)slice.len;   \
    slice.data += skip;                     \
    slice.len   = (u64)take;                \
    slice;                                  \
})

// Meta Programing

#define STRINGIFY(X) #X

#define HEAD(X, ...) X
#define TAIL(X, ...) __VA_ARGS__

#define GET_64TH_ARG(                                   \
    _1, _2, _3, _4, _5, _6, _7, _8, _9, _10,            \
    _11, _12, _13, _14, _15, _16, _17, _18, _19, _20,   \
    _21, _22, _23, _24, _25, _26, _27, _28, _29, _30,   \
    _31, _32, _33, _34, _35, _36, _37, _38, _39, _40,   \
    _41, _42, _43, _44, _45, _46, _47, _48, _49, _50,   \
    _51, _52, _53, _54, _55, _56, _57, _58, _59, _60,   \
    _61, _62, _63, _64, N, ...) N

#define COUNT_VARARGS(...) GET_64TH_ARG(__VA_ARGS__,    \
    64, 63, 62, 61, 60, 59, 58, 57, 56, 55,             \
    54, 53, 52, 51, 50, 49, 48, 47, 46, 45,             \
    44, 43, 42, 41, 40, 39, 38, 37, 36, 35,             \
    34, 33, 32, 31, 30, 29, 28, 27, 26, 25,             \
    24, 23, 22, 21, 20, 19, 18, 17, 16, 15,             \
    14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1)

#define TOKENPASTE_(A, B)            A ## B
#define TOKENPASTE(A, B)             TOKENPASTE_(A, B) 
#define TOKENPASTE3(A, B, C)         TOKENPASTE (A, TOKENPASTE(B, C))
#define TOKENPASTE4(A, B, C, D)      TOKENPASTE3(A, B, TOKENPASTE(C, D))
#define TOKENPASTE5(A, B, C, D, E)   TOKENPASTE4(A, B, C, TOKENPASTE(D, E))

#define EXPAND(x)                    x
#define SELECT2(_1, _2, name, ...)   name

#define XM_NUMERIC_TYPES(ACTION, ...)\
    ACTION(i8,   __VA_ARGS__)\
    ACTION(u8,   __VA_ARGS__)\
    ACTION(i16,  __VA_ARGS__)\
    ACTION(u16,  __VA_ARGS__)\
    ACTION(i32,  __VA_ARGS__)\
    ACTION(u32,  __VA_ARGS__)\
    ACTION(i64,  __VA_ARGS__)\
    ACTION(u64,  __VA_ARGS__)\
    ACTION(f32,  __VA_ARGS__)\
    ACTION(f64,  __VA_ARGS__)

#endif // CORE_H_
