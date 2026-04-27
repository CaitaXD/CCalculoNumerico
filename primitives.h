#ifndef PRIMITIVES_H_
#define PRIMITIVES_H_

#include <stdint.h>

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

#if defined(_COMPLEX_H) && defined(__STDC_VERSION__) && (__STDC_VERSION__ >= 199901L) && !defined(__STDC_NO_COMPLEX__) 
typedef double      complex c64;
typedef long double complex c128;
#endif

#endif //PRIMITIVES_H_
