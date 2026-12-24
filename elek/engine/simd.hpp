// simd.hpp - 16-lane float and int vectors with comparisons that return a 16-bit lane mask. AVX-512, AVX2 and plain C++ versions with equal results.
#pragma once
#include <stdint.h>
#include <string.h>
#include <math.h>
#if defined(__AVX2__)||defined(__AVX512F__)
#include <immintrin.h>
#endif
namespace cj {
#if defined(__AVX512F__)&&defined(__AVX512DQ__)
#define CJ_ISA "avx512"
struct F16{__m512 v;}; struct I16{__m512i v;};
static inline F16 F(float x){return{_mm512_set1_ps(x)};} static inline F16 ldf(const float*p){return{_mm512_loadu_ps(p)};} static inline void stf(float*p,F16 a){_mm512_storeu_ps(p,a.v);}
static inline F16 operator+(F16 a,F16 b){return{_mm512_add_ps(a.v,b.v)};} static inline F16 operator-(F16 a,F16 b){return{_mm512_sub_ps(a.v,b.v)};} static inline F16 operator*(F16 a,F16 b){return{_mm512_mul_ps(a.v,b.v)};}
static inline F16 fmax16(F16 a,F16 b){return{_mm512_max_ps(a.v,b.v)};} static inline F16 fmin16(F16 a,F16 b){return{_mm512_min_ps(a.v,b.v)};} static inline F16 fabs16(F16 a){return{_mm512_abs_ps(a.v)};}
static inline uint32_t gt(F16 a,F16 b){return _mm512_cmp_ps_mask(a.v,b.v,_CMP_GT_OQ);} static inline uint32_t lt(F16 a,F16 b){return _mm512_cmp_ps_mask(a.v,b.v,_CMP_LT_OQ);} static inline uint32_t le(F16 a,F16 b){return _mm512_cmp_ps_mask(a.v,b.v,_CMP_LE_OQ);} static inline uint32_t ge(F16 a,F16 b){return _mm512_cmp_ps_mask(a.v,b.v,_CMP_GE_OQ);}
static inline I16 I(int32_t x){return{_mm512_set1_epi32(x)};} static inline I16 ldi(const int32_t*p){return{_mm512_loadu_si512(p)};} static inline void sti(int32_t*p,I16 a){_mm512_storeu_si512(p,a.v);}
static inline I16 operator+(I16 a,I16 b){return{_mm512_add_epi32(a.v,b.v)};} static inline I16 operator-(I16 a,I16 b){return{_mm512_sub_epi32(a.v,b.v)};} static inline I16 operator*(I16 a,I16 b){return{_mm512_mullo_epi32(a.v,b.v)};} static inline I16 operator&(I16 a,I16 b){return{_mm512_and_si512(a.v,b.v)};}
static inline I16 iabs(I16 a){return{_mm512_abs_epi32(a.v)};} static inline uint32_t gt(I16 a,I16 b){return _mm512_cmpgt_epi32_mask(a.v,b.v);} static inline uint32_t lt(I16 a,I16 b){return _mm512_cmplt_epi32_mask(a.v,b.v);}
static inline F16 tof(I16 a){return{_mm512_cvtepi32_ps(a.v)};} static inline uint32_t outside(I16 a,int32_t lo,int32_t hi){return _mm512_cmpgt_epi32_mask(a.v,_mm512_set1_epi32(hi))|_mm512_cmplt_epi32_mask(a.v,_mm512_set1_epi32(lo));}
struct D16{__m512d a,b;}; static inline D16 tod(I16 x){return{_mm512_cvtepi32_pd(_mm512_castsi512_si256(x.v)),_mm512_cvtepi32_pd(_mm512_extracti64x4_epi64(x.v,1))};} static inline D16 D(double x){__m512d y=_mm512_set1_pd(x);return{y,y};} static inline D16 ldd(const double*p){return{_mm512_loadu_pd(p),_mm512_loadu_pd(p+8)};}
static inline D16 operator+(D16 x,D16 y){return{_mm512_add_pd(x.a,y.a),_mm512_add_pd(x.b,y.b)};} static inline D16 operator-(D16 x,D16 y){return{_mm512_sub_pd(x.a,y.a),_mm512_sub_pd(x.b,y.b)};} static inline D16 operator*(D16 x,D16 y){return{_mm512_mul_pd(x.a,y.a),_mm512_mul_pd(x.b,y.b)};} static inline D16 dabs(D16 x){return{_mm512_abs_pd(x.a),_mm512_abs_pd(x.b)};}
static inline uint32_t gt(D16 x,D16 y){return _mm512_cmp_pd_mask(x.a,y.a,_CMP_GT_OQ)|((uint32_t)_mm512_cmp_pd_mask(x.b,y.b,_CMP_GT_OQ)<<8);} static inline uint32_t lt(D16 x,D16 y){return _mm512_cmp_pd_mask(x.a,y.a,_CMP_LT_OQ)|((uint32_t)_mm512_cmp_pd_mask(x.b,y.b,_CMP_LT_OQ)<<8);} static inline uint32_t ge(D16 x,D16 y){return _mm512_cmp_pd_mask(x.a,y.a,_CMP_GE_OQ)|((uint32_t)_mm512_cmp_pd_mask(x.b,y.b,_CMP_GE_OQ)<<8);}
#elif defined(__AVX2__)
#define CJ_ISA "avx2"
struct F16{__m256 a,b;}; struct I16{__m256i a,b;};
#define CJ2(T,op) {return{op(x.a,y.a),op(x.b,y.b)};}
static inline F16 F(float x){__m256 y=_mm256_set1_ps(x);return{y,y};} static inline F16 ldf(const float*p){return{_mm256_loadu_ps(p),_mm256_loadu_ps(p+8)};} static inline void stf(float*p,F16 x){_mm256_storeu_ps(p,x.a);_mm256_storeu_ps(p+8,x.b);}
static inline F16 operator+(F16 x,F16 y)CJ2(F16,_mm256_add_ps) static inline F16 operator-(F16 x,F16 y)CJ2(F16,_mm256_sub_ps) static inline F16 operator*(F16 x,F16 y)CJ2(F16,_mm256_mul_ps) static inline F16 fmax16(F16 x,F16 y)CJ2(F16,_mm256_max_ps) static inline F16 fmin16(F16 x,F16 y)CJ2(F16,_mm256_min_ps)
static inline F16 fabs16(F16 x){__m256 m=_mm256_castsi256_ps(_mm256_set1_epi32(0x7fffffff));return{_mm256_and_ps(x.a,m),_mm256_and_ps(x.b,m)};}
#define CJCF(n,c) static inline uint32_t n(F16 x,F16 y){return (uint32_t)_mm256_movemask_ps(_mm256_cmp_ps(x.a,y.a,c))|((uint32_t)_mm256_movemask_ps(_mm256_cmp_ps(x.b,y.b,c))<<8);}
CJCF(gt,_CMP_GT_OQ) CJCF(lt,_CMP_LT_OQ) CJCF(le,_CMP_LE_OQ) CJCF(ge,_CMP_GE_OQ)
static inline I16 I(int32_t x){__m256i y=_mm256_set1_epi32(x);return{y,y};} static inline I16 ldi(const int32_t*p){return{_mm256_loadu_si256((const __m256i*)p),_mm256_loadu_si256((const __m256i*)(p+8))};} static inline void sti(int32_t*p,I16 x){_mm256_storeu_si256((__m256i*)p,x.a);_mm256_storeu_si256((__m256i*)(p+8),x.b);}
static inline I16 operator+(I16 x,I16 y)CJ2(I16,_mm256_add_epi32) static inline I16 operator-(I16 x,I16 y)CJ2(I16,_mm256_sub_epi32) static inline I16 operator*(I16 x,I16 y)CJ2(I16,_mm256_mullo_epi32) static inline I16 operator&(I16 x,I16 y)CJ2(I16,_mm256_and_si256)
static inline uint32_t gt(I16 x,I16 y){return (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpgt_epi32(x.a,y.a)))|((uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpgt_epi32(x.b,y.b)))<<8);} static inline uint32_t lt(I16 x,I16 y){return gt(y,x);}
static inline I16 iabs(I16 x){return{_mm256_abs_epi32(x.a),_mm256_abs_epi32(x.b)};} static inline F16 tof(I16 x){return{_mm256_cvtepi32_ps(x.a),_mm256_cvtepi32_ps(x.b)};} static inline uint32_t outside(I16 x,int32_t lo,int32_t hi){const __m256i l=_mm256_set1_epi32(lo),h=_mm256_set1_epi32(hi);return (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_or_si256(_mm256_cmpgt_epi32(x.a,h),_mm256_cmpgt_epi32(l,x.a))))|((uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_or_si256(_mm256_cmpgt_epi32(x.b,h),_mm256_cmpgt_epi32(l,x.b))))<<8);}
struct D16{__m256d v[4];}; static inline D16 tod(I16 x){return{{_mm256_cvtepi32_pd(_mm256_castsi256_si128(x.a)),_mm256_cvtepi32_pd(_mm256_extracti128_si256(x.a,1)),_mm256_cvtepi32_pd(_mm256_castsi256_si128(x.b)),_mm256_cvtepi32_pd(_mm256_extracti128_si256(x.b,1))}};} static inline D16 D(double x){__m256d y=_mm256_set1_pd(x);return{{y,y,y,y}};} static inline D16 ldd(const double*p){return{{_mm256_loadu_pd(p),_mm256_loadu_pd(p+4),_mm256_loadu_pd(p+8),_mm256_loadu_pd(p+12)}};}
#define CJD(o,f) static inline D16 o(D16 x,D16 y){D16 r;for(int i=0;i<4;i++)r.v[i]=f(x.v[i],y.v[i]);return r;}
CJD(operator+,_mm256_add_pd) CJD(operator-,_mm256_sub_pd) CJD(operator*,_mm256_mul_pd) static inline D16 dabs(D16 x){__m256d m=_mm256_castsi256_pd(_mm256_set1_epi64x(0x7fffffffffffffffLL));for(int i=0;i<4;i++)x.v[i]=_mm256_and_pd(x.v[i],m);return x;}
#define CJCD(n,c) static inline uint32_t n(D16 x,D16 y){uint32_t r=0;for(int i=0;i<4;i++)r|=(uint32_t)_mm256_movemask_pd(_mm256_cmp_pd(x.v[i],y.v[i],c))<<(4*i);return r;}
CJCD(gt,_CMP_GT_OQ) CJCD(lt,_CMP_LT_OQ) CJCD(ge,_CMP_GE_OQ)
#else
#define CJ_ISA "scalar"
struct F16{float v[16];}; struct I16{int32_t v[16];}; struct D16{double v[16];};
#define L16 for(int i=0;i<16;i++)
static inline F16 F(float x){F16 r;L16 r.v[i]=x;return r;} static inline F16 ldf(const float*p){F16 r;memcpy(r.v,p,64);return r;} static inline void stf(float*p,F16 a){memcpy(p,a.v,64);}
#define CJO(T,o,e) static inline T o(T a,T b){T r;L16 r.v[i]=e;return r;}
CJO(F16,operator+,a.v[i]+b.v[i]) CJO(F16,operator-,a.v[i]-b.v[i]) CJO(F16,operator*,a.v[i]*b.v[i]) CJO(F16,fmax16,a.v[i]>b.v[i]?a.v[i]:b.v[i]) CJO(F16,fmin16,a.v[i]<b.v[i]?a.v[i]:b.v[i]) static inline F16 fabs16(F16 a){L16 a.v[i]=fabsf(a.v[i]);return a;}
#define CJM(T,n,o) static inline uint32_t n(T a,T b){uint32_t r=0;L16 r|=(uint32_t)(a.v[i] o b.v[i])<<i;return r;}
CJM(F16,gt,>) CJM(F16,lt,<) CJM(F16,le,<=) CJM(F16,ge,>=)
static inline I16 I(int32_t x){I16 r;L16 r.v[i]=x;return r;} static inline I16 ldi(const int32_t*p){I16 r;memcpy(r.v,p,64);return r;} static inline void sti(int32_t*p,I16 a){memcpy(p,a.v,64);}
CJO(I16,operator+,a.v[i]+b.v[i]) CJO(I16,operator-,a.v[i]-b.v[i]) CJO(I16,operator*,a.v[i]*b.v[i]) CJO(I16,operator&,a.v[i]&b.v[i]) CJM(I16,gt,>) CJM(I16,lt,<)
static inline I16 iabs(I16 a){L16 a.v[i]=a.v[i]<0?-a.v[i]:a.v[i];return a;} static inline F16 tof(I16 a){F16 r;L16 r.v[i]=(float)a.v[i];return r;} static inline uint32_t outside(I16 a,int32_t lo,int32_t hi){uint32_t r=0;L16 r|=(uint32_t)(a.v[i]>hi||a.v[i]<lo)<<i;return r;} static inline D16 tod(I16 a){D16 r;L16 r.v[i]=a.v[i];return r;} static inline D16 D(double x){D16 r;L16 r.v[i]=x;return r;} static inline D16 ldd(const double*p){D16 r;memcpy(r.v,p,128);return r;} CJO(D16,operator+,a.v[i]+b.v[i]) CJO(D16,operator-,a.v[i]-b.v[i]) CJO(D16,operator*,a.v[i]*b.v[i]) static inline D16 dabs(D16 a){L16 a.v[i]=fabs(a.v[i]);return a;} CJM(D16,gt,>) CJM(D16,lt,<) CJM(D16,ge,>=)
#endif
// table T at c - (dx + dy) for the 16 lanes dx + 4 dy, dx, dy in 0..3 (T may be read from -16 on)
static inline I16 rest16(const int32_t*T,int c){ if(c<-9)c=-9;
#if defined(__AVX2__)||defined(__AVX512F__)
  const __m256i t=_mm256_loadu_si256((const __m256i*)(T+c-7)),a=_mm256_permutevar8x32_epi32(t,_mm256_setr_epi32(7,6,5,4,6,5,4,3)),b=_mm256_permutevar8x32_epi32(t,_mm256_setr_epi32(5,4,3,2,4,3,2,1));
#if defined(__AVX512F__)&&defined(__AVX512DQ__)
  return{_mm512_inserti64x4(_mm512_castsi256_si512(a),b,1)};
#else
  return{a,b};
#endif
#else
  int32_t o[16];for(int i=0;i<16;i++)o[i]=T[c-(i&3)-(i>>2)];return ldi(o);
#endif
}
} // namespace cj
