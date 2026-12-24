#pragma once
#include <immintrin.h>
#if defined(__AVX512F__) && defined(__AVX512DQ__) && !defined(MB_AVX2)
constexpr int VL = 16; using V = __m512; constexpr const char* ISA = "avx512";
static inline V ld(const float* p){return _mm512_loadu_ps(p);} static inline V s1(float x){return _mm512_set1_ps(x);}
static inline V add(V a,V b){return _mm512_add_ps(a,b);} static inline V sub(V a,V b){return _mm512_sub_ps(a,b);}
static inline V mul(V a,V b){return _mm512_mul_ps(a,b);} static inline V dv(V a,V b){return _mm512_div_ps(a,b);}
static inline V fma_(V a,V b,V c){return _mm512_fmadd_ps(a,b,c);} static inline V fms_(V a,V b,V c){return _mm512_fmsub_ps(a,b,c);}
static inline V vabs(V a){return _mm512_abs_ps(a);} static inline V vmx(V a,V b){return _mm512_max_ps(a,b);} static inline V vmn(V a,V b){return _mm512_min_ps(a,b);}
static inline unsigned le(V a,V b){return _mm512_cmp_ps_mask(a,b,_CMP_LE_OQ);} static inline unsigned gt(V a,V b){return _mm512_cmp_ps_mask(a,b,_CMP_GT_OQ);}
static inline void st(float*p,V a){_mm512_storeu_ps(p,a);}
static inline V vlog(V x){ // Cephes logf polynomial, exponent and mantissa from getexp/getmant
  V e=_mm512_getexp_ps(x), m=_mm512_getmant_ps(x,_MM_MANT_NORM_1_2,_MM_MANT_SIGN_src);
  __mmask16 k=_mm512_cmp_ps_mask(m,s1(1.41421356f),_CMP_GT_OQ); m=_mm512_mask_mul_ps(m,k,m,s1(.5f)); e=_mm512_mask_add_ps(e,k,e,s1(1.f));
#else
constexpr int VL = 8; using V = __m256; constexpr const char* ISA = "avx2";
static inline V ld(const float* p){return _mm256_loadu_ps(p);} static inline V s1(float x){return _mm256_set1_ps(x);}
static inline V add(V a,V b){return _mm256_add_ps(a,b);} static inline V sub(V a,V b){return _mm256_sub_ps(a,b);}
static inline V mul(V a,V b){return _mm256_mul_ps(a,b);} static inline V dv(V a,V b){return _mm256_div_ps(a,b);}
static inline V fma_(V a,V b,V c){return _mm256_fmadd_ps(a,b,c);} static inline V fms_(V a,V b,V c){return _mm256_fmsub_ps(a,b,c);}
static inline V vabs(V a){return _mm256_andnot_ps(_mm256_set1_ps(-0.f),a);} static inline V vmx(V a,V b){return _mm256_max_ps(a,b);} static inline V vmn(V a,V b){return _mm256_min_ps(a,b);}
static inline unsigned le(V a,V b){return _mm256_movemask_ps(_mm256_cmp_ps(a,b,_CMP_LE_OQ));} static inline unsigned gt(V a,V b){return _mm256_movemask_ps(_mm256_cmp_ps(a,b,_CMP_GT_OQ));}
static inline void st(float*p,V a){_mm256_storeu_ps(p,a);}
static inline V vlog(V x){
  __m256i i=_mm256_castps_si256(x); V e=_mm256_cvtepi32_ps(_mm256_sub_epi32(_mm256_srli_epi32(i,23),_mm256_set1_epi32(127)));
  V m=_mm256_castsi256_ps(_mm256_or_si256(_mm256_and_si256(i,_mm256_set1_epi32(0x7fffff)),_mm256_set1_epi32(0x3f800000)));
  V k=_mm256_cmp_ps(m,s1(1.41421356f),_CMP_GT_OQ); m=_mm256_blendv_ps(m,mul(m,s1(.5f)),k); e=add(e,_mm256_and_ps(k,s1(1.f)));
#endif
  V f=sub(m,s1(1.f)), z=mul(f,f), p=s1(7.0376836292e-2f);
  p=fma_(p,f,s1(-1.1514610310e-1f)); p=fma_(p,f,s1(1.1676998740e-1f)); p=fma_(p,f,s1(-1.2420140846e-1f)); p=fma_(p,f,s1(1.4249322787e-1f));
  p=fma_(p,f,s1(-1.6668057665e-1f)); p=fma_(p,f,s1(2.0000714765e-1f)); p=fma_(p,f,s1(-2.4999993993e-1f)); p=fma_(p,f,s1(3.3333331174e-1f));
  p=mul(mul(p,f),z); p=fma_(e,s1(-2.12194440e-4f),p); p=sub(p,mul(z,s1(.5f)));
  return fma_(e,s1(0.693359375f),add(f,p)); }
constexpr unsigned VALL = (VL==16)?0xffffu:0xffu;
