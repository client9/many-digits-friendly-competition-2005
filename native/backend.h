/* Each operation returns a temporary, valid until the caller rewinds used.
   Persistent values are allocated before the mark and updated with assign(). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
static long bits;
#ifdef USE_ARB
#include <flint/arb.h>
typedef arb_struct Number;
#elif defined(USE_MPFR)
#include <mpfr.h>
typedef __mpfr_struct Number;
#elif defined(USE_LIBBF)
#include "libbf/libbf.h"
typedef bf_t Number;
static bf_context_t context;
static void *resize(void *opaque,void *p,size_t size){
    (void)opaque; if(!size){free(p);return NULL;} return realloc(p,size);
}
#else
#include <cln/cln.h>
#include <sstream>
using namespace cln;
typedef cl_F Number;
static float_format_t fmt(){return (float_format_t)bits;}
#endif
typedef Number *V;
static V *pool;
static size_t used,allocated,capacity;
static void fatal(const char *msg){fprintf(stderr,"%s\n",msg);exit(1);}
static V slot(void){
    if(used==allocated){
        if(used==capacity){
            capacity=capacity?capacity*2:64;
            pool=(V*)realloc(pool,capacity*sizeof(V));if(!pool)fatal("out of memory");
        }
#ifdef USE_CLN
        pool[allocated]=new Number;
#else
        pool[allocated]=(V)malloc(sizeof(Number));if(!pool[allocated])fatal("out of memory");
#ifdef USE_ARB
        arb_init(pool[allocated]);
#elif defined(USE_MPFR)
        mpfr_init2(pool[allocated],bits);
#else
        bf_init(&context,pool[allocated]);
#endif
#endif
        allocated++;
    }
#ifdef USE_MPFR
    if(mpfr_get_prec(pool[used])!=bits)mpfr_set_prec(pool[used],bits);
#endif
    return pool[used++];
}
#ifdef USE_ARB
#define BINARY(name,op) static V name(V a,V b){V z=slot();arb_##op(z,a,b,bits);return z;}
#define UNARY(name,op) static V name(V a){V z=slot();arb_##op(z,a,bits);return z;}
static V num(unsigned long x){V z=slot();arb_set_ui(z,x);return z;}
static void assign(V z,V a){arb_set(z,a);}
static V pi_value(void){V z=slot();arb_const_pi(z,bits);return z;}
static V shift(V a,long e){V z=slot();arb_mul_2exp_si(z,a,e);return z;}
static V magnitude(V a){V z=slot();arb_abs(z,a);return z;}
static V integral_part(V a){V z=slot();arb_floor(z,a,bits);return z;}
static V rounded(V a){V z=slot();arb_set_round(z,a,bits);return z;}
static char *integer_string(V a){
    fmpz_t v;fmpz_init(v);char *s=NULL;
    if(arb_get_unique_fmpz(v,integral_part(a))){
        char *tmp=fmpz_get_str(NULL,10,v);s=strdup(tmp);flint_free(tmp);
    }
    fmpz_clear(v);return s;
}
static V integer_power(V x,unsigned long n){V z=slot();arb_pow_ui(z,x,n,bits);return z;}
UNARY(asinh_value,asinh) UNARY(atanh_value,atanh) UNARY(tanh_value,tanh)
#elif defined(USE_MPFR)
/* Only the standard full-precision calls: no mpfr_mul_ui, mpfr_div_ui or
   reduced-precision operands, so that the library faces the same work as the others. */
#define BINARY(name,op) static V name(V a,V b){V z=slot();mpfr_##op(z,a,b,MPFR_RNDN);return z;}
#define UNARY(name,op) static V name(V a){V z=slot();mpfr_##op(z,a,MPFR_RNDN);return z;}
static V num(unsigned long x){V z=slot();mpfr_set_ui(z,x,MPFR_RNDN);return z;}
static void assign(V z,V a){mpfr_set(z,a,MPFR_RNDN);}
static V pi_value(void){V z=slot();mpfr_const_pi(z,MPFR_RNDN);return z;}
static V shift(V a,long e){V z=slot();mpfr_mul_2si(z,a,e,MPFR_RNDN);return z;}
static V magnitude(V a){V z=slot();mpfr_abs(z,a,MPFR_RNDN);return z;}
static V integral_part(V a){V z=slot();mpfr_floor(z,a);return z;}
static V rounded(V a){V z=slot();assign(z,a);return z;}
static int is_zero(V a){return mpfr_zero_p(a)!=0;}
static double approximate(V a){return mpfr_get_d(a,MPFR_RNDN);}
static char *integer_string(V a){
    mpz_t v;mpz_init(v);mpfr_get_z(v,a,MPFR_RNDD);
    char *s=(char*)malloc(mpz_sizeinbase(v,10)+2);if(!s)fatal("out of memory");
    mpz_get_str(s,10,v);mpz_clear(v);return s;
}
static V integer_power(V x,unsigned long n){V z=slot();mpfr_pow_ui(z,x,n,MPFR_RNDN);return z;}
UNARY(asinh_value,asinh) UNARY(atanh_value,atanh) UNARY(tanh_value,tanh)
#elif defined(USE_LIBBF)
#define FLAGS (BF_RNDN | BF_FLAG_EXT_EXP)
#define BINARY(name,op) static V name(V a,V b){V z=slot();bf_##op(z,a,b,bits,FLAGS);return z;}
#define UNARY(name,op) static V name(V a){V z=slot();bf_##op(z,a,bits,FLAGS);return z;}
static V num(unsigned long x){V z=slot();bf_set_ui(z,x);return z;}
static void assign(V z,V a){bf_set(z,a);}
static V pi_value(void){V z=slot();bf_const_pi(z,bits,FLAGS);return z;}
static V shift(V a,long e){V z=slot();assign(z,a);bf_mul_2exp(z,e,bits,FLAGS);return z;}
static V magnitude(V a){V z=slot();assign(z,a);z->sign=0;return z;}
static V integral_part(V a){V z=slot();assign(z,a);bf_rint(z,BF_RNDD);return z;}
static V rounded(V a){V z=slot();assign(z,a);bf_round(z,bits,FLAGS);return z;}
static int is_zero(V a){return bf_is_zero(a);}
static double approximate(V a){double d;bf_get_float64(a,&d,BF_RNDN);return d;}
static char *integer_string(V a){size_t len;return bf_ftoa(&len,integral_part(a),10,0,BF_FTOA_FORMAT_FRAC|BF_RNDZ);}
static V integer_power(V x,unsigned long n){V z=slot();bf_pow(z,x,num(n),bits,FLAGS);return z;}
#else
#define BINARY(name,op) static V name(V a,V b){V z=slot();*z=op(*a,*b);return z;}
#define UNARY(name,op) static V name(V a){V z=slot();*z=cl_float(realpart(op(*a)),fmt());return z;}
static V num(unsigned long x){V z=slot();*z=cl_float(cl_I(x),fmt());return z;}
static void assign(V z,V a){*z=*a;}
static V pi_value(void){V z=slot();*z=pi(fmt());return z;}
static V shift(V a,long e){V z=slot();*z=scale_float(*a,e);return z;}
static V magnitude(V a){V z=slot();*z=abs(*a);return z;}
static V integral_part(V a){V z=slot();*z=cl_float(floor1(*a),fmt());return z;}
static V rounded(V a){V z=slot();*z=cl_float(*a,fmt());return z;}
static int is_zero(V a){return zerop(*a);}
static double approximate(V a){return double_approx(*a);}
static char *integer_string(V a){std::ostringstream out;out<<floor1(*a);return strdup(out.str().c_str());}
static V integer_power(V x,unsigned long n){V z=slot();*z=cl_float(expt(*x,cl_I(n)),fmt());return z;}
UNARY(asinh_value,asinh) UNARY(atanh_value,atanh) UNARY(tanh_value,tanh)
#endif
#ifdef USE_CLN
BINARY(add,operator+) BINARY(sub,operator-) BINARY(mul,operator*) BINARY(quot,operator/)
UNARY(log_value,ln)
#else
BINARY(add,add) BINARY(sub,sub) BINARY(mul,mul) BINARY(quot,div)
UNARY(log_value,log)
#endif
UNARY(root,sqrt) UNARY(sine,sin) UNARY(cosine,cos) UNARY(tangent,tan)
UNARY(exp_value,exp) UNARY(arctan_value,atan) UNARY(arcsin_value,asin)
#ifdef USE_LIBBF
static V atanh_value(V a){return shift(log_value(quot(add(num(1),a),sub(num(1),a))),-1);}
static V asinh_value(V a){return log_value(add(a,root(add(mul(a,a),num(1)))));}
static V tanh_value(V a){V e=exp_value(shift(a,1));return quot(sub(e,num(1)),add(e,num(1)));}
#endif
static void release_pool(void){
    for(size_t i=0;i<allocated;i++){
#ifdef USE_CLN
        delete pool[i];
#else
#ifdef USE_ARB
        arb_clear(pool[i]);
#elif defined(USE_MPFR)
        mpfr_clear(pool[i]);
#else
        bf_delete(pool[i]);
#endif
        free(pool[i]);
#endif
    }
    free(pool);
}
