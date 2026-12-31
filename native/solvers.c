#include "backend.h"

static long exponent2(V x){
#ifdef USE_ARB
    return arf_abs_bound_lt_2exp_si(arb_midref(x));
#elif defined(USE_CLN)
    return float_exponent(*x);
#elif defined(USE_MPFR)
    return mpfr_zero_p(x)?-(1L<<62):mpfr_get_exp(x);
#else
    return x->expn;
#endif
}
/* Whether the last answer is certain. Arb returns NULL instead when it is not. */
static int settled;
/* Extra digits computed to show that the printed ones are settled. */
#ifdef USE_ARB
enum {GUARD=0};
#else
enum {GUARD=10};
#endif
/* Drop the guard digits. The answer is settled unless they are all 0 or all 9,
   where a small error could carry into the printed digits. The last two are
   ignored because rounding errors may already have changed them. */
static void settle(char *s,unsigned long n){
    if(GUARD){
        size_t guard=GUARD-2;
        settled=strspn(s+n,"0")<guard&&strspn(s+n,"9")<guard;
    }
    s[n]=0;
}
static char *digits(V x,unsigned long n,int significant){
    n+=GUARD;
    x=magnitude(x);
    long scale=(long)n;
    if(significant) {
#ifdef USE_ARB
        if(arb_contains_zero(x))return NULL;
#endif
        scale+=2-(long)floor(exponent2(x)*0.3010299956639812);
    }
    V factor=integer_power(num(10),labs(scale));
    char *s=integer_string(scale<0?quot(x,factor):mul(x,factor));
    if(!s)return NULL;
    size_t len=strlen(s);
    char *result=(char*)malloc(n+1);
    if(!result)fatal("out of memory");
    if(significant && len>=n)memcpy(result,s,n);
    else if(len>=n)memcpy(result,s+len-n,n);
    else {memset(result,'0',n-len);memcpy(result+n-len,s,len);}
    result[n]=0;free(s);settle(result,n-GUARD);return result;
}
static char *repeat_digit(char digit,unsigned long n){
    char *s=(char*)malloc(n+1);if(!s)fatal("out of memory");
    memset(s,digit,n);s[n]=0;return s;
}
static V *vector(unsigned long n){
    V *v=(V*)calloc(n,sizeof(V));if(!v)fatal("out of memory");
    for(unsigned long i=0;i<n;i++)v[i]=num(0);
    return v;
}
static V negated(V x){return sub(num(0),x);}
static V zeta_value(unsigned long s){
#ifdef USE_ARB
    V z=slot();arb_zeta_ui(z,s,bits);return z;
#elif defined(USE_MPFR)
    V z=slot();mpfr_zeta_ui(z,s,MPFR_RNDN);return z;
#elif defined(USE_CLN)
    V z=slot();*z=zeta(s,fmt());return z;
#else
    /* Euler transformation of the alternating eta series. */
    V weight=shift(num(1),bits),choose=num(1),sum=num(0);
    size_t mark=used;
    for(long k=0;k<bits;k++){
        assign(weight,sub(weight,choose));
        V term=quot(weight,integer_power(num(k+1),s));
        assign(sum,k%2?sub(sum,term):add(sum,term));
        assign(choose,quot(mul(choose,num(bits-k)),num(k+1)));used=mark;
    }
    return quot(shift(sum,-bits),sub(num(1),shift(num(1),1-(long)s)));
#endif
}
static V catalan_value(void){
#ifdef USE_ARB
    V z=slot();arb_const_catalan(z,bits);return z;
#elif defined(USE_MPFR)
    V z=slot();mpfr_const_catalan(z,MPFR_RNDN);return z;
#elif defined(USE_CLN)
    V z=slot();*z=catalanconst(fmt());return z;
#else
    /* Central-binomial series for Catalan's constant. */
    V term=num(1),sum=num(1);size_t mark=used;
    for(long k=0;k<bits/2+4;k++){
        assign(term,quot(mul(term,num((2*k+1)*(k+1))),num(2*(2*k+3)*(2*k+3))));
        assign(sum,add(sum,term));used=mark;
    }
    return shift(add(mul(pi_value(),log_value(add(num(2),root(num(3))))),mul(num(3),sum)),-3);
#endif
}
static V harmonic_range(unsigned long m){
    unsigned long end=m*m+1;
#ifdef USE_ARB
    V a=num(m),b=num(end);arb_digamma(a,a,bits);arb_digamma(b,b,bits);return sub(b,a);
#elif defined(USE_MPFR)
    V a=num(m),b=num(end);mpfr_digamma(a,a,MPFR_RNDN);mpfr_digamma(b,b,MPFR_RNDN);return sub(b,a);
#else
    /* psi(end)-psi(m) via Euler-Maclaurin. Shift small arguments up
       so the least asymptotic term lies below working precision. */
    unsigned long start=m,limit=bits/4+8;
    V sum=num(0);size_t mark=used;
    while(start<end && start<limit){assign(sum,add(sum,quot(num(1),num(start++))));used=mark;}
    if(start==end)return sum;
    V a=num(start),b=num(end),aa=mul(a,a),bb=mul(b,b);
    assign(sum,add(sum,add(log_value(quot(b,a)),shift(sub(quot(num(1),a),quot(num(1),b)),-1))));
    V ap=quot(num(1),aa),bp=quot(num(1),bb);
    V *coef=(V*)calloc(bits+2,sizeof(V));if(!coef)fatal("out of memory");
    coef[1]=quot(num(1),num(12));
    for(long k=1;k<=bits;k++){
        if(k>1){
            V c=num(0);mark=used;
            for(long j=1;j<k;j++){assign(c,sub(c,mul(coef[j],coef[k-j])));used=mark;}
            coef[k]=quot(c,num(2*k+1));
        }
        mark=used;
        V term=mul(coef[k],sub(ap,bp));
        assign(sum,add(sum,term));
        if(exponent2(term)<-bits){free(coef);return sum;}
        V factor=num(2*k*(2*k+1));assign(ap,quot(mul(ap,factor),aa));assign(bp,quot(mul(bp,factor),bb));
        used=mark;
    }
    fatal("harmonic expansion did not converge");return NULL;
#endif
}
static V integral(void){
    /* Odd Taylor coefficients. Compose sin(u) twice using y'=u'cos(u).
       On |x|=2 the composed function is bounded by 2^28. */
    unsigned long count=bits/2+20;
    V *a=vector(count),*y=vector(count),*z=vector(count);
    size_t mark=used;assign(a[0],num(1));used=mark;
    for(unsigned long i=1;i<count;i++){assign(a[i],negated(quot(a[i-1],num(2*i*(2*i+1)))));used=mark;}
    for(int round=0;round<2;round++){
        assign(z[0],num(1));used=mark;
        for(unsigned long i=0;i<count;i++){
            assign(a[i],mul(a[i],num(2*i+1)));used=mark;
            if(i){
                assign(z[i],num(0));used=mark;
                for(unsigned long j=0;j<i;j++){assign(z[i],sub(z[i],mul(a[j],y[i-1-j])));used=mark;}
                assign(z[i],quot(z[i],num(2*i)));used=mark;
            }
            assign(y[i],num(0));used=mark;
            for(unsigned long j=0;j<=i;j++){assign(y[i],add(y[i],mul(a[j],z[i-j])));used=mark;}
            assign(y[i],quot(y[i],num(2*i+1)));used=mark;
        }
        V *tmp=a;a=y;y=tmp;
    }
    V sum=num(0);mark=used;
    for(unsigned long i=count;i--;){assign(sum,add(sum,quot(a[i],num(2*i+2))));used=mark;}
#ifdef USE_ARB
    arb_add_error_2exp_si(sum,28-2*(long)count);
#endif
    free(a);free(y);free(z);return sum;
}
static V matrix_entry(int id,unsigned long n){
    V *fib=vector(2*n);size_t mark=used;assign(fib[1],num(1));used=mark;
    for(unsigned long i=2;i<2*n;i++){assign(fib[i],add(fib[i-1],fib[i-2]));used=mark;}
    if(id==23){
        V top=num(1),bottom=num(1);mark=used;
        for(unsigned long i=1;i<=n-4;i++){assign(bottom,mul(bottom,fib[i]));used=mark;}
        for(unsigned long i=n-1;i<=2*n-6;i++){assign(top,mul(top,fib[i]));used=mark;}
        V r=quot(top,bottom);V x=shift(mul(r,r),-1);mark=used;
        for(unsigned long i=2*n-5;i<=2*n-2;i++){assign(x,mul(x,fib[i]));used=mark;}
        assign(x,mul(x,fib[2*n-4]));free(fib);return x;
    }
    V *rows=vector(n*(n+1));
#define CELL(i,j) rows[(i)*(n+1)+(j)]
    mark=used;
    for(unsigned long i=0;i<n;i++)for(unsigned long j=0;j<=n;j++){
        assign(CELL(i,j),j==n?num(i+1==n):add(num(i==j),quot(num(1),fib[i+j+1])));used=mark;
    }
    for(unsigned long k=0;k+1<n;k++)for(unsigned long i=k+1;i<n;i++){
        V factor=quot(CELL(i,k),CELL(k,k));size_t inner=used;
        for(unsigned long j=k+1;j<=n;j++){assign(CELL(i,j),sub(CELL(i,j),mul(factor,CELL(k,j))));used=inner;}
        used=mark;
    }
    V last=quot(CELL(n-1,n),CELL(n-1,n-1));
    V x=quot(sub(CELL(n-2,n),mul(CELL(n-2,n-1),last)),CELL(n-2,n-2));
    free(rows);free(fib);return x;
#undef CELL
}
static char *solve(int id,unsigned long n,int printed){
    V x=NULL;size_t mark;
    switch(id){
    case 1:x=sine(tangent(cosine(num(1))));break;
    case 2:x=root(quot(exp_value(num(1)),pi_value()));break;
    case 3:x=sine(integer_power(add(exp_value(num(1)),num(1)),3));break;
    case 4:x=exp_value(mul(pi_value(),root(num(2011))));break;
    case 5:x=exp_value(exp_value(exp_value(shift(num(1),-1))));break;
    case 6:x=atanh_value(quot(num(1),pi_value()));for(int i=0;i<3;i++)x=atanh_value(sub(num(1),x));break;
    case 7:x=integer_power(pi_value(),1000);break;
    case 8:{
        long target=bits;bits+=120680;
        V a=integer_power(num(6),46656),tau=shift(pi_value(),1);
        V reduced=sub(a,mul(integral_part(quot(a,tau)),tau));bits=target;
        x=sine(rounded(reduced));break;
    }
    case 9:x=sine(mul(num(10),arctan_value(tanh_value(quot(mul(pi_value(),root(num(2011))),num(3))))));break;
    case 10:return repeat_digit('0',n);
    case 11:x=add(tangent(root(num(2))),atanh_value(sine(num(1))));break;
    case 12:x=add(arcsin_value(exp_value(negated(num(2)))),asinh_value(exp_value(num(2))));break;
    case 13:x=shift(num(1),-1);mark=used;
        for(unsigned long k=0;k<n;k++){assign(x,quot(mul(num(3999),mul(x,sub(num(1),x))),num(1000)));used=mark;}break;
    case 14:{
        /* d=6-a_k=(5^k+3*3^k)/(6^k+5^k+3^k) lies in (0,1). Subtracting a tiny d
           from 6 would lose it to rounding, so truncate d itself. 10^n*d is
           not an integer, so the digits of 6-d are the nines' complement. */
        unsigned long k=(printed?n:100*n)+2;
        V a=integer_power(num(3),k),b=integer_power(num(5),k),c=integer_power(num(6),k);
        V d=quot(add(b,mul(num(3),a)),add(add(a,b),c));
        if(exponent2(d)<-4*(long)n)return repeat_digit('9',n); /* 0<d<10^-n */
        char *s=digits(d,n,0);
        if(s)for(unsigned long i=0;i<n;i++)s[i]='0'+'9'-s[i];
        return s;
    }
    case 15:x=harmonic_range(10*n);break;
    case 16:x=num(1);mark=used;
        for(unsigned long k=n;k;k--){assign(x,shift(add(mul(x,integer_power(quot(num(k),num(2*k+1)),3)),num(21*k-8)),-3));used=mark;}
        x=sub(quot(integer_power(pi_value(),2),num(6)),x);return digits(x,n,1);
    case 17:{V a=quot(integer_power(pi_value(),2),num(6)),b=zeta_value(3);
        x=add(sub(sub(mul(num(4),mul(a,b)),mul(num(4),a)),mul(num(2),b)),mul(num(2),zeta_value(5)));break;}
    case 18:x=catalan_value();break;
    case 19:x=num(0);mark=used;
        for(unsigned long k=1;k*k*k<(unsigned long)bits;k++){assign(x,add(x,quot(num(1),integer_power(num(7),k*k*k+1))));used=mark;}
#ifdef USE_ARB
        arb_add_error_2exp_si(x,-bits);
#endif
        break;
    case 20:{x=sine(quot(shift(pi_value(),1),num(17)));mark=used;
#ifdef USE_ARB
        for(unsigned long k=1;;k++){
            V inv=quot(num(1),x);if(k==n)return integer_string(inv);
            V a=integral_part(inv);
            if(!arb_is_exact(a))return NULL;
            assign(x,sub(inv,a));used=mark;
        }
#else
        /* An error in x grows with the square of the convergent's denominator q.
           Continue two quotients past the answer: a misread quotient makes one of
           the next two enormous, which fails the check. */
        char *result=NULL;double ratio=INFINITY,growth=0;
        for(unsigned long k=1;k<=n+2;k++){
            if(is_zero(x)){settled=0;return result;}
            V inv=quot(num(1),x),a=integral_part(inv);
            if(exponent2(a)<60){ratio=approximate(a)+1/ratio;growth+=2*log2(ratio);}
            else growth=INFINITY;
            if(growth+48>bits){settled=0;return result;}
            if(k==n)result=integer_string(a);
            assign(x,sub(inv,a));used=mark;
        }
        return result;
#endif
    }
    case 21:x=num(1);mark=used;
        for(long k=1;k<bits*8;k*=2){
            V y=exp_value(cosine(x));assign(x,sub(x,quot(sub(x,y),add(num(1),mul(y,sine(x))))));used=mark;
#ifdef USE_ARB
            arb_get_mid_arb(x,x);
#endif
        }
#ifdef USE_ARB
        /* On [1,2], d/dx (x-exp(cos x)) >= 1. The residual bounds
           distance to the unique root on this interval. */
        if(!arb_le(num(1),x)||!arb_le(x,num(2)))return NULL;
        V residual;residual=magnitude(sub(x,exp_value(cosine(x))));arb_add_error(x,residual);
#endif
        break;
    case 22:x=integral();break;
    case 23:case 24:return digits(matrix_entry(id,n),10,1);
    }
    return digits(x,n,0);
}
/* Digits only: no sign, space or suffix. Returns 0 for anything else. */
static long whole_number(const char *s){
    return *s&&strspn(s,"0123456789")==strlen(s)?strtol(s,NULL,10):0;
}
static char *answer(int id,unsigned long n,int printed){
    /* C23 and C24 print ten digits whatever the dimension. The C24 matrix
       is well conditioned (eigenvalues about 0.70 to 3.12 for n up to 300),
       so elimination loses only a few bits. */
    /* Each decimal digit takes log2(10)<3.322 bits. The rest covers the guard
       digits, rounding errors, and integer parts or cancellation in some problems. */
    bits=id>=23?100:id==20?(n*345+99)/100+100:
        (n*3322+999)/1000+64+(id==4?220:id==7?1700:id==9?320:id==13?2*n:id==16?6*n:0);
    char *last=NULL;
    for(;;){
        used=0;settled=1;char *s=solve(id,n,printed);
        /* Agreement settles an answer that really does continue in 0s or 9s,
           such as the exact integers in small C23 cases. */
        if(s&&(settled||(last&&!strcmp(last,s)))){free(last);return s;}
        free(last);last=s;bits+=bits/4+32;
    }
}
int main(int argc,char **argv){
    long count=1;const char *program=argv[0];
    if(argc>4&&!strcmp(argv[argc-2],"--iterations")){count=whole_number(argv[argc-1]);argc-=2;}
    long id=argc<3?0:whole_number(argv[1]+(*argv[1]=='C'||*argv[1]=='c'));
    long n=argc<3?0:whole_number(argv[2]);
    int printed=argc==4&&id==14&&!strcmp(argv[3],"--printed");
    if(id<1||id>24||n<1||n>10000000||count<1||count>10000000||argc!=3+printed||(id==23&&n<4)||(id==24&&n<2)){
        fprintf(stderr,"Usage: %s C01..C24 SIZE [--printed for C14] [--iterations COUNT]\n"
                "SIZE and COUNT are 1..10000000. SIZE is at least 4 for C23 and 2 for C24.\n",program);
        return 2;
    }
#ifdef USE_LIBBF
    bf_context_init(&context,resize,NULL);
#endif
    /* Repeats keep each library's cached constants, as a long-running program would. */
    while(--count)free(answer(id,n,printed));
    char *s=answer(id,n,printed);
    puts(s);free(s);release_pool();
#ifdef USE_MPFR
    mpfr_free_cache();
#endif
#ifdef USE_LIBBF
    bf_context_end(&context);
#endif
    return 0;
}
