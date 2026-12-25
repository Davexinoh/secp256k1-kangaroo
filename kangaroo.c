/* kangaroo.c — Pollard's Kangaroo for the interval ECDLP on secp256k1.
 *
 * Self-contained: no external bignum library. The field is implemented
 * directly over 4x64-bit limbs with the fast reduction that secp256k1's
 * prime p = 2^256 - 2^32 - 977 allows (2^256 == 0x1000003D1 mod p).
 *
 * Speed comes from the algorithm, not just from C: a whole herd of
 * kangaroos is advanced per step using ONE modular inversion (Montgomery's
 * batch-inversion trick) instead of one inversion per point-addition. The
 * tame herd is spread across the interval (van Oorschot-Wiener) so the
 * parallelism actually shortens the search, and the herd runs across all
 * CPU cores via pthreads.
 *
 * Given Q = k*G with k known to lie in [a, b], it recovers k. This is the
 * exact method used against the exposed-public-key Bitcoin puzzles.
 *
 * Build:  gcc -O3 -march=native -pthread -o kangaroo kangaroo.c
 * Test:   ./kangaroo --selftest
 * Demo:   ./kangaroo <bits> [herd] [threads] [seed]
 * Real:   ./kangaroo --pubkey <Qx_hex> <Qy_hex> <a_hex> <b_hex> [herd] [threads]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <pthread.h>

typedef unsigned __int128 u128;
typedef uint64_t fe[4];
typedef uint64_t sc[4];

static const uint64_t P[4] = {0xFFFFFFFEFFFFFC2FULL,0xFFFFFFFFFFFFFFFFULL,
                              0xFFFFFFFFFFFFFFFFULL,0xFFFFFFFFFFFFFFFFULL};
static const uint64_t PM2[4]={0xFFFFFFFEFFFFFC2DULL,0xFFFFFFFFFFFFFFFFULL,
                              0xFFFFFFFFFFFFFFFFULL,0xFFFFFFFFFFFFFFFFULL};
static const u128 CC = 0x1000003D1ULL;
static const uint64_t GX[4]={0x59F2815B16F81798ULL,0x029BFCDB2DCE28D9ULL,
                             0x55A06295CE870B07ULL,0x79BE667EF9DCBBACULL};
static const uint64_t GY[4]={0x9C47D08FFB10D4B8ULL,0xFD17B448A6855419ULL,
                             0x5DA4FBFC0E1108A8ULL,0x483ADA7726A3C465ULL};

/* ---- field ---- */
static int fe_geqP(const fe a){ for(int i=3;i>=0;i--){ if(a[i]!=P[i]) return a[i]>P[i]; } return 1; }
static void fe_subP(fe a){ u128 b=0; for(int i=0;i<4;i++){ u128 d=(u128)a[i]-P[i]-b; a[i]=(uint64_t)d; b=(d>>64)&1; } }
static void fe_addP(fe a){ u128 c=0; for(int i=0;i<4;i++){ c+=(u128)a[i]+P[i]; a[i]=(uint64_t)c; c>>=64; } }
static void fe_set(fe r,const fe a){ memcpy(r,a,32); }
static int  fe_eq(const fe a,const fe b){ return !memcmp(a,b,32); }
static int  fe_iszero(const fe a){ return !(a[0]|a[1]|a[2]|a[3]); }
static void fe_add(fe r,const fe a,const fe b){
    u128 c=0; for(int i=0;i<4;i++){ c+=(u128)a[i]+b[i]; r[i]=(uint64_t)c; c>>=64; }
    if(c){ u128 d=(u128)r[0]+CC; r[0]=(uint64_t)d; d>>=64; d+=r[1]; r[1]=(uint64_t)d; d>>=64;
           d+=r[2]; r[2]=(uint64_t)d; d>>=64; d+=r[3]; r[3]=(uint64_t)d; }
    if(fe_geqP(r)) fe_subP(r);
}
static void fe_sub(fe r,const fe a,const fe b){
    u128 br=0; for(int i=0;i<4;i++){ u128 d=(u128)a[i]-b[i]-br; r[i]=(uint64_t)d; br=(d>>64)&1; }
    if(br) fe_addP(r);
}
static void fe_reduce512(fe r,const uint64_t t[8]){
    uint64_t m[5]; u128 acc=0;
    for(int i=0;i<4;i++){ acc+=(u128)t[4+i]*CC; m[i]=(uint64_t)acc; acc>>=64; } m[4]=(uint64_t)acc;
    uint64_t s[5]; u128 c=0;
    for(int i=0;i<4;i++){ c+=(u128)t[i]+m[i]; s[i]=(uint64_t)c; c>>=64; } c+=m[4]; s[4]=(uint64_t)c;
    u128 d=(u128)s[4]*CC;
    d+=s[0]; r[0]=(uint64_t)d; d>>=64; d+=s[1]; r[1]=(uint64_t)d; d>>=64;
    d+=s[2]; r[2]=(uint64_t)d; d>>=64; d+=s[3]; r[3]=(uint64_t)d; d>>=64;
    if(d){ u128 e=(u128)r[0]+(uint64_t)(d*CC); r[0]=(uint64_t)e; e>>=64; e+=r[1]; r[1]=(uint64_t)e; e>>=64;
           e+=r[2]; r[2]=(uint64_t)e; e>>=64; e+=r[3]; r[3]=(uint64_t)e; }
    if(fe_geqP(r)) fe_subP(r); if(fe_geqP(r)) fe_subP(r);
}
static void fe_mul(fe r,const fe a,const fe b){
    uint64_t t[8]; memset(t,0,sizeof t);
    for(int i=0;i<4;i++){ u128 c=0;
        for(int j=0;j<4;j++){ u128 s=(u128)a[i]*b[j]+t[i+j]+c; t[i+j]=(uint64_t)s; c=s>>64; }
        t[i+4]+=(uint64_t)c; }
    fe_reduce512(r,t);
}
static void fe_sqr(fe r,const fe a){ fe_mul(r,a,a); }
static void fe_pow(fe r,const fe a,const uint64_t e[4]){
    fe x; fe_set(x,a); fe res={1,0,0,0};
    for(int i=0;i<4;i++) for(int b=0;b<64;b++){ if((e[i]>>b)&1) fe_mul(res,res,x); fe_sqr(x,x); }
    fe_set(r,res);
}
static void fe_inv(fe r,const fe a){ fe_pow(r,a,PM2); }

/* ---- affine points (setup only) ---- */
typedef struct { fe x,y; int inf; } pt;
static void pt_dbl(pt*r,const pt*a){
    if(a->inf){ r->inf=1; return; }
    fe m,t,t2; fe_add(t,a->y,a->y); fe_inv(t,t);
    fe_sqr(t2,a->x); fe_add(m,t2,t2); fe_add(m,m,t2); fe_mul(m,m,t);
    fe_sqr(t2,m); fe_sub(t2,t2,a->x); fe_sub(t2,t2,a->x); fe rx; fe_set(rx,t2);
    fe_sub(t,a->x,rx); fe_mul(t,t,m); fe_sub(t,t,a->y);
    fe_set(r->x,rx); fe_set(r->y,t); r->inf=0;
}
static void pt_add(pt*r,const pt*a,const pt*b){
    if(a->inf){ *r=*b; return; } if(b->inf){ *r=*a; return; }
    if(fe_eq(a->x,b->x)){ fe s; fe_add(s,a->y,b->y); if(fe_iszero(s)){ r->inf=1; return; } pt_dbl(r,a); return; }
    fe m,t; fe_sub(t,b->x,a->x); fe_inv(t,t); fe_sub(m,b->y,a->y); fe_mul(m,m,t);
    fe rx; fe_sqr(rx,m); fe_sub(rx,rx,a->x); fe_sub(rx,rx,b->x);
    fe_sub(t,a->x,rx); fe_mul(t,t,m); fe_sub(t,t,a->y);
    fe_set(r->x,rx); fe_set(r->y,t); r->inf=0;
}
static void pt_neg(pt*r,const pt*a){ *r=*a; fe z={0,0,0,0}; fe_sub(r->y,z,a->y); }
static int on_curve(const pt*Q){ /* y^2 == x^3 + 7 (mod p) */
    fe l,r,t; fe_sqr(l,Q->y); fe_sqr(r,Q->x); fe_mul(r,r,Q->x);
    fe seven={7,0,0,0}; fe_add(r,r,seven); (void)t; return fe_eq(l,r); }
static void scalar_mul(pt*r,const sc k,const pt*Pin){
    pt R; R.inf=1; pt A=*Pin;
    for(int i=0;i<4;i++) for(int b=0;b<64;b++){ if((k[i]>>b)&1) pt_add(&R,&R,&A); pt_dbl(&A,&A); }
    *r=R;
}

/* ---- scalars ---- */
static void sc_set(sc r,const sc a){ memcpy(r,a,32); }
static void sc_zero(sc r){ memset(r,0,32); }
static void sc_setbit(sc r,int b){ r[b/64]|=1ULL<<(b%64); }
static void sc_addu(sc r,uint64_t v){ u128 c=(u128)r[0]+v; r[0]=(uint64_t)c; c>>=64;
    for(int i=1;i<4&&c;i++){ c+=r[i]; r[i]=(uint64_t)c; c>>=64; } }
static void sc_add(sc r,const sc a,const sc b){ u128 c=0; for(int i=0;i<4;i++){ c+=(u128)a[i]+b[i]; r[i]=(uint64_t)c; c>>=64; } }
static void sc_sub(sc r,const sc a,const sc b){ u128 br=0; for(int i=0;i<4;i++){ u128 d=(u128)a[i]-b[i]-br; r[i]=(uint64_t)d; br=(d>>64)&1; } }
static int  sc_bitlen(const sc a){ for(int i=255;i>=0;i--) if((a[i/64]>>(i%64))&1) return i+1; return 0; }
static int  sc_cmp(const sc a,const sc b){ for(int i=3;i>=0;i--){ if(a[i]!=b[i]) return a[i]<b[i]?-1:1; } return 0; }
static void rand_below_r(sc r,int wbits,unsigned*seed){ sc_zero(r); for(int i=0;i<wbits;i++) if(rand_r(seed)&1) r[i/64]|=1ULL<<(i%64); }
static int  hex2sc(sc r,const char*h){ sc_zero(r); if(h[0]=='0'&&(h[1]=='x'||h[1]=='X')) h+=2;
    int n=(int)strlen(h); if(n>64) return 0;
    for(int i=0;i<n;i++){ char c=h[n-1-i]; int v = c<='9'?c-'0':((c|32)-'a'+10); if(v<0||v>15) return 0; r[(i*4)/64]|=((uint64_t)v)<<((i*4)%64); } return 1; }

static void print_fe(const char*l,const fe a){ printf("%s",l); for(int i=3;i>=0;i--) printf("%016llx",(unsigned long long)a[i]); printf("\n"); }
static void print_sc(const char*l,const sc a){ printf("%s0x",l); int st=3; while(st>0&&a[st]==0) st--; printf("%llx",(unsigned long long)a[st]); for(int i=st-1;i>=0;i--) printf("%016llx",(unsigned long long)a[i]); printf("\n"); }

static int selftest(void){
    fe A={0x4444444444444444ULL,0x3333333333333333ULL,0x2222222222222222ULL,0x1111111111111111ULL};
    fe B={0xccddeeff01234567ULL,0x445566778899aabbULL,0xfeedface00112233ULL,0xdeadbeefcafebabeULL};
    fe r; int ok=1;
    fe eADD={0x11223343456789abULL,0x778899aabbccddefULL,0x21101cf022334455ULL,0xefbed000dc0fcbd0ULL};
    fe eMUL={0xa04841f55cf22069ULL,0x5f7ec916ac3c6eafULL,0x821fad19f9cbfbf6ULL,0x0390fbc2dce7d6e3ULL};
    fe eINV={0xc3b059e2a496d9f1ULL,0x81e41dd10a6eefeeULL,0x71dbf69767c629e3ULL,0x524363cf9e6d3597ULL};
    fe eKGX={0xe0db824dcb001be5ULL,0xf86d28e26b179070ULL,0x3979287cf2399fe7ULL,0x98defee6761252a8ULL};
    fe_add(r,A,B); if(!fe_eq(r,eADD)){ ok=0; print_fe("ADD got ",r);}
    fe_mul(r,A,B); if(!fe_eq(r,eMUL)){ ok=0; print_fe("MUL got ",r);}
    fe_inv(r,A);   if(!fe_eq(r,eINV)){ ok=0; print_fe("INV got ",r);}
    pt G; fe_set(G.x,GX); fe_set(G.y,GY); G.inf=0; sc k={0xA1B2C3D4E5F60718ULL,0,0,0}; pt KP; scalar_mul(&KP,k,&G);
    if(!fe_eq(KP.x,eKGX)){ ok=0; print_fe("KGX got ",KP.x);}
    fe iv; fe_inv(iv,B); fe_mul(r,iv,B); fe one={1,0,0,0}; if(!fe_eq(r,one)){ ok=0; printf("inv roundtrip FAIL\n"); }
    printf("selftest: %s\n", ok?"ALL VECTORS PASS":"FAIL"); return ok?0:1;
}

/* ---- DP hash table (shared across threads) ---- */
typedef struct { fe x; sc dist; uint8_t used, type; } entry;
static entry *TBL; static uint64_t TMASK; static uint64_t g_used=0;
static void tbl_init(int bits){ uint64_t n=1ULL<<bits; TBL=calloc(n,sizeof(entry)); TMASK=n-1; }
static int tbl_handle(const fe x,const sc dist,uint8_t type,sc ksol){
    uint64_t h=(x[0]*0x9E3779B97F4A7C15ULL ^ x[1]) & TMASK;
    for(int probes=0; ; probes++){ entry*e=&TBL[h];
        if(!e->used){ fe_set(e->x,x); sc_set(e->dist,dist); e->used=1; e->type=type; g_used++; return 0; }
        if(fe_eq(e->x,x)){
            if(e->type!=type){ if(type==1) sc_sub(ksol,e->dist,dist); else sc_sub(ksol,dist,e->dist); return 1; }
            return 2;
        }
        if(probes >= 4096) return 3;   /* table overloaded/full — bail instead of looping forever */
        h=(h+1)&TMASK;
    }
}

/* ---- shared solver state ---- */
static pt G;
static pt *Jp; static uint64_t *jd; static int JB;
static uint64_t dpmask; static int Wbits;
static pt Qp;                 /* target shifted into [0,W): Q' = Q - a*G  */
static pt *PT; static sc *D; static uint8_t *TY;
static pthread_mutex_t MTX = PTHREAD_MUTEX_INITIALIZER;
static volatile int g_solved = 0;
static volatile int g_full = 0;
static sc g_ksol;
static uint64_t g_maxsteps;
static _Atomic unsigned long long g_steps = 0;

typedef struct { int start, count; unsigned seed; } targ;

static void reseed(int i, unsigned*seed, uint64_t stepmix){
    if(TY[i]==0){ sc s; rand_below_r(s,Wbits,seed); scalar_mul(&PT[i],s,&G); sc_set(D[i],s); }
    else { sc off; sc_zero(off); off[0]=((uint64_t)rand_r(seed)<<1)^stepmix; off[0]&=0xfffff;
           pt O; scalar_mul(&O,off,&G); pt_add(&PT[i],&Qp,&O); sc_set(D[i],off); }
}

static void* worker(void*p){
    targ*t=(targ*)p; int s=t->start, c=t->count; unsigned seed=t->seed;
    fe *den=malloc(sizeof(fe)*c), *pre=malloc(sizeof(fe)*c); int *ji=malloc(sizeof(int)*c);
    uint64_t local=0, lim=g_maxsteps;
    while(!g_solved && !g_full && local<lim){
        for(int j=0;j<c;j++){ int i=s+j; int idx=(int)(PT[i].x[0]%JB); ji[j]=idx;
            fe_sub(den[j],Jp[idx].x,PT[i].x); if(fe_iszero(den[j])) den[j][0]=1; }
        fe acc={1,0,0,0};
        for(int j=0;j<c;j++){ fe_set(pre[j],acc); fe_mul(acc,acc,den[j]); }
        fe invacc; fe_inv(invacc,acc);
        for(int j=c-1;j>=0;j--){ int i=s+j;
            fe di; fe_mul(di,invacc,pre[j]); fe_mul(invacc,invacc,den[j]);
            int idx=ji[j]; fe m,tt,rx;
            fe_sub(m,Jp[idx].y,PT[i].y); fe_mul(m,m,di);
            fe_sqr(rx,m); fe_sub(rx,rx,PT[i].x); fe_sub(rx,rx,Jp[idx].x);
            fe_sub(tt,PT[i].x,rx); fe_mul(tt,tt,m); fe_sub(tt,tt,PT[i].y);
            fe_set(PT[i].x,rx); fe_set(PT[i].y,tt);
            sc_addu(D[i],jd[idx]);
            if((PT[i].x[0]&dpmask)==0){
                pthread_mutex_lock(&MTX);
                sc ksol; int r = (g_solved||g_full) ? -1 : tbl_handle(PT[i].x,D[i],TY[i],ksol);
                if(r==1){ sc_set(g_ksol,ksol); g_solved=1; }
                else if(r==3){ g_full=1; }
                pthread_mutex_unlock(&MTX);
                if(r==2) reseed(i,&seed,local+i);
            }
        }
        local += c;
    }
    g_steps += local;
    free(den); free(pre); free(ji); return NULL;
}

/* run the herd against the already-shifted target Qp over [0, 2^Wbits); returns k' in ksol */
static int solve(int K, int nthreads){
    int sqb=(Wbits+1)/2; JB=sqb+2; if(JB>62)JB=62;
    Jp=malloc(sizeof(pt)*JB); jd=malloc(sizeof(uint64_t)*JB);
    for(int i=0;i<JB;i++){ sc s; sc_zero(s); sc_setbit(s,i); scalar_mul(&Jp[i],s,&G); jd[i]=1ULL<<i; }
    int dpbits=sqb-9; if(dpbits<1)dpbits=1; dpmask=(1ULL<<dpbits)-1;
    tbl_init(24);
    g_maxsteps=(uint64_t)60*(1ULL<<sqb)+2000000;

    int Nt=K/2, q=0; while((1<<q)<Nt) q++; int spb=Wbits-q; if(spb<1)spb=1;
    PT=malloc(sizeof(pt)*K); D=malloc(sizeof(sc)*K); TY=malloc(K);
    for(int i=0;i<K;i++){
        if((i&1)==0){ int rnk=i/2; sc s; sc_zero(s);           /* tame, spread across interval */
            for(int b=0;(rnk>>b);b++) if((rnk>>b)&1) sc_setbit(s,spb+b);
            scalar_mul(&PT[i],s,&G); sc_set(D[i],s); TY[i]=0; }
        else { int rnk=i/2; sc off; sc_zero(off); off[0]=(uint64_t)rnk*2+1;  /* wild near Q' */
            pt O; scalar_mul(&O,off,&G); pt_add(&PT[i],&Qp,&O); sc_set(D[i],off); TY[i]=1; }
    }
    g_solved=0; g_full=0; g_used=0; g_steps=0;
    pthread_t th[64]; targ ta[64]; if(nthreads>64)nthreads=64;
    int chunk=K/nthreads;
    for(int t=0;t<nthreads;t++){ ta[t].start=t*chunk; ta[t].count=(t==nthreads-1)?(K-t*chunk):chunk; ta[t].seed=0x1234u+t*2654435761u;
        pthread_create(&th[t],NULL,worker,&ta[t]); }
    for(int t=0;t<nthreads;t++) pthread_join(th[t],NULL);
    return g_solved;
}

int main(int argc,char**argv){
    if(argc>=2 && !strcmp(argv[1],"--selftest")) return selftest();
    fe_set(G.x,GX); fe_set(G.y,GY); G.inf=0;
    if(selftest()){ printf("field selftest failed\n"); return 1; }

    if(argc>=2 && !strcmp(argv[1],"--pubkey")){
        if(argc<6){ printf("usage: --pubkey <Qx> <Qy> <a> <b> [herd] [threads]\n"); return 1; }
        pt Q; sc aa,bb; Q.inf=0;
        if(!hex2sc(Q.x,argv[2])||!hex2sc(Q.y,argv[3])||!hex2sc(aa,argv[4])||!hex2sc(bb,argv[5])){ printf("bad hex\n"); return 1; }
        if(!on_curve(&Q)){ printf("error: (Qx,Qy) is not a point on secp256k1 — check the public key\n"); return 1; }
        if(sc_cmp(aa,bb)>=0){ printf("error: need a < b (lower bound must be below upper bound)\n"); return 1; }
        int K=(argc>=7)?atoi(argv[6]):1024, nth=(argc>=8)?atoi(argv[7]):2;
        sc W; sc_sub(W,bb,aa); Wbits=sc_bitlen(W);
        pt aG; scalar_mul(&aG,aa,&G); pt_neg(&aG,&aG); pt_add(&Qp,&Q,&aG);   /* Q' = Q - a*G */
        printf("[pubkey mode] interval width ~2^%d, herd=%d, threads=%d\n",Wbits,K,nth);
        struct timespec t0; clock_gettime(CLOCK_MONOTONIC,&t0);
        int ok=solve(K,nth);
        struct timespec t1; clock_gettime(CLOCK_MONOTONIC,&t1);
        double dt=(t1.tv_sec-t0.tv_sec)+(t1.tv_nsec-t0.tv_nsec)/1e9;
        if(ok){ sc kfull; sc_add(kfull,aa,g_ksol);
            pt chk; scalar_mul(&chk,kfull,&G); int good=fe_eq(chk.x,Q.x)&&fe_eq(chk.y,Q.y);
            print_sc("recovered k = ",kfull);
            printf("verify k*G==Q: %s   %.2fs  %.2f Msteps/s\n", good?"YES":"NO", dt, (double)g_steps/dt/1e6);
        } else if(g_full) printf("stopped: distinguished-point table full — enlarge it (tbl_init bits) or raise dp bits (%.2fs)\n", dt);
        else printf("NOT FOUND (%.2fs, %.2f Msteps/s) — widen budget or herd\n", dt, (double)g_steps/dt/1e6);
        return 0;
    }

    /* planted-key demo mode */
    int bits=(argc>=2)?atoi(argv[1]):44;
    int K=(argc>=3)?atoi(argv[2]):1024, nth=(argc>=4)?atoi(argv[3]):2;
    srand(argc>=5?atoi(argv[4]):12345);
    Wbits=bits-1;
    sc a; sc_zero(a); sc_setbit(a,Wbits);
    unsigned pseed=argc>=5?atoi(argv[4]):12345;
    sc kp; rand_below_r(kp,Wbits,&pseed); sc ktrue; sc_add(ktrue,a,kp);
    scalar_mul(&Qp,kp,&G);
    struct timespec t0; clock_gettime(CLOCK_MONOTONIC,&t0);
    int ok=solve(K,nth);
    struct timespec t1; clock_gettime(CLOCK_MONOTONIC,&t1);
    double dt=(t1.tv_sec-t0.tv_sec)+(t1.tv_nsec-t0.tv_nsec)/1e9;
    if(ok){ sc kfull; sc_add(kfull,a,g_ksol);
        pt chk; scalar_mul(&chk,kfull,&G); pt aG,Qf; scalar_mul(&aG,a,&G); pt_add(&Qf,&aG,&Qp);
        int good=fe_eq(chk.x,Qf.x);
        printf("%d-bit  %s  steps=%llu herd=%d threads=%d %.2fs %.2f Msteps/s\n", bits, good?"VERIFIED":"MISMATCH",
            (unsigned long long)g_steps,K,nth,dt,(double)g_steps/dt/1e6);
        print_sc("  k    = ",kfull); if(!good) print_sc("  true = ",ktrue);
    } else if(g_full) printf("%d-bit  stopped: DP table full — enlarge it or raise dp bits (%.2fs)\n",bits,dt);
    else printf("%d-bit  NOT FOUND in %llu steps (%.2fs, %.2f Msteps/s)\n",bits,(unsigned long long)g_steps,dt,(double)g_steps/dt/1e6);
    return 0;
}
