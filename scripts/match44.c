/* match44.c — search 4+4 and 4-pair line-sum patterns among 3x3 distinct squares.
 * gcc -O3 -march=native -fopenmp -o match44 match44.c -lm
 * ./match44 [R] [seconds] [type-or-all]
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <inttypes.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef int64_t i64;
typedef __int128 i128;

static double wall(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec*1e-9;
}

static int isqrt_ok(i64 n, int *out) {
    if (n <= 0) return 0;
    i64 r = (i64)llround(sqrt((double)n));
    if (r*r > n) { while (r*r > n) r--; }
    else { while ((r+1)*(r+1) <= n) r++; }
    if (r*r != n) return 0;
    *out = (int)r;
    return 1;
}

#define MAXR 4000
#define MAXH 20000
#define MAXD 8
#define MAXF 8

typedef struct { int dest; int nterm; int src[6]; int coef[6]; } Formula;
typedef struct {
    const char *name;
    int kind; /* 0=A, 1=B */
    int nfree, freei[MAXF];
    int nform;
    Formula form[8];
    /* A: two groups of 4 line indices 0..7 = R1 R2 R3 C1 C2 C3 D1 D2 */
    int g1[4], g2[4];
    /* B: 4 pairs */
    int pa[4], pb[4];
} Type;

/* line cell indices */
static const int LC[8][3] = {
    {0,1,2},{3,4,5},{6,7,8},{0,3,6},{1,4,7},{2,5,8},{0,4,8},{2,4,6}
};

static Type TYPES[16];
static int NTYPES=0;

static void add_form(Type *t, int dest, int n, ...) {
    Formula *f=&t->form[t->nform++];
    f->dest=dest; f->nterm=n;
    va_list ap; /* we'll avoid va — fill manually instead */
    (void)ap; (void)n;
}
/* easier: a helper macro-like function */
static void Fset(Formula *f, int dest, int n, int *s, int *c) {
    f->dest=dest; f->nterm=n;
    for (int i=0;i<n;i++){ f->src[i]=s[i]; f->coef[i]=c[i]; }
}

#define SETF(tp, dst, ...) do { \
    int _s[] = { __VA_ARGS__ }; \
    int _n = (int)(sizeof(_s)/sizeof(_s[0])/2); \
    Formula *_f=&(tp)->form[(tp)->nform++]; \
    _f->dest=(dst); _f->nterm=_n; \
    for (int _i=0;_i<_n;_i++){ _f->src[_i]=_s[2*_i]; _f->coef[_i]=_s[2*_i+1]; } \
} while(0)

static void init_types(void) {
    Type *t;
    /* A05 e,c,a,b  g=2e-c i=2e-a f=a-c+e h=a+c-e d=b+2c-2e */
    t=&TYPES[NTYPES++]; memset(t,0,sizeof(*t));
    t->name="A05"; t->kind=0;
    t->nfree=4; t->freei[0]=4; t->freei[1]=2; t->freei[2]=0; t->freei[3]=1;
    SETF(t,6, 4,2, 2,-1);
    SETF(t,8, 4,2, 0,-1);
    SETF(t,5, 0,1, 2,-1, 4,1);
    SETF(t,7, 0,1, 2,1, 4,-1);
    SETF(t,3, 1,1, 2,2, 4,-2);
    t->g1[0]=3;t->g1[1]=4;t->g1[2]=0;t->g1[3]=1; /* C1 C2 R1 R2 */
    t->g2[0]=5;t->g2[1]=6;t->g2[2]=7;t->g2[3]=2; /* C3 D1 D2 R3 */

    /* A06 b,g,c,a */
    t=&TYPES[NTYPES++]; memset(t,0,sizeof(*t));
    t->name="A06"; t->kind=0;
    t->nfree=4; t->freei[0]=1; t->freei[1]=6; t->freei[2]=2; t->freei[3]=0;
    SETF(t,5, 1,-1, 6,2);
    SETF(t,3, 1,1, 2,1, 6,-1);
    SETF(t,4, 0,-1, 1,-1, 2,1, 6,2);
    SETF(t,7, 0,2, 1,1, 6,-2);
    SETF(t,8, 0,-1, 2,1, 6,1);
    t->g1[0]=3;t->g1[1]=4;t->g1[2]=0;t->g1[3]=2;
    t->g2[0]=5;t->g2[1]=6;t->g2[2]=7;t->g2[3]=1;

    /* A08 c,h,a,e */
    t=&TYPES[NTYPES++]; memset(t,0,sizeof(*t));
    t->name="A08"; t->kind=0;
    t->nfree=4; t->freei[0]=2; t->freei[1]=7; t->freei[2]=0; t->freei[3]=4;
    SETF(t,3, 2,2, 7,-1);
    SETF(t,5, 0,2, 7,-1);
    SETF(t,6, 0,2, 2,1, 7,-2);
    SETF(t,8, 0,1, 2,2, 7,-2);
    SETF(t,1, 0,2, 2,2, 7,-3);
    t->g1[0]=3;t->g1[1]=5;t->g1[2]=0;t->g1[3]=2;
    t->g2[0]=4;t->g2[1]=6;t->g2[2]=7;t->g2[3]=1;

    /* B00 a,e,d,f,g */
    t=&TYPES[NTYPES++]; memset(t,0,sizeof(*t));
    t->name="B00"; t->kind=1;
    t->nfree=5; t->freei[0]=0; t->freei[1]=4; t->freei[2]=3; t->freei[3]=5; t->freei[4]=6;
    SETF(t,7, 0,2, 3,1, 4,-2);
    SETF(t,2, 0,1, 4,1, 5,-1);
    SETF(t,1, 0,-1, 4,1, 6,1);
    SETF(t,8, 0,-2, 4,3, 5,1, 6,-1);
    t->pa[0]=3;t->pb[0]=4; t->pa[1]=5;t->pb[1]=6; t->pa[2]=7;t->pb[2]=0; t->pa[3]=1;t->pb[3]=2;

    /* B01 a,c,e,d,h */
    t=&TYPES[NTYPES++]; memset(t,0,sizeof(*t));
    t->name="B01"; t->kind=1;
    t->nfree=5; t->freei[0]=0; t->freei[1]=2; t->freei[2]=4; t->freei[3]=3; t->freei[4]=7;
    SETF(t,5, 0,1, 2,-1, 4,1);
    SETF(t,6, 0,1, 2,-2, 3,1, 4,1);
    SETF(t,1, 0,2, 2,-2, 3,2, 7,-1);
    SETF(t,8, 0,2, 2,1, 3,1, 4,-1, 7,-2);
    t->pa[0]=3;t->pb[0]=4; t->pa[1]=5;t->pb[1]=0; t->pa[2]=7;t->pb[2]=1; t->pa[3]=2;t->pb[3]=6;

    /* B03 a,b,f,c,h */
    t=&TYPES[NTYPES++]; memset(t,0,sizeof(*t));
    t->name="B03"; t->kind=1;
    t->nfree=5; t->freei[0]=0; t->freei[1]=1; t->freei[2]=5; t->freei[3]=2; t->freei[4]=7;
    SETF(t,3, 0,2, 1,1, 5,-2);
    SETF(t,8, 0,1, 1,1, 5,-1);
    SETF(t,4, 0,1, 1,1, 2,-1, 5,-1, 7,1);
    SETF(t,6, 0,-2, 1,1, 2,-1, 5,1, 7,2);
    t->pa[0]=3;t->pb[0]=4; t->pa[1]=5;t->pb[1]=0; t->pa[2]=6;t->pb[2]=1; t->pa[3]=7;t->pb[3]=2;

    /* B04 a,b,h,g,c */
    t=&TYPES[NTYPES++]; memset(t,0,sizeof(*t));
    t->name="B04"; t->kind=1;
    t->nfree=5; t->freei[0]=0; t->freei[1]=1; t->freei[2]=7; t->freei[3]=6; t->freei[4]=2;
    SETF(t,3, 0,-2, 1,1, 7,2);
    SETF(t,4, 0,-1, 6,1, 7,1);
    SETF(t,5, 0,2, 1,-1, 2,1, 6,1, 7,-2);
    SETF(t,8, 0,-1, 1,2, 2,-1, 6,-1, 7,2);
    t->pa[0]=3;t->pb[0]=4; t->pa[1]=5;t->pb[1]=0; t->pa[2]=6;t->pb[2]=2; t->pa[3]=7;t->pb[3]=1;

    /* B06 b,e,i,a,f  — h=-b+2e, d=-b+2i, c=-b+e+i, g=-a+b+3e-2i */
    t=&TYPES[NTYPES++]; memset(t,0,sizeof(*t));
    t->name="B06"; t->kind=1;
    t->nfree=5; t->freei[0]=1; t->freei[1]=4; t->freei[2]=8; t->freei[3]=0; t->freei[4]=5;
    SETF(t,7, 1,-1, 4,2);
    SETF(t,3, 1,-1, 8,2);
    SETF(t,2, 1,-1, 4,1, 8,1);
    SETF(t,6, 0,-1, 1,1, 4,3, 8,-2);
    t->pa[0]=3;t->pb[0]=4; t->pa[1]=5;t->pb[1]=1; t->pa[2]=6;t->pb[2]=0; t->pa[3]=7;t->pb[3]=2;

    /* B07 e,h,a,c,f  — b=2e-h, d=-2a+2e+h, g=a+e-h, i=-2a-c+3e+h */
    t=&TYPES[NTYPES++]; memset(t,0,sizeof(*t));
    t->name="B07"; t->kind=1;
    t->nfree=5; t->freei[0]=4; t->freei[1]=7; t->freei[2]=0; t->freei[3]=2; t->freei[4]=5;
    SETF(t,1, 4,2, 7,-1);
    SETF(t,3, 0,-2, 4,2, 7,1);
    SETF(t,6, 0,1, 4,1, 7,-1);
    SETF(t,8, 0,-2, 2,-1, 4,3, 7,1);
    t->pa[0]=3;t->pb[0]=4; t->pa[1]=5;t->pb[1]=1; t->pa[2]=6;t->pb[2]=2; t->pa[3]=7;t->pb[3]=0;

    /* B08 a,c,d,h,e  — b=2a-2c+2d-h, f=2a+2c-d-2h, g=2a+c-2h, i=a-2c+2d ; e is free last */
    t=&TYPES[NTYPES++]; memset(t,0,sizeof(*t));
    t->name="B08"; t->kind=1;
    t->nfree=5; t->freei[0]=0; t->freei[1]=2; t->freei[2]=3; t->freei[3]=7; t->freei[4]=4;
    SETF(t,1, 0,2, 2,-2, 3,2, 7,-1);
    SETF(t,5, 0,2, 2,2, 3,-1, 7,-2);
    SETF(t,6, 0,2, 2,1, 7,-2);
    SETF(t,8, 0,1, 2,-2, 3,2);
    t->pa[0]=3;t->pb[0]=5; t->pa[1]=4;t->pb[1]=6; t->pa[2]=7;t->pb[2]=1; t->pa[3]=0;t->pb[3]=2;

    /* B09 e,f,a,c,b  — d=2e-f, i=-a+2e, h=a+c-e, g=-2a+c+2f */
    t=&TYPES[NTYPES++]; memset(t,0,sizeof(*t));
    t->name="B09"; t->kind=1;
    t->nfree=5; t->freei[0]=4; t->freei[1]=5; t->freei[2]=0; t->freei[3]=2; t->freei[4]=1;
    SETF(t,3, 4,2, 5,-1);
    SETF(t,8, 0,-1, 4,2);
    SETF(t,7, 0,1, 2,1, 4,-1);
    SETF(t,6, 0,-2, 2,1, 5,2);
    t->pa[0]=3;t->pb[0]=5; t->pa[1]=4;t->pb[1]=0; t->pa[2]=6;t->pb[2]=1; t->pa[3]=7;t->pb[3]=2;

    /* B11 e,b,d,c,a  — f=-d+2e, h=-b+2e, i=b+c-e, g=-a+b+2c-2d+e */
    t=&TYPES[NTYPES++]; memset(t,0,sizeof(*t));
    t->name="B11"; t->kind=1;
    t->nfree=5; t->freei[0]=4; t->freei[1]=1; t->freei[2]=3; t->freei[3]=2; t->freei[4]=0;
    SETF(t,5, 3,-1, 4,2);
    SETF(t,7, 1,-1, 4,2);
    SETF(t,8, 1,1, 2,1, 4,-1);
    SETF(t,6, 0,-1, 1,1, 2,2, 3,-2, 4,1);
    t->pa[0]=3;t->pb[0]=5; t->pa[1]=4;t->pb[1]=1; t->pa[2]=6;t->pb[2]=0; t->pa[3]=7;t->pb[3]=2;

    /* B17 b,c,g,f,a,e  — d=b+c-g, h=c+f-g, i=-a+c+g */
    t=&TYPES[NTYPES++]; memset(t,0,sizeof(*t));
    t->name="B17"; t->kind=1;
    t->nfree=6; t->freei[0]=1; t->freei[1]=2; t->freei[2]=6; t->freei[3]=5; t->freei[4]=0; t->freei[5]=4;
    SETF(t,3, 1,1, 2,1, 6,-1);
    SETF(t,7, 2,1, 5,1, 6,-1);
    SETF(t,8, 0,-1, 2,1, 6,1);
    t->pa[0]=3;t->pb[0]=0; t->pa[1]=4;t->pb[1]=1; t->pa[2]=5;t->pb[2]=2; t->pa[3]=6;t->pb[3]=7;

    /* B18 b,c,g,i,f,h  — d=b+c-g, a=c+g-i, e=-b+g+i */
    t=&TYPES[NTYPES++]; memset(t,0,sizeof(*t));
    t->name="B18"; t->kind=1;
    t->nfree=6; t->freei[0]=1; t->freei[1]=2; t->freei[2]=6; t->freei[3]=8; t->freei[4]=5; t->freei[5]=7;
    SETF(t,3, 1,1, 2,1, 6,-1);
    SETF(t,0, 2,1, 6,1, 8,-1);
    SETF(t,4, 1,-1, 6,1, 8,1);
    t->pa[0]=3;t->pb[0]=0; t->pa[1]=4;t->pb[1]=2; t->pa[2]=5;t->pb[2]=1; t->pa[3]=6;t->pb[3]=7;
}

static i64 sqtab[MAXR+1];
static int Rglob;
static volatile int gstop=0;
static double t0, tlimit;

typedef struct { int r[9]; } Hit;
static Hit *hits;
static int nhits, caphits;
static const Type *curT;

static int gcd_int(int a,int b){ if(a<0)a=-a; if(b<0)b=-b; while(b){int t=a%b;a=b;b=t;} return a?a:1; }

static void consider(int roots[9]) {
    /* distinct, in range, already primitive maybe not */
    int usedc[MAXR+1];
    /* light check */
    for (int i=0;i<9;i++) if (roots[i]<1 || roots[i]>Rglob) return;
    for (int i=0;i<9;i++) for (int j=i+1;j<9;j++) if (roots[i]==roots[j]) return;
    i64 cells[9];
    for (int i=0;i<9;i++) cells[i]=sqtab[roots[i]];
    i64 ls[8];
    for (int L=0;L<8;L++) ls[L]=cells[LC[L][0]]+cells[LC[L][1]]+cells[LC[L][2]];
    if (curT->kind==0) {
        i64 s1=ls[curT->g1[0]], s2=ls[curT->g2[0]];
        if (s1==s2) return;
        for (int i=1;i<4;i++) if (ls[curT->g1[i]]!=s1) return;
        for (int i=1;i<4;i++) if (ls[curT->g2[i]]!=s2) return;
    } else {
        i64 ss[4];
        for (int i=0;i<4;i++) {
            if (ls[curT->pa[i]]!=ls[curT->pb[i]]) return;
            ss[i]=ls[curT->pa[i]];
        }
        if (ss[0]==ss[1]||ss[0]==ss[2]||ss[0]==ss[3]||ss[1]==ss[2]||ss[1]==ss[3]||ss[2]==ss[3]) return;
    }
    int g=roots[0];
    for (int i=1;i<9;i++) g=gcd_int(g,roots[i]);
    int red[9];
    for (int i=0;i<9;i++) red[i]=roots[i]/g;
#ifdef _OPENMP
    #pragma omp critical
#endif
    {
        if (nhits>=caphits) {
            caphits = caphits? caphits*2 : 1024;
            hits=realloc(hits, (size_t)caphits*sizeof(Hit));
        }
        memcpy(hits[nhits].r, red, sizeof(red));
        nhits++;
    }
}

static void rec(int k, int *roots, char *used) {
    if (gstop) return;
    const Type *t=curT;
    if (k==t->nfree) { consider(roots); return; }
    int idx=t->freei[k];
    for (int r=1;r<=Rglob;r++) {
        if (used[r]) continue;
        if ((r & 63)==1 && wall()-t0>tlimit) { gstop=1; return; }
        roots[idx]=r; used[r]=1;
        int snap[8], nsnap=0;
        int ok=1, changed=1;
        while (changed && ok) {
            changed=0;
            for (int fi=0; fi<t->nform; fi++) {
                int d=t->form[fi].dest;
                if (roots[d]) continue;
                int ready=1;
                i64 val=0;
                for (int j=0;j<t->form[fi].nterm;j++) {
                    int s=t->form[fi].src[j];
                    if (!roots[s]) { ready=0; break; }
                    val += (i64)t->form[fi].coef[j] * sqtab[roots[s]];
                }
                if (!ready) continue;
                int rt;
                if (!isqrt_ok(val,&rt) || rt<1 || rt>Rglob || used[rt] || rt==0) { ok=0; break; }
                roots[d]=rt; used[rt]=1; snap[nsnap++]=d; changed=1;
            }
        }
        if (ok) rec(k+1, roots, used);
        for (int i=0;i<nsnap;i++) { used[roots[snap[i]]]=0; roots[snap[i]]=0; }
        used[r]=0; roots[idx]=0;
        if (gstop) return;
    }
}

/* OpenMP over first free variable */
static void search_type(const Type *t) {
    curT=t; nhits=0; gstop=0;
#ifdef _OPENMP
    #pragma omp parallel
    {
        int roots[9]={0};
        char *used=calloc((size_t)Rglob+1,1);
        int idx=t->freei[0];
        #pragma omp for schedule(dynamic,1)
        for (int r=1;r<=Rglob;r++) {
            if (gstop) continue;
            if (wall()-t0>tlimit) { gstop=1; continue; }
            roots[idx]=r; used[r]=1;
            int snap[8], nsnap=0, ok=1, changed=1;
            while (changed && ok) {
                changed=0;
                for (int fi=0; fi<t->nform; fi++) {
                    int d=t->form[fi].dest;
                    if (roots[d]) continue;
                    int ready=1; i64 val=0;
                    for (int j=0;j<t->form[fi].nterm;j++) {
                        int s=t->form[fi].src[j];
                        if (!roots[s]) { ready=0; break; }
                        val += (i64)t->form[fi].coef[j] * sqtab[roots[s]];
                    }
                    if (!ready) continue;
                    int rt;
                    if (!isqrt_ok(val,&rt) || rt<1 || rt>Rglob || used[rt]) { ok=0; break; }
                    roots[d]=rt; used[rt]=1; snap[nsnap++]=d; changed=1;
                }
            }
            if (ok) rec(1, roots, used);
            for (int i=0;i<nsnap;i++) { used[roots[snap[i]]]=0; roots[snap[i]]=0; }
            used[r]=0; roots[idx]=0;
        }
        free(used);
    }
#else
    int roots[9]={0};
    char *used=calloc((size_t)Rglob+1,1);
    rec(0, roots, used);
    free(used);
#endif
}

int main(int argc, char **argv) {
    int R = argc>1 ? atoi(argv[1]) : 80;
    tlimit = argc>2 ? atof(argv[2]) : 300.0;
    const char *filter = argc>3 ? argv[3] : "all";
    if (R>MAXR) R=MAXR;
    Rglob=R;
    for (int i=0;i<=R;i++) sqtab[i]=(i64)i*i;
    init_types();
    t0=wall();
    printf("match44 C  R=%d  time limit %.1fs  types=%d\n", R, tlimit, NTYPES);
    fflush(stdout);
    char outpath[128];
    snprintf(outpath,sizeof(outpath),"/tmp/match44_C_%d.txt", R);
    FILE *out=fopen(outpath,"w");
    for (int ti=0; ti<NTYPES; ti++) {
        Type *t=&TYPES[ti];
        if (strcmp(filter,"all")!=0 && strstr(t->name,filter)==NULL) continue;
        if (wall()-t0>tlimit) { printf("stop before %s (time)\n", t->name); break; }
        double t1=wall();
        search_type(t);
        double dt=wall()-t1;
        printf("  %s  hits(raw, incl. symmetries/multiples before unique in post)=%d  %.3fs%s\n",
               t->name, nhits, dt, gstop&&(wall()-t0>tlimit)?" (time)":"");
        fflush(stdout);
        fprintf(out, "#%s %d\n", t->name, nhits);
        for (int i=0;i<nhits;i++) {
            fprintf(out, "%s", t->name);
            for (int k=0;k<9;k++) fprintf(out, "%s%d", k?",":" ", hits[i].r[k]);
            fprintf(out, "\n");
        }
        fflush(out);
    }
    fclose(out);
    printf("wrote %s  total %.3fs\n", outpath, wall()-t0);
    return 0;
}
