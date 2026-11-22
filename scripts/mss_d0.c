/* mss_d0.c
 * Dedicated d = 0 search for a primitive 3x3 magic square of squares.
 *
 * For each primitive centre E (odd, primes all 1 mod 4, D=prod(2a_i+1) >= 9),
 * list the usable representations of 2E^2 as x^2+y^2, assign four disjoint
 * pairs to the four diameters (mid-row, mid-col, both diagonals), and test
 * whether the remaining lines also sum to 3E^2.
 *
 * Byproduct: exact match-6 of a special type (all four diameters plus both
 * rows, or equivalently both columns after a rotation). Match-7 is
 * impossible in this setting: one extra side-line forces its opposite,
 * and both independent side conditions give all 8 lines.
 *
 * Sanity: the same representation machinery, plus the older N-factor
 * semi-magic search, is run on the nine known target-family centres and
 * must re-find all of them before the d=0 hunt starts.
 *
 * Build: gcc -O3 -march=native -fopenmp -o mss_d0 mss_d0.c -lm
 * Run:   ./mss_d0 [Emax] [seconds]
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

typedef __int128 i128;
typedef int64_t i64;
typedef uint64_t u64;
typedef uint32_t u32;
typedef uint8_t u8;

typedef struct { i64 x, y; } Pair; /* x >= y >= 0 */

static double wall_time(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

static u64 gcd_u64(u64 a, u64 b) {
    while (b) { u64 t = a % b; a = b; b = t; }
    return a;
}
static i64 gcd_i64(i64 a, i64 b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    return (i64)gcd_u64((u64)a, (u64)b);
}

static u64 mulmod(u64 a, u64 b, u64 m) {
    return (u64)((i128)a * (i128)b % (i128)m);
}
static u64 powmod(u64 a, u64 e, u64 m) {
    u64 r = 1;
    a %= m;
    while (e) {
        if (e & 1) r = mulmod(r, a, m);
        a = mulmod(a, a, m);
        e >>= 1;
    }
    return r;
}

static int is_prime(u64 n) {
    if (n < 2) return 0;
    static const u64 small[] = {2,3,5,7,11,13,17,19,23,29,31,37,0};
    for (int i = 0; small[i]; i++) {
        if (n == small[i]) return 1;
        if (n % small[i] == 0) return 0;
    }
    static const u64 bases[] = {2,325,9375,28178,450775,9780504,1795265022,0};
    u64 d = n - 1, s = 0;
    while ((d & 1) == 0) { d >>= 1; s++; }
    for (int i = 0; bases[i]; i++) {
        u64 a = bases[i] % n;
        if (a == 0) continue;
        u64 x = powmod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        int ok = 0;
        for (u64 r = 1; r < s; r++) {
            x = mulmod(x, x, n);
            if (x == n - 1) { ok = 1; break; }
        }
        if (!ok) return 0;
    }
    return 1;
}

static u64 pollard_f(u64 x, u64 c, u64 n) {
    u64 y = mulmod(x, x, n) + c;
    if (y >= n) y -= n;
    return y;
}

static u64 pollard_rho(u64 n) {
    if ((n & 1) == 0) return 2;
    if (n % 3 == 0) return 3;
    if (n % 5 == 0) return 5;
    for (u64 c = 1; c <= 64; c++) {
        u64 x = 2, y = 2, d = 1;
        while (d == 1) {
            x = pollard_f(x, c, n);
            y = pollard_f(pollard_f(y, c, n), c, n);
            u64 diff = x > y ? x - y : y - x;
            d = gcd_u64(diff, n);
        }
        if (d != n) return d;
    }
    for (u64 c = 1; c <= 32; c++) {
        u64 y = 2 + c, ys = y, q = 1, d = 1;
        u64 r = 1, m = 128, x = 0;
        while (d == 1) {
            x = y;
            for (u64 i = 0; i < r; i++) y = pollard_f(y, c, n);
            u64 k = 0;
            while (k < r && d == 1) {
                ys = y;
                u64 lim = r - k; if (lim > m) lim = m;
                for (u64 i = 0; i < lim; i++) {
                    y = pollard_f(y, c, n);
                    u64 diff = x > y ? x - y : y - x;
                    q = mulmod(q, diff, n);
                }
                d = gcd_u64(q, n);
                k += lim;
            }
            r *= 2;
        }
        if (d == n) {
            do {
                ys = pollard_f(ys, c, n);
                u64 diff = x > ys ? x - ys : ys - x;
                d = gcd_u64(diff, n);
            } while (d == 1);
        }
        if (d != n) return d;
    }
    return 0;
}

#define MAXFAC 64
typedef struct { u64 p[MAXFAC]; int e[MAXFAC]; int n; } Fac;

static void fac_add(Fac *f, u64 p, int e) {
    for (int i = 0; i < f->n; i++) if (f->p[i] == p) { f->e[i] += e; return; }
    if (f->n >= MAXFAC) { fprintf(stderr, "too many factors\n"); exit(1); }
    f->p[f->n] = p; f->e[f->n] = e; f->n++;
}

static void factor_rec(u64 n, Fac *f) {
    if (n == 1) return;
    if (is_prime(n)) { fac_add(f, n, 1); return; }
    for (u64 p = 2; p * p <= n && p <= 1000; p += (p == 2 ? 1 : 2)) {
        if (n % p == 0) {
            int e = 0;
            while (n % p == 0) { n /= p; e++; }
            fac_add(f, p, e);
            factor_rec(n, f);
            return;
        }
    }
    if (n == 1) return;
    if (is_prime(n)) { fac_add(f, n, 1); return; }
    u64 d = pollard_rho(n);
    if (!d || d == n) {
        u64 p = 10007;
        for (; (i128)p * p <= n; p += 2) {
            if (n % p == 0) { d = p; break; }
        }
        if (!d || d == n) { fac_add(f, n, 1); return; }
    }
    factor_rec(d, f);
    factor_rec(n / d, f);
}

static Fac factor_u64(u64 n) {
    Fac f; f.n = 0;
    if (n) factor_rec(n, &f);
    return f;
}

static int sqrt_neg1(u64 p, u64 *out) {
    if (p == 5) { *out = 2; return 1; }
    for (u64 a = 2; a < p && a < 200; a++) {
        if (powmod(a, (p - 1) / 2, p) == p - 1) {
            *out = powmod(a, (p - 1) / 4, p);
            return 1;
        }
    }
    u64 a = 2;
    for (int i = 0; i < 256; i++) {
        a = a * 6364136223846793005ULL + 1442695040888963407ULL;
        u64 t = 2 + (a % (p - 3));
        if (powmod(t, (p - 1) / 2, p) == p - 1) {
            *out = powmod(t, (p - 1) / 4, p);
            return 1;
        }
    }
    return 0;
}

static int prime_to_sumsq(u64 p, i64 *u, i64 *v) {
    if (p == 2) { *u = 1; *v = 1; return 1; }
    if ((p & 3) != 1) return 0;
    u64 r;
    if (!sqrt_neg1(p, &r)) return 0;
    u64 a = p, b = r;
    while ((i128)b * b > p) {
        u64 t = a % b;
        a = b;
        b = t;
    }
    u64 x = b;
    u64 y2 = p - x * x;
    u64 y = (u64)llround(sqrt((double)y2));
    while ((i128)y * y > y2) y--;
    while ((i128)(y + 1) * (y + 1) <= y2) y++;
    if ((i128)y * y != y2) return 0;
    if (x < y) { u64 t = x; x = y; y = t; }
    *u = (i64)x; *v = (i64)y;
    return 1;
}

#define MAXREPS 4096
typedef struct { Pair p[MAXREPS]; int n; } Reps;

static void reps_clear(Reps *r) { r->n = 0; }

static void reps_add(Reps *r, i64 x, i64 y) {
    if (x < 0) x = -x;
    if (y < 0) y = -y;
    if (x < y) { i64 t = x; x = y; y = t; }
    for (int i = 0; i < r->n; i++) if (r->p[i].x == x && r->p[i].y == y) return;
    if (r->n >= MAXREPS) { fprintf(stderr, "MAXREPS overflow\n"); exit(1); }
    r->p[r->n].x = x; r->p[r->n].y = y; r->n++;
}

static void compose_into(const Reps *a, i64 u, i64 v, Reps *out) {
    for (int i = 0; i < a->n; i++) {
        i64 x = a->p[i].x, y = a->p[i].y;
        i128 c1 = (i128)x * u - (i128)y * v;
        i128 d1 = (i128)x * v + (i128)y * u;
        i128 c2 = (i128)x * u + (i128)y * v;
        i128 d2 = (i128)x * v - (i128)y * u;
        if (c1 < 0) c1 = -c1; if (d1 < 0) d1 = -d1;
        if (c2 < 0) c2 = -c2; if (d2 < 0) d2 = -d2;
        reps_add(out, (i64)c1, (i64)d1);
        reps_add(out, (i64)c2, (i64)d2);
    }
}

static int reps_of_factored(const Fac *f, Reps *out) {
    Reps cur, nxt;
    reps_clear(&cur);
    reps_add(&cur, 1, 0);
    i64 scale = 1;
    for (int i = 0; i < f->n; i++) {
        u64 p = f->p[i];
        int e = f->e[i];
        if ((p & 3) == 3) {
            if (e & 1) return 0;
            i64 s = 1;
            for (int k = 0; k < e / 2; k++) {
                if ((i128)s * p > (i128)INT64_MAX) return 0;
                s *= (i64)p;
            }
            if ((i128)scale * s > (i128)INT64_MAX) return 0;
            scale *= s;
            continue;
        }
        i64 u, v;
        if (!prime_to_sumsq(p, &u, &v)) return 0;
        for (int k = 0; k < e; k++) {
            reps_clear(&nxt);
            compose_into(&cur, u, v, &nxt);
            cur = nxt;
        }
    }
    reps_clear(out);
    for (int i = 0; i < cur.n; i++) {
        if ((i128)cur.p[i].x * scale > (i128)INT64_MAX) continue;
        if ((i128)cur.p[i].y * scale > (i128)INT64_MAX) continue;
        reps_add(out, cur.p[i].x * scale, cur.p[i].y * scale);
    }
    return 1;
}

static int is_square128(i128 n, i64 *root) {
    if (n <= 0) return 0;
    if (n > (i128)UINT64_MAX) return 0;
    u64 u = (u64)n;
    u64 r = (u64)llround(sqrt((double)u));
    for (;;) {
        i128 sq = (i128)r * r;
        if (sq == n) { *root = (i64)r; return 1; }
        if (sq > n) {
            if (r == 0) return 0;
            r--;
            continue;
        }
        i128 sq2 = (i128)(r + 1) * (r + 1);
        if (sq2 == n) { *root = (i64)(r + 1); return 1; }
        if (sq2 > n) return 0;
        r++;
    }
}

static i64 roots_gcd(const i64 r[9]) {
    i64 g = r[0];
    for (int i = 1; i < 9; i++) g = gcd_i64(g, r[i]);
    return g ? g : 1;
}

static void canon_grid(i64 r[9]) {
    i64 g = roots_gcd(r);
    for (int i = 0; i < 9; i++) r[i] /= g;
    const int perm[8][9] = {
        {0,1,2,3,4,5,6,7,8},
        {6,3,0,7,4,1,8,5,2},
        {8,7,6,5,4,3,2,1,0},
        {2,5,8,1,4,7,0,3,6},
        {2,1,0,5,4,3,8,7,6},
        {6,7,8,3,4,5,0,1,2},
        {0,3,6,1,4,7,2,5,8},
        {8,5,2,7,4,1,6,3,0},
    };
    i64 best[9], tmp[9];
    int have = 0;
    for (int s = 0; s < 8; s++) {
        for (int i = 0; i < 9; i++) tmp[i] = r[perm[s][i]];
        if (!have || memcmp(tmp, best, sizeof(best)) < 0) {
            memcpy(best, tmp, sizeof(best));
            have = 1;
        }
    }
    memcpy(r, best, sizeof(best));
}

/* ---- 2E^2 representations from the factorisation of E ---- */
static int reps_2E2(const Fac *fE, i64 E, Reps *r2) {
    Fac fE2 = *fE;
    for (int i = 0; i < fE2.n; i++) fE2.e[i] *= 2;
    Reps rE2;
    if (!reps_of_factored(&fE2, &rE2)) return 0;
    reps_clear(r2);
    for (int i = 0; i < rE2.n; i++) {
        i64 c = rE2.p[i].x, d = rE2.p[i].y;
        i64 a = c - d; if (a < 0) a = -a;
        i64 b = c + d; if (b < 0) b = -b;
        reps_add(r2, a, b);
    }
    return 1;
}

typedef struct { i64 x, y; } Leg; /* y is partner of x, x^2+y^2=2E^2 */

static int cmp_leg(const void *a, const void *b) {
    i64 x = ((const Leg *)a)->x, y = ((const Leg *)b)->x;
    return (x > y) - (x < y);
}

static int find_partner(const Leg *legs, int n, i64 x, i64 *y) {
    int lo = 0, hi = n - 1;
    while (lo <= hi) {
        int m = lo + (hi - lo) / 2;
        if (legs[m].x == x) { *y = legs[m].y; return 1; }
        if (legs[m].x < x) lo = m + 1;
        else hi = m - 1;
    }
    return 0;
}

static int used8(i64 v, i64 a, i64 b, i64 c, i64 d, i64 e, i64 f, i64 g, i64 h) {
    return v==a||v==b||v==c||v==d||v==e||v==f||v==g||v==h;
}

typedef struct {
    i64 roots[9];
    i64 E;
    i64 gap;       /* |left col - T| for match-6; 0 for a perfect square */
    double pct;
    int magic;     /* 1 = all 8 lines, 0 = match-6 */
} Hit;

#define MAXMAGIC 64
#define MAXM6 64
static Hit magic_hits[MAXMAGIC];
static int nmagic = 0;
static Hit m6_hits[MAXM6];
static int nm6 = 0;
static int m6_total = 0; /* including symmetries / duplicates */

static int same_roots(const i64 a[9], const i64 b[9]) {
    return memcmp(a, b, 9 * sizeof(i64)) == 0;
}

static void record_hit(i64 r[9], i64 E, i64 gap, int magic) {
    i64 orig_g = roots_gcd(r);
    i64 can[9];
    memcpy(can, r, 9 * sizeof(i64));
    canon_grid(can);
    if (orig_g > 1) gap = (i64)((i128)gap / ((i128)orig_g * orig_g));
    Hit h;
    memcpy(h.roots, can, 9 * sizeof(i64));
    h.E = can[4];
    h.gap = gap;
    h.pct = (double)gap / (3.0 * (double)h.E * (double)h.E) * 100.0;
    h.magic = magic;
#ifdef _OPENMP
    #pragma omp critical
#endif
    {
        if (magic) {
            int dup = 0;
            for (int i = 0; i < nmagic; i++)
                if (same_roots(magic_hits[i].roots, h.roots)) { dup = 1; break; }
            if (!dup && nmagic < MAXMAGIC) {
                magic_hits[nmagic++] = h;
                printf("MAGIC E=%" PRId64 "\n  roots:", h.E);
                for (int i = 0; i < 9; i++) {
                    if (i % 3 == 0) printf("\n   ");
                    printf(" %10" PRId64, h.roots[i]);
                }
                printf("\n");
                fflush(stdout);
            }
        } else {
            m6_total++;
            int dup = 0;
            for (int i = 0; i < nm6; i++)
                if (same_roots(m6_hits[i].roots, h.roots)) { dup = 1; break; }
            if (!dup) {
                /* keep the closest MAXM6 by pct */
                if (nm6 < MAXM6) {
                    m6_hits[nm6++] = h;
                } else {
                    int wi = 0;
                    for (int i = 1; i < nm6; i++)
                        if (m6_hits[i].pct > m6_hits[wi].pct) wi = i;
                    if (h.pct < m6_hits[wi].pct) m6_hits[wi] = h;
                }
                if (h.pct < 5.0) {
                    printf("MATCH-6 E=%" PRId64 "  remaining gap=%" PRId64 "  (%.4f%% of T)\n  roots:",
                           h.E, h.gap, h.pct);
                    for (int i = 0; i < 9; i++) {
                        if (i % 3 == 0) printf("\n   ");
                        printf(" %10" PRId64, h.roots[i]);
                    }
                    printf("\n");
                    fflush(stdout);
                }
            }
        }
    }
}

/* d = 0 search at one centre. Also records match-6 (4 diameters + both rows). */
static void search_magic(i64 E, const Fac *fE) {
    Reps r2;
    if (!reps_2E2(fE, E, &r2)) return;

    i64 px[512], py[512];
    int np = 0;
    for (int i = 0; i < r2.n; i++) {
        i64 x = r2.p[i].x, y = r2.p[i].y;
        if (y <= 0 || x == y) continue; /* drop (E,E) and zeros */
        if (np >= 512) break;
        px[np] = x; py[np] = y; np++;
    }
    if (np < 4) return;

    Leg legs[1024];
    int nl = 0;
    for (int i = 0; i < np; i++) {
        legs[nl].x = px[i]; legs[nl].y = py[i]; nl++;
        legs[nl].x = py[i]; legs[nl].y = px[i]; nl++;
    }
    qsort(legs, (size_t)nl, sizeof(Leg), cmp_leg);

    i128 ee = (i128)E * E;
    i128 T = 3 * ee;
    i128 twoe = 2 * ee;

    /* orientations of a pair k: t=0 -> (px,py), t=1 -> (py,px) */
    for (int ic = 0; ic < np; ic++) {           /* mid-col pair */
        for (int oc = 0; oc < 2; oc++) {
            i64 B = oc ? py[ic] : px[ic];
            i64 H = oc ? px[ic] : py[ic];
            for (int ir = 0; ir < np; ir++) {   /* mid-row pair */
                if (ir == ic) continue;
                for (int oor = 0; oor < 2; oor++) {
                    i64 D = oor ? py[ir] : px[ir];
                    i64 F = oor ? px[ir] : py[ir];
                    if (D==B||D==H||F==B||F==H||D==E||F==E||B==E||H==E) continue;
                    for (int id = 0; id < np; id++) { /* main-diag pair */
                        if (id == ic || id == ir) continue;
                        for (int od = 0; od < 2; od++) {
                            i64 A = od ? py[id] : px[id];
                            i64 I = od ? px[id] : py[id];
                            if (A==B||A==H||A==D||A==F||A==E||I==E) continue;
                            if (I==B||I==H||I==D||I==F||I==A) continue;
                            i128 C2 = T - (i128)A*A - (i128)B*B;
                            i64 C;
                            if (!is_square128(C2, &C)) continue;
                            if (C<=0 || used8(C,A,B,D,E,F,H,I,0)) continue;
                            i64 G;
                            if (!find_partner(legs, nl, C, &G)) continue;
                            if (G<=0 || used8(G,A,B,C,D,E,F,H,I)) continue;
                            /* anti-diag is a representation pair: 4 diameters + both rows */
                            i128 L = (i128)A*A + (i128)D*D + (i128)G*G;
                            i128 gap = L - T;
                            if (gap < 0) gap = -gap;
                            i64 roots[9] = {A,B,C,D,E,F,G,H,I};
                            if (gap == 0) record_hit(roots, E, 0, 1);
                            else record_hit(roots, E, (i64)gap, 0);
                        }
                    }
                }
            }
        }
    }
    (void)twoe;
}

/* ---- semi-magic search (relaxed: only 2 mid-line pairs + corner squares) ---- */
static int sm_found_E[32];
static i64 sm_found_d[32];
static int nsm_found = 0;

static void consider_semimagic(i64 r[9], i64 E) {
    for (int i = 0; i < 9; i++) if (r[i] <= 0) return;
    for (int i = 0; i < 9; i++)
        for (int j = i + 1; j < 9; j++)
            if (r[i] == r[j]) return;
    i64 e = E * E;
    i128 T = (i128)3 * e;
    i128 d1 = (i128)r[0]*r[0] + (i128)e + (i128)r[8]*r[8];
    i128 delta = d1 - T;
    if (delta < 0) delta = -delta;
    i64 can[9];
    memcpy(can, r, 9 * sizeof(i64));
    canon_grid(can);
    i64 g0 = roots_gcd(r);
    i64 dprim = (i64)delta;
    if (g0 > 1) dprim = (i64)(delta / ((i128)g0 * g0));
#ifdef _OPENMP
    #pragma omp critical
#endif
    {
        int seen = 0;
        for (int i = 0; i < nsm_found; i++) if (sm_found_E[i] == can[4]) seen = 1;
        if (!seen && nsm_found < 32) {
            sm_found_E[nsm_found] = (int)can[4]; /* fits for known list */
            /* store as i64 via a parallel array; E may exceed 32-bit? 16e6 fits int */
            sm_found_d[nsm_found] = dprim;
            nsm_found++;
            printf("SANITY semi-magic re-found E=%" PRId64 "  d=%" PRId64 "\n  roots:",
                   (i64)can[4], dprim);
            for (int i = 0; i < 9; i++) {
                if (i % 3 == 0) printf("\n   ");
                printf(" %10" PRId64, can[i]);
            }
            printf("\n");
            fflush(stdout);
        }
    }
}

static void search_semimagic(i64 E, const Fac *fE) {
    Reps r2;
    if (!reps_2E2(fE, E, &r2)) return;
    i64 mid_a[512], mid_b[512];
    int nm = 0;
    for (int i = 0; i < r2.n; i++) {
        i64 x = r2.p[i].x, y = r2.p[i].y;
        if (y <= 0 || x == y) continue;
        if (nm + 2 > 512) break;
        mid_a[nm] = x; mid_b[nm] = y; nm++;
        mid_a[nm] = y; mid_b[nm] = x; nm++;
    }
    if (nm < 4) return;
    i128 e = (i128)E * E;
    i128 T = 3 * e;
    for (int ic = 0; ic < nm; ic++) {
        i64 B = mid_a[ic], H = mid_b[ic];
        i128 N = e + (i128)H * H;
        if (N <= 0 || N > (i128)UINT64_MAX) continue;
        Fac fN = factor_u64((u64)N);
        Reps rN;
        if (!reps_of_factored(&fN, &rN)) continue;
        i64 ca[256], cb[256];
        int nc = 0;
        for (int i = 0; i < rN.n; i++) {
            i64 x = rN.p[i].x, y = rN.p[i].y;
            if (x <= 0 || y <= 0) continue;
            if (nc + 2 > 256) break;
            ca[nc] = x; cb[nc] = y; nc++;
            if (x != y) { ca[nc] = y; cb[nc] = x; nc++; }
        }
        for (int ir = 0; ir < nm; ir++) {
            i64 D = mid_a[ir], F = mid_b[ir];
            if (D==B||D==H||F==B||F==H||D==E||F==E||B==E||H==E) continue;
            for (int k = 0; k < nc; k++) {
                i64 A = ca[k], C = cb[k];
                if (A==B||A==H||A==D||A==F||A==E) continue;
                if (C==B||C==H||C==D||C==F||C==E||C==A) continue;
                i128 G2 = T - (i128)D*D - (i128)A*A;
                i64 G;
                if (!is_square128(G2, &G)) continue;
                i128 I2 = T - (i128)H*H - (i128)G*G;
                i64 I;
                if (!is_square128(I2, &I)) continue;
                if (T - (i128)F*F - (i128)C*C != I2) continue;
                if (G<=0||I<=0) continue;
                if (G==A||G==B||G==C||G==D||G==E||G==F||G==H||G==I) continue;
                if (I==A||I==B||I==C||I==D||I==E||I==F||I==H) continue;
                i64 roots[9] = {A,B,C,D,E,F,G,H,I};
                consider_semimagic(roots, E);
            }
        }
    }
}

/* ---- generate candidate E with D >= 9 ---- */
static u64 *P14;
static int nP14;

#define MAXP 8
typedef struct {
    i64 E;
    u32 p[MAXP];
    u8 e[MAXP];
    u8 n;
} Cand;

static Cand *Clist;
static int nE, capE;
static i64 gen_Emin = 0;

static Fac cand_to_fac(const Cand *c) {
    Fac f; f.n = (int)c->n;
    for (int i = 0; i < f.n; i++) { f.p[i] = c->p[i]; f.e[i] = (int)c->e[i]; }
    return f;
}

static void e_push(i64 val, const u32 *pp, const u8 *ee, u8 n) {
    if (val < gen_Emin) return;
    if (nE >= capE) {
        capE = capE ? capE * 2 : 4096;
        Clist = realloc(Clist, (size_t)capE * sizeof(Cand));
        if (!Clist) { fprintf(stderr, "OOM\n"); exit(1); }
    }
    Cand *c = &Clist[nE];
    c->E = val; c->n = n;
    for (int i = 0; i < n; i++) { c->p[i] = pp[i]; c->e[i] = ee[i]; }
    nE++;
}

static void gen_E(int j, i64 val, int d, u32 *pp, u8 *ee, u8 n, i64 Emax) {
    if (val > 1 && d >= 9) e_push(val, pp, ee, n);
    for (int k = j; k < nP14; k++) {
        i64 p = (i64)P14[k];
        if (val > Emax / p) break;
        if (n >= MAXP) break;
        i64 v = val;
        int a = 0;
        pp[n] = (u32)p;
        ee[n] = 0;
        while (v <= Emax / p) {
            v *= p;
            a++;
            ee[n] = (u8)a;
            gen_E(k + 1, v, d * (2 * a + 1), pp, ee, (u8)(n + 1), Emax);
        }
    }
}

static int cmp_cand(const void *a, const void *b) {
    i64 x = ((const Cand *)a)->E, y = ((const Cand *)b)->E;
    return (x > y) - (x < y);
}

static int cmp_hit_pct(const void *a, const void *b) {
    double x = ((const Hit *)a)->pct, y = ((const Hit *)b)->pct;
    return (x > y) - (x < y);
}

/* known primitive semi-magic centres from Hunt 2 */
static const i64 KNOWN_E[] = {
    1105, 160225, 218725, 246857, 624325,
    1265125, 2158325, 5587685, 16647845, 0
};

static void fill_fac_from_list(i64 E, Fac *f) {
    /* factor E by trial (all known E are tiny and 1-mod-4-smooth) */
    f->n = 0;
    i64 n = E;
    for (i64 p = 5; p * p <= n; p += 2) {
        if (n % p) continue;
        if (p % 4 != 1) { fprintf(stderr, "bad factor %lld of %lld\n",(long long)p,(long long)E); exit(1); }
        int e = 0;
        while (n % p == 0) { n /= p; e++; }
        f->p[f->n] = (u64)p; f->e[f->n] = e; f->n++;
    }
    if (n > 1) { f->p[f->n] = (u64)n; f->e[f->n] = 1; f->n++; }
}

static void self_test(void) {
    i64 u, v;
    if (!prime_to_sumsq(5, &u, &v) || u != 2 || v != 1) { fprintf(stderr,"Cornacchia 5\n"); exit(1); }
    if (!prime_to_sumsq(13, &u, &v) || u != 3 || v != 2) { fprintf(stderr,"Cornacchia 13\n"); exit(1); }
    Fac f; fill_fac_from_list(1105, &f);
    Reps r2;
    if (!reps_2E2(&f, 1105, &r2) || r2.n != 14) {
        fprintf(stderr, "expected 14 reps of 2*1105^2, got %d\n", r2.n);
        exit(1);
    }
    int ok1=0, ok2=0;
    for (int i = 0; i < r2.n; i++) {
        if ((r2.p[i].x==1555 && r2.p[i].y==155) || (r2.p[i].x==155 && r2.p[i].y==1555)) ok1=1;
        if ((r2.p[i].x==1445 && r2.p[i].y==595) || (r2.p[i].x==595 && r2.p[i].y==1445)) ok2=1;
    }
    if (!ok1||!ok2) { fprintf(stderr,"missing 1105 mid pairs\n"); exit(1); }
    printf("self-test: representations of 2*1105^2 ok (14 unordered, mid pairs present)\n");

    printf("sanity: relaxed (semi-magic) search on the 9 known centres...\n");
    nsm_found = 0;
    for (int i = 0; KNOWN_E[i]; i++) {
        Fac g; fill_fac_from_list(KNOWN_E[i], &g);
        search_semimagic(KNOWN_E[i], &g);
        /* also confirm the d=0 path does not false-positive on these E */
        int nm_before = nmagic;
        search_magic(KNOWN_E[i], &g);
        if (nmagic != nm_before) {
            fprintf(stderr, "d=0 false positive at E=%" PRId64 "\n", KNOWN_E[i]);
            exit(1);
        }
    }
    int expect = 0;
    for (int i = 0; KNOWN_E[i]; i++) expect++;
    if (nsm_found != expect) {
        fprintf(stderr, "semi-magic sanity expected %d centres, found %d\n", expect, nsm_found);
        exit(1);
    }
    printf("sanity: re-found all %d known semi-magic primitives; no false d=0 hits\n", nsm_found);
    /* reset byproduct counters from the sanity d=0 pass */
    nm6 = 0; m6_total = 0; nmagic = 0;
}

int main(int argc, char **argv) {
    i64 Emax = 200000000;
    double tlimit = 600.0;
    i64 Emin = 0;
    if (argc > 1) Emax = atoll(argv[1]);
    if (argc > 2) tlimit = atof(argv[2]);
    if (argc > 3) Emin = atoll(argv[3]);
    if (Emax < 65) Emax = 65;

    double t0 = wall_time();
    self_test();
    double t_san = wall_time();
    printf("sanity wall time: %.3fs\n", t_san - t0);
    fflush(stdout);

    /* bitset sieve of primes up to Emax */
    size_t nlim = (size_t)Emax + 1;
    size_t nwords = (nlim + 7) / 8;
    unsigned char *sv = calloc(nwords, 1);
    if (!sv) { fprintf(stderr, "sieve OOM\n"); return 1; }
    /* bit=1 means prime; set all then clear composites. 0,1 not prime. */
    memset(sv, 0xFF, nwords);
    #define BITSET(i) (sv[(i)>>3] & (1u << ((i)&7)))
    #define BITCLR(i) (sv[(i)>>3] &= (unsigned char)~(1u << ((i)&7)))
    BITCLR(0); BITCLR(1);
    int rmax = (int)sqrt((double)Emax) + 1;
    for (int i = 2; i <= rmax; i++) if (BITSET((size_t)i)) {
        size_t start = (size_t)i * (size_t)i;
        for (size_t j = start; j <= (size_t)Emax; j += (size_t)i) BITCLR(j);
    }
    nP14 = 0;
    for (i64 i = 5; i <= Emax; i++) if (BITSET((size_t)i) && (i & 3) == 1) nP14++;
    P14 = malloc((size_t)nP14 * sizeof(u64));
    int wp = 0;
    for (i64 i = 5; i <= Emax; i++) if (BITSET((size_t)i) && (i & 3) == 1) P14[wp++] = (u64)i;
    free(sv);
    printf("primes 1 mod 4 <= %" PRId64 ": %d  (%.3fs)\n", Emax, nP14, wall_time()-t0);
    fflush(stdout);

    gen_Emin = Emin;
    u32 pp[MAXP]; u8 ee[MAXP];
    gen_E(0, 1, 1, pp, ee, 0, Emax);
    qsort(Clist, (size_t)nE, sizeof(Cand), cmp_cand);
    printf("candidate centres (D>=9): %d  (%.3fs)\n", nE, wall_time()-t0);
    fflush(stdout);

    unsigned char *done = calloc((size_t)nE, 1);
    if (!done && nE) { fprintf(stderr,"OOM done\n"); return 1; }

    volatile int stop = 0;
    int nprocessed = 0;
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 16) reduction(+:nprocessed)
#endif
    for (int i = 0; i < nE; i++) {
        if (Clist[i].E < Emin) { done[i] = 1; nprocessed++; continue; }
        if (stop) continue;
        if (wall_time() - t0 > tlimit) { stop = 1; continue; }
        Fac fE = cand_to_fac(&Clist[i]);
        search_magic(Clist[i].E, &fE);
        done[i] = 1;
        nprocessed++;
    }

    double t1 = wall_time();
    /* exhaustive prefix: largest k such that done[0..k] */
    int prefix = 0;
    while (prefix < nE && done[prefix]) prefix++;
    i64 E_complete = (prefix == 0) ? (Emin ? Emin-1 : 0) : (prefix == nE ? Emax : Clist[prefix - 1].E);
    int finished = (prefix == nE);

    printf("\n==== d=0 summary ====\n");
    printf("Emin requested: %" PRId64 "\n", Emin);
    printf("Emax requested: %" PRId64 "\n", Emax);
    printf("search finished: %s\n", finished ? "yes, complete to Emax" : "no, time limit");
    printf("exhaustive up to E: %" PRId64 "  (%d / %d candidates in prefix)\n",
           E_complete, prefix, nE);
    printf("candidates processed (any order): %d / %d\n", nprocessed, nE);
    printf("runtime: %.3f seconds (of which sanity %.3f)\n", t1 - t0, t_san - t0);
    printf("perfect MSS (d=0): %d\n", nmagic);
    for (int i = 0; i < nmagic; i++) {
        Hit *g = &magic_hits[i];
        printf("  MAGIC E=%" PRId64 "\n    ", g->E);
        for (int k = 0; k < 9; k++) printf("%" PRId64 "%s", g->roots[k], (k==8)?"\n":" ");
    }
    printf("match-6 raw hits (incl. symmetries): %d\n", m6_total);
    printf("distinct match-6 kept (closest %d): %d\n", MAXM6, nm6);
    qsort(m6_hits, (size_t)nm6, sizeof(Hit), cmp_hit_pct);
    for (int i = 0; i < nm6 && i < 20; i++) {
        Hit *g = &m6_hits[i];
        printf("  M6[%d] E=%" PRId64 "  remaining gap=%" PRId64 "  (%.6f%% of T)\n    ",
               i, g->E, g->gap, g->pct);
        for (int k = 0; k < 9; k++) printf("%" PRId64 "%s", g->roots[k], (k==8)?"\n":" ");
    }
    if (nmagic == 0)
        printf("no primitive perfect magic square of squares with E <= %" PRId64 "\n", E_complete);
    return 0;
}
