/* target_family.c
 * Search for primitive 3x3 semi-magic squares of distinct positive squares
 * with line sum T = 3 E^2 (centre = E^2). Diagonals are then T ± d.
 * A perfect MSS is the case d = 0.
 *
 * Primitive solutions must have every prime factor of E congruent to 1 mod 4
 * (proved in HUNT2 notes): a factor 2 or a prime 3 mod 4 divides every root.
 *
 * Build: gcc -O3 -march=native -fopenmp -lm -o target_family target_family.c
 * Run:   ./target_family [Emax] [seconds]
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
    /* Deterministic Miller-Rabin for all 64-bit integers */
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
    /* Brent-style retry with different start */
    for (u64 c = 1; c <= 32; c++) {
        u64 y = 2 + c, ys = y, q = 1, d = 1, x = 0;
        u64 r = 1, m = 128;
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
    /* trial split small */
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
        /* last-ditch trial (should be rare) */
        u64 p = 10007;
        if ((p & 1) == 0) p++;
        for (; (i128)p * p <= n; p += 2) {
            if (n % p == 0) { d = p; break; }
        }
        if (!d || d == n) { fac_add(f, n, 1); return; } /* treat as prime */
    }
    factor_rec(d, f);
    factor_rec(n / d, f);
}

static Fac factor_u64(u64 n) {
    Fac f; f.n = 0;
    if (n == 0) return f;
    factor_rec(n, f.n ? &f : &f);
    return f;
}

/* ---- sum of two squares for a prime p = 1 mod 4: Cornacchia ---- */
static int sqrt_neg1(u64 p, u64 *out) {
    /* find r with r^2 ≡ -1 (mod p) */
    if (p == 5) { *out = 2; return 1; }
    for (u64 a = 2; a < p && a < 200; a++) {
        if (powmod(a, (p - 1) / 2, p) == p - 1) {
            *out = powmod(a, (p - 1) / 4, p);
            return 1;
        }
    }
    /* random-ish walk */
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

/* ---- representation sets ---- */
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
    /* multiply every (x,y) by (u,v) both ways */
    for (int i = 0; i < a->n; i++) {
        i64 x = a->p[i].x, y = a->p[i].y;
        /* (x+yi)(u+vi) = (xu-yv)+(xv+yu)i */
        /* (x+yi)(u-vi) = (xu+yv)+(yu-xv)i */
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
            if (e & 1) return 0; /* not a sum of two squares */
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
    /* adjust, careful with overflow */
    for (;;) {
        i128 sq = (i128)r * r;
        if (sq == n) { *root = (i64)r; return 1; }
        if (sq > n) {
            if (r == 0) return 0;
            r--;
            continue;
        }
        /* sq < n: try r+1 */
        i128 sq2 = (i128)(r + 1) * (r + 1);
        if (sq2 == n) { *root = (i64)(r + 1); return 1; }
        if (sq2 > n) return 0;
        r++;
    }
}

/* ---- grid canonicalization ---- */
typedef struct {
    i64 roots[9];
    i64 E;
    i64 d;          /* |diag1 - T| */
    double pct;     /* 100 * d / T */
} Grid;

static i64 roots_gcd(const i64 r[9]) {
    i64 g = r[0];
    for (int i = 1; i < 9; i++) g = gcd_i64(g, r[i]);
    return g ? g : 1;
}

static void canon_grid(i64 r[9]) {
    i64 g = roots_gcd(r);
    for (int i = 0; i < 9; i++) r[i] /= g;
    /* 8 dihedral images, keep lex smallest */
    const int perm[8][9] = {
        {0,1,2,3,4,5,6,7,8}, /* id */
        {6,3,0,7,4,1,8,5,2}, /* rot90 */
        {8,7,6,5,4,3,2,1,0}, /* rot180 */
        {2,5,8,1,4,7,0,3,6}, /* rot270 */
        {2,1,0,5,4,3,8,7,6}, /* refl vertical */
        {6,7,8,3,4,5,0,1,2}, /* refl horizontal */
        {0,3,6,1,4,7,2,5,8}, /* transpose */
        {8,5,2,7,4,1,6,3,0}, /* anti-transpose */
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

static int same_grid(const Grid *a, const Grid *b) {
    return memcmp(a->roots, b->roots, 9 * sizeof(i64)) == 0;
}

#define MAXFOUND 256
static Grid found[MAXFOUND];
static int nfound = 0;
static int n_hits_raw = 0; /* including symmetries / multiples */

static void consider_grid(i64 r[9], i64 E) {
    /* distinct positive */
    for (int i = 0; i < 9; i++) if (r[i] <= 0) return;
    for (int i = 0; i < 9; i++)
        for (int j = i + 1; j < 9; j++)
            if (r[i] == r[j]) return;

    i64 e = E * E;
    i128 T = (i128)3 * e;
    i128 d1 = (i128)r[0]*r[0] + (i128)e + (i128)r[8]*r[8];
    i128 delta = d1 - T;
    if (delta < 0) delta = -delta;
    /* sanity: rows / cols already constructed to match */

    i64 can[9];
    memcpy(can, r, 9 * sizeof(i64));
    canon_grid(can);

    Grid g;
    memcpy(g.roots, can, 9 * sizeof(i64));
    g.E = can[4];
    g.d = (i64)delta;
    /* d is for the unreduced grid if we don't scale; if we reduced roots,
       the displayed d should be for the primitive grid.
       canon_grid divided roots by g0 = gcd(roots). The original delta
       is for this E (possibly a multiple). Primitive d = delta / g0^2. */
    i64 g0 = roots_gcd(r); /* original, before we overwrote via can? r is original */
    /* wait, we copied r to can and canon_gridd can (which divides by gcd).
       r is still original. delta is for original E. primitive d = delta / gcd^2 */
    if (g0 > 1) {
        g.d = (i64)(delta / ((i128)g0 * g0));
    }
    g.pct = (double)g.d / (3.0 * (double)g.E * (double)g.E) * 100.0;

#ifdef _OPENMP
    #pragma omp critical
#endif
    {
        n_hits_raw++;
        int dup = 0;
        for (int i = 0; i < nfound; i++) if (same_grid(&found[i], &g)) { dup = 1; break; }
        if (!dup && nfound < MAXFOUND) {
            found[nfound++] = g;
            printf("FOUND primitive E=%" PRId64 "  d=%" PRId64 "  (%.4f%% of T=%" PRId64 ")\n  roots:",
                   g.E, g.d, g.pct, 3 * g.E * g.E);
            for (int i = 0; i < 9; i++) {
                if (i % 3 == 0) printf("\n   ");
                printf(" %6" PRId64, g.roots[i]);
            }
            printf("\n");
            fflush(stdout);
        }
    }
}

/* Search one centre E, given factorization of E (only primes 1 mod 4). */
static void search_E(i64 E, const Fac *fE) {
    /* reps of E^2: double exponents */
    Fac fE2 = *fE;
    for (int i = 0; i < fE2.n; i++) fE2.e[i] *= 2;
    Reps rE2;
    if (!reps_of_factored(&fE2, &rE2)) return;

    /* reps of 2 E^2: compose each of E^2 with (1,1) */
    Reps r2;
    reps_clear(&r2);
    for (int i = 0; i < rE2.n; i++) {
        i64 c = rE2.p[i].x, d = rE2.p[i].y;
        i64 a = c - d; if (a < 0) a = -a;
        i64 b = c + d; if (b < 0) b = -b;
        reps_add(&r2, a, b);
    }
    /* collect positive ordered mid-pairs (p,q) with p^2+q^2 = 2E^2, p != q, p,q != E */
    i64 mid_a[512], mid_b[512];
    int nm = 0;
    for (int i = 0; i < r2.n; i++) {
        i64 x = r2.p[i].x, y = r2.p[i].y;
        if (y <= 0) continue;
        if (x == y) continue;          /* the (E,E) pair */
        if (x == E || y == E) continue; /* shouldn't happen unless y=E, x=E */
        if (nm + 2 > 512) break;
        mid_a[nm] = x; mid_b[nm] = y; nm++;
        mid_a[nm] = y; mid_b[nm] = x; nm++;
    }
    if (nm < 4) return; /* need at least two distinct unordered pairs */

    i128 e = (i128)E * E;
    i128 T = 3 * e;

    /* For each mid-column (B,H), list top-corner pairs from reps of E^2+H^2 */
    for (int ic = 0; ic < nm; ic++) {
        i64 B = mid_a[ic], H = mid_b[ic];
        i128 N = e + (i128)H * H; /* = T - B^2 */
        if (N <= 0 || N > (i128)UINT64_MAX) continue;
        Fac fN = factor_u64((u64)N);
        Reps rN;
        if (!reps_of_factored(&fN, &rN)) continue;

        /* corner candidates: (a,c) with a^2+c^2 = N, both > 0 */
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
            /* distinct mid-side roots */
            if (D == B || D == H || F == B || F == H) continue;
            if (D == E || F == E || B == E || H == E) continue;

            for (int k = 0; k < nc; k++) {
                i64 A = ca[k], C = cb[k];
                if (A == B || A == H || A == D || A == F || A == E) continue;
                if (C == B || C == H || C == D || C == F || C == E || C == A) continue;
                /* G^2 = T - D^2 - A^2 ; I^2 = T - H^2 - G^2  (also T - F^2 - C^2) */
                i128 G2 = T - (i128)D * D - (i128)A * A;
                i64 G;
                if (!is_square128(G2, &G)) continue;
                i128 I2 = T - (i128)H * H - (i128)G * G;
                i64 I;
                if (!is_square128(I2, &I)) continue;
                /* consistency with right column / bottom row */
                i128 I2b = T - (i128)F * F - (i128)C * C;
                if (I2b != I2) continue;
                if (G <= 0 || I <= 0) continue;
                if (G == A || G == B || G == C || G == D || G == E || G == F || G == H || G == I) continue;
                if (I == A || I == B || I == C || I == D || I == E || I == F || I == H) continue;
                i64 roots[9] = {A, B, C, D, E, F, G, H, I};
                consider_grid(roots, E);
            }
        }
    }
}

/* ---- generate all candidate E ---- */
static u64 *P14;
static int nP14;
static i64 *Elist;
static int nE, capE;
static Fac *Efac; /* factorization of each E, parallel array */

static void e_push(i64 val, const Fac *f) {
    if (nE >= capE) {
        capE = capE ? capE * 2 : 1024;
        Elist = realloc(Elist, capE * sizeof(i64));
        Efac = realloc(Efac, capE * sizeof(Fac));
        if (!Elist || !Efac) { fprintf(stderr, "OOM\n"); exit(1); }
    }
    Elist[nE] = val;
    Efac[nE] = *f;
    nE++;
}

static void gen_E(int j, i64 val, int d, Fac cur, i64 Emax) {
    if (val > 1 && d >= 5) e_push(val, &cur);
    for (int k = j; k < nP14; k++) {
        i64 p = (i64)P14[k];
        if (val > Emax / p) break;
        i64 v = val;
        int a = 0;
        Fac f = cur;
        /* will append p as a new prime */
        int idx = f.n;
        if (idx >= MAXFAC) continue;
        f.p[idx] = (u64)p;
        f.e[idx] = 0;
        f.n = idx + 1;
        while (v <= Emax / p) {
            v *= p;
            a++;
            f.e[idx] = a;
            gen_E(k + 1, v, d * (2 * a + 1), f, Emax);
        }
    }
}

static int cmp_i64(const void *a, const void *b) {
    i64 x = *(const i64 *)a, y = *(const i64 *)b;
    return (x > y) - (x < y);
}

/* sort Elist and keep Efac aligned: decorate-sort */
typedef struct { i64 e; Fac f; } EF;
static int cmp_ef(const void *a, const void *b) {
    i64 x = ((const EF *)a)->e, y = ((const EF *)b)->e;
    return (x > y) - (x < y);
}

static void self_test(void) {
    /* Cornacchia on a few primes */
    struct { u64 p; i64 u, v; } tv[] = {
        {5,2,1},{13,3,2},{17,4,1},{29,5,2},{37,6,1},{41,5,4},{1105,0,0}
    };
    for (int i = 0; tv[i].p && tv[i].u; i++) {
        i64 u,v;
        if (!prime_to_sumsq(tv[i].p, &u, &v) || u != tv[i].u || v != tv[i].v) {
            fprintf(stderr, "Cornacchia failed for %llu: got %lld %lld\n",
                    (unsigned long long)tv[i].p, (long long)u, (long long)v);
            exit(1);
        }
    }
    /* 1105 = 24^2 + 23^2 = 12^2 + 31^2 = 9^2 + 32^2 = 4^2 + 33^2 ? let's just check 2E^2 reps count */
    i64 E = 1105;
    Fac f; f.n = 3;
    f.p[0]=5; f.e[0]=1; f.p[1]=13; f.e[1]=1; f.p[2]=17; f.e[2]=1;
    Fac f2 = f; for (int i=0;i<f2.n;i++) f2.e[i]*=2;
    Reps rE2;
    if (!reps_of_factored(&f2, &rE2)) { fprintf(stderr,"reps E^2 failed\n"); exit(1); }
    Reps r2; reps_clear(&r2);
    for (int i = 0; i < rE2.n; i++) {
        i64 c = rE2.p[i].x, d = rE2.p[i].y;
        i64 a = c>d?c-d:d-c, b=c+d;
        reps_add(&r2, a, b);
    }
    /* unordered positive including (E,E): should be 14 */
    int unord = r2.n;
    if (unord != 14) {
        fprintf(stderr, "expected 14 unordered reps of 2*1105^2, got %d\n", unord);
        for (int i=0;i<r2.n;i++) fprintf(stderr,"  %lld^2 + %lld^2\n",(long long)r2.p[i].x,(long long)r2.p[i].y);
        exit(1);
    }
    /* check 155^2+1555^2 and 595^2+1445^2 are present */
    int ok1=0,ok2=0;
    for (int i=0;i<r2.n;i++) {
        if ((r2.p[i].x==1555 && r2.p[i].y==155) || (r2.p[i].x==155 && r2.p[i].y==1555)) ok1=1;
        if ((r2.p[i].x==1445 && r2.p[i].y==595) || (r2.p[i].x==595 && r2.p[i].y==1445)) ok2=1;
    }
    if (!ok1||!ok2) { fprintf(stderr,"missing 1105 mid pairs\n"); exit(1); }
    printf("self-test ok (%d unordered reps of 2*1105^2)\n", unord);
}

int main(int argc, char **argv) {
    i64 Emax = 200000;
    double tlimit = 600.0;
    if (argc > 1) Emax = atoll(argv[1]);
    if (argc > 2) tlimit = atof(argv[2]);
    if (Emax < 25) Emax = 25;

    double t0 = wall_time();
    self_test();

    /* sieve primes up to Emax */
    size_t nlim = (size_t)Emax + 1;
    unsigned char *sv = malloc(nlim);
    if (!sv) { fprintf(stderr,"sieve OOM\n"); return 1; }
    memset(sv, 1, nlim);
    sv[0]=sv[1]=0;
    int rmax = (int)sqrt((double)Emax) + 1;
    for (int i = 2; i <= rmax; i++) if (sv[i]) {
        size_t start = (size_t)i * (size_t)i;
        for (size_t j = start; j <= (size_t)Emax; j += i) sv[j] = 0;
    }
    nP14 = 0;
    for (i64 i = 5; i <= Emax; i++) if (sv[i] && (i & 3) == 1) nP14++;
    P14 = malloc((size_t)nP14 * sizeof(u64));
    int wp = 0;
    for (i64 i = 5; i <= Emax; i++) if (sv[i] && (i & 3) == 1) P14[wp++] = (u64)i;
    free(sv);
    printf("primes 1 mod 4 <= %" PRId64 ": %d  (%.3fs)\n", Emax, nP14, wall_time()-t0);

    Fac empty; empty.n = 0;
    gen_E(0, 1, 1, empty, Emax);
    /* sort by E */
    EF *tmp = malloc((size_t)nE * sizeof(EF));
    for (int i = 0; i < nE; i++) { tmp[i].e = Elist[i]; tmp[i].f = Efac[i]; }
    qsort(tmp, (size_t)nE, sizeof(EF), cmp_ef);
    for (int i = 0; i < nE; i++) { Elist[i] = tmp[i].e; Efac[i] = tmp[i].f; }
    free(tmp);
    printf("candidate centres: %d  (%.3fs)\n", nE, wall_time()-t0);
    fflush(stdout);

    volatile int stop = 0;
    int last_idx = -1;
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 4)
#endif
    for (int i = 0; i < nE; i++) {
        if (stop) continue;
        double now = wall_time();
        if (now - t0 > tlimit) {
            stop = 1;
            continue;
        }
        search_E(Elist[i], &Efac[i]);
#ifdef _OPENMP
        #pragma omp atomic write
#endif
        last_idx = i;
    }

    double t1 = wall_time();
    i64 E_reached = (last_idx >= 0) ? Elist[last_idx] : 0;
    /* If we finished all, report Emax */
    int finished = !stop;
    if (finished) E_reached = Emax;

    printf("\n==== summary ====\n");
    printf("Emax requested: %" PRId64 "\n", Emax);
    printf("search finished: %s\n", finished ? "yes, complete to Emax" : "no, time limit");
    printf("E reached (approx last scheduled): %" PRId64 "\n", E_reached);
    /* more honest bound: max E actually processed if incomplete is messy with dynamic schedule;
       also print min unprocessed if any — simpler: if finished, Emax; else scan is unreliable.
       We'll also print how many E were in the list up to various thresholds. */
    printf("candidates scanned (list size %d)\n", nE);
    printf("runtime: %.3f seconds\n", t1 - t0);
    printf("raw hits (incl. symmetries/multiples): %d\n", n_hits_raw);
    printf("distinct primitive grids: %d\n", nfound);
    int got1105 = 0;
    for (int i = 0; i < nfound; i++) {
        Grid *g = &found[i];
        printf("  [%d] E=%" PRId64 "  d=%" PRId64 "  d/T=%.6f (%.4f%%)\n    ",
               i, g->E, g->d, g->d / (3.0 * g->E * g->E), g->pct);
        for (int k = 0; k < 9; k++) printf("%" PRId64 "%s", g->roots[k], (k==8)?"\n":" ");
        if (g->E == 1105) got1105 = 1;
    }
    if (Emax >= 1105 && !got1105) {
        printf("ERROR: failed to re-find the 1105 grid\n");
        return 2;
    }
    if (got1105) printf("verified: re-found the 1105 grid\n");
    return 0;
}
