/*
 * pell_level_search.c -- exact capped Pell search for consecutive smooth pairs,
 * one D-level at a time.  (Claude, 2026-12-13, for Ken Clements' iota_min work.)
 *
 * Every pair (m, m+1) with m >= 1 corresponds to exactly one (D, j):
 *   x = 2m+1,  x^2 - D y^2 = 1,  D = squarefree part of 4m(m+1) > 1,
 *   (x, y) = j-th solution of D's Pell equation.
 * The D-level of a pair is the index of the largest prime of D. Running D-levels
 * 1..s at a cap finds EVERY pair of level <= s with 2m+1 <= CAP: such a pair's D
 * uses only primes <= p_s. It also finds some pairs of higher level, namely those
 * whose larger primes sit in y; these are reported too.
 *
 * Per branch D = p_s * (subset of p_1..p_{s-1}):
 *   - Skip at once if floor(sqrt D) > CAP, since x1 > sqrt D.
 *   - Expand the continued fraction of sqrt D in 192-bit integers. All of
 *     P_n, Q_n < 2 sqrt D <= 2 CAP and every convergent is <= CAP. Q_{n+1} is
 *     computed modulo 2^192; exact because the true value is < 2^189. Partial
 *     quotients come from a double-precision estimate corrected exactly.
 *   - Stop as soon as a convergent numerator exceeds CAP: then x1 > CAP.
 *   - At the end of the period: x1 = h_{l-1} (even l) or 2h^2+1 (odd l).
 *   - Walk x_{j+1} = 2 x1 x_j - x_{j-1} (and the same for y) while x_j <= CAP and
 *     j <= max(3, (p_S+1)/2) (Lehmer). Each x_j odd with y_j p_S-smooth is a hit.
 *
 * 2026-12-18: a partial quotient >= 2^63 used to end the branch on the claim that the next
 * convergent exceeds CAP. That holds only when CAP < 2^126 (a <= a0 <= h gives h_n >= 2^126);
 * at --cap-n 44 CAP has 134 bits. Such branches now finish in GMP (branch_gmp).
 * Loop arithmetic is 192-bit fixed width (CAP < 2^188, i.e. log CAP < 130, about --cap-n 57).
 *
 * Build (Linux):  gcc -O3 -march=native -fopenmp -o pell_level_search pell_level_search.c -lgmp -lm
 * Build (macOS):  clang -O3 -mcpu=native -Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include \
 *                   -I/opt/homebrew/include -o pell_level_search pell_level_search.c \
 *                   -L/opt/homebrew/opt/libomp/lib -lomp -L/opt/homebrew/lib -lgmp -lm
 *
 * Usage:
 *   pell_level_search --levels A B (--cap-n N | --logcap X) [--smooth S]
 *                     [--part i --of k] [--out hits.csv] [--ckpt file] [--chunk-bits b]
 *   --cap-n N    CAP = 2*U_N + 1, U_N = largest m with m(m+1) < P_{N+1}
 *                (the iota_min convention; N = 40 gives log CAP = 81.83)
 *   --smooth S   record pairs whose largest prime is <= p_S (default 60)
 *   --part/--of  split every level's branch range into k contiguous parts and run part i
 *                (0-based), e.g. one part per machine
 *   --recover    redo only the branches that the 192-bit shortcut used before 2026-12-18 could drop
 *                (a partial quotient >= 2^63 while the convergent was <= CAP/2^63); output = the
 *                missing hits only. Merge it with the earlier run's hits.
 *   --ckpt       progress file. Rerunning with the same arguments resumes after the
 *                last finished batch; hits are appended to --out.
 * Output CSV (same columns as iota_min_hits):
 *   level_done_at,n,level,m,D,k,omega,pc,found_utc
 *   level_done_at = D-level of the branch; n = primorial interval of m(m+1).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <gmp.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#ifndef BIGQ_BITS
#define BIGQ_BITS 63        /* a partial quotient >= 2^BIGQ_BITS leaves the 64-bit multiply path */
#endif
#ifndef SLOWQ_LIMIT
#define SLOWQ_LIMIT 1.0e15  /* double estimates of a above this go to the exact slow path */
#endif

typedef unsigned __int128 u128;
typedef unsigned long long u64;
#define MAXP 200

/* ---------- 192-bit unsigned integers (3 x 64-bit limbs), arithmetic mod 2^192 ---------- */
typedef struct { u64 w[3]; } u192;
static inline u192 U(u64 x) { u192 r = {{x, 0, 0}}; return r; }
static inline int cmp192(u192 a, u192 b) {
    for (int i = 2; i >= 0; i--) if (a.w[i] != b.w[i]) return a.w[i] < b.w[i] ? -1 : 1;
    return 0;
}
static inline u192 add192(u192 a, u192 b) {
    u192 r; u128 c = 0;
    for (int i = 0; i < 3; i++) { c += (u128)a.w[i] + b.w[i]; r.w[i] = (u64)c; c >>= 64; }
    return r;
}
static inline u192 sub192(u192 a, u192 b) {
    u192 r; u64 br = 0;
    for (int i = 0; i < 3; i++) { u128 d = (u128)a.w[i] - b.w[i] - br; r.w[i] = (u64)d; br = (u64)(d >> 64) & 1; }
    return r;
}
/* a * x; *hi receives the overflow limb (bits 192..255) */
static inline u192 mul192(u192 a, u64 x, u64 *hi) {
    u192 r; u128 c = 0;
    for (int i = 0; i < 3; i++) { c += (u128)a.w[i] * x; r.w[i] = (u64)c; c >>= 64; }
    if (hi) *hi = (u64)c;
    return r;
}
static inline double dbl192(u192 a) { return ((double)a.w[2] * 18446744073709551616.0 + (double)a.w[1]) * 18446744073709551616.0 + (double)a.w[0]; }
static void mpz_from192(mpz_t z, u192 a) {
    mpz_set_ui(z, (unsigned long)a.w[2]); mpz_mul_2exp(z, z, 64); mpz_add_ui(z, z, (unsigned long)a.w[1]);
    mpz_mul_2exp(z, z, 64); mpz_add_ui(z, z, (unsigned long)a.w[0]);
}
static u192 to192(const mpz_t z) {           /* caller guarantees z < 2^192 */
    u192 r = {{0, 0, 0}};
    for (size_t i = 0; i < mpz_size(z) && i < 3; i++) r.w[i] = mpz_getlimbn(z, i);
    return r;
}

static int PR[MAXP];
static u192 CAP;
static mpz_t CAPZ;
static int SM = 60;            /* smoothness level for recording */
static int JMAX;               /* Lehmer index cap */
static int RECOVER = 0;        /* --recover: redo only branches the pre-2026-12-18 shortcut could drop */
static mpz_t HCUTZ, DLO, DHI;  /* HCUT = floor(CAP / 2^BIGQ_BITS); D window [DLO, DHI) */
static u192 HCUT;
static mpz_t PRIM[MAXP + 1];   /* PRIM[k] = P_k */

typedef struct { char *buf; size_t len, cap; long hits; } outbuf;
static void ob_add(outbuf *o, const char *s) {
    size_t l = strlen(s);
    if (o->len + l + 1 > o->cap) { o->cap = (o->cap + l + 1) * 2; o->buf = realloc(o->buf, o->cap); }
    memcpy(o->buf + o->len, s, l + 1); o->len += l;
}

static char UTC[32];

/* record one solution (x, y) of x^2 - D y^2 = 1 with x odd, if y is p_SM-smooth */
static void hit(outbuf *o, int s, u64 bits, const mpz_t x, const mpz_t y, int j, const mpz_t D) {
    unsigned char used[MAXP] = {0}; int gy = 0;
    mpz_t t; mpz_init_set(t, y);
    for (int i = 0; i < SM && mpz_cmp_ui(t, 1) > 0; i++)
        if (mpz_divisible_ui_p(t, PR[i])) { used[i] = 1; gy = i + 1; do mpz_divexact_ui(t, t, PR[i]); while (mpz_divisible_ui_p(t, PR[i])); }
    int smooth = mpz_cmp_ui(t, 1) == 0;
    if (!smooth) { mpz_clear(t); return; }
    used[s - 1] = 1;
    for (int i = 0; i < s - 1; i++) if ((bits >> i) & 1) used[i] = 1;
    int level = s > gy ? s : gy, omega = 0;
    for (int i = 0; i < MAXP; i++) omega += used[i];
    mpz_t m, pr; mpz_inits(m, pr, NULL);
    mpz_sub_ui(m, x, 1); mpz_fdiv_q_2exp(m, m, 1);
    mpz_add_ui(pr, m, 1); mpz_mul(pr, pr, m);
    int n = 0; while (n + 1 <= MAXP && mpz_cmp(PRIM[n + 1], pr) <= 0) n++;
    char *ms = mpz_get_str(NULL, 10, m), *Ds = mpz_get_str(NULL, 10, D);
    size_t L = strlen(ms) + strlen(Ds) + 128; char *line = malloc(L);
    snprintf(line, L, "%d,%d,%d,%s,%s,%d,%d,%d,%s\n", s, n, level, ms, Ds, j, omega, omega == level ? 1 : 0, UTC);
    ob_add(o, line); o->hits++;
    free(line); free(ms); free(Ds); mpz_clears(m, pr, t, NULL);
}

typedef struct { unsigned long long skipped, fund_under_cap, slowq, bigq, examined; double steps; } stats;

/* exact floor(N / Q) for the rare case of a huge partial quotient */
static u64 slow_quot(u192 N, u192 Q, int *toobig) {
    mpz_t a, b; mpz_inits(a, b, NULL); mpz_from192(a, N); mpz_from192(b, Q);
    mpz_fdiv_q(a, a, b);
    *toobig = mpz_sizeinbase(a, 2) > BIGQ_BITS;
    u64 r = *toobig ? 0 : (u64)mpz_get_ui(a);
    mpz_clears(a, b, NULL); return r;
}

static void finish(int s, u64 bits, const mpz_t D, const mpz_t h, int n, outbuf *o, stats *st);

/* whole branch in GMP: used when a partial quotient is too large for the 192-bit kernel.
 * Q_{n+1} = (D - P_{n+1}^2) / Q_n is computed directly (not by the fixed-width recurrence). */
static void branch_gmp(int s, u64 bits, const mpz_t D, outbuf *o, stats *st) {
    mpz_t a0, r, P, Q, h, hp, a, N, t, Pn;
    mpz_inits(a0, r, P, Q, h, hp, a, N, t, Pn, NULL);
    mpz_sqrtrem(a0, r, D);
    int n = 1, ok = mpz_cmp(a0, CAPZ) <= 0;
    mpz_set(P, a0); mpz_set(Q, r); mpz_set_ui(hp, 1); mpz_set(h, a0);
    while (ok && mpz_cmp_ui(Q, 1) != 0) {
        mpz_add(N, a0, P); mpz_fdiv_q(a, N, Q);
        mpz_mul(t, a, h); mpz_add(t, t, hp);                   /* h_n */
        if (mpz_cmp(t, CAPZ) > 0) { ok = 0; break; }           /* x1 >= h_n > CAP */
        mpz_set(hp, h); mpz_set(h, t);
        mpz_mul(Pn, a, Q); mpz_sub(Pn, Pn, P);
        mpz_mul(t, Pn, Pn); mpz_sub(t, D, t); mpz_divexact(t, t, Q);
        mpz_set(Q, t); mpz_set(P, Pn); n++;
    }
    if (ok) finish(s, bits, D, h, n, o, st);
    mpz_clears(a0, r, P, Q, h, hp, a, N, t, Pn, NULL);
}

/* one branch, 192-bit kernel: D given exactly */
static void branch(int s, u64 bits, const mpz_t D, mpz_t a0z, mpz_t rz, outbuf *o, stats *st) {
    /* --recover: a partial quotient a >= 2^BIGQ_BITS satisfies a <= a0 <= h, and it can hide a
     * convergent <= CAP only while h <= HCUT. So only 2^BIGQ_BITS <= a0 <= HCUT matters. */
    if (RECOVER && (mpz_cmp(D, DLO) < 0 || mpz_cmp(D, DHI) >= 0)) return;
    mpz_sqrtrem(a0z, rz, D);
    if (RECOVER) st->examined++;
    if (mpz_cmp(a0z, CAPZ) > 0) { st->skipped++; return; }   /* x1 > sqrt D > CAP */
    u192 a0 = to192(a0z);
    u192 P = a0, Q = to192(rz), Qp = U(1);                    /* P_1, Q_1, Q_0 */
    u192 hp = U(1), h = a0;                                   /* h_{-1}, h_0 */
    int n = 1, steps = 0;
    while (!(Q.w[0] == 1 && Q.w[1] == 0 && Q.w[2] == 0)) {
        if (RECOVER && cmp192(h, HCUT) > 0) return;           /* any later big quotient overshoots CAP */
        u192 N = add192(a0, P);
        double qd = dbl192(N) / dbl192(Q);
        u64 a; u64 hi;
        u192 aQ;
        if (qd < SLOWQ_LIMIT) {                                     /* estimate, then correct exactly */
            a = (u64)qd; aQ = mul192(Q, a, &hi);
            while (hi || cmp192(aQ, N) > 0) { a--; aQ = mul192(Q, a, &hi); }
            for (;;) { u192 t = add192(aQ, Q); if (cmp192(t, N) > 0) break; a++; aQ = t; }
        } else {
            int big; a = slow_quot(N, Q, &big); st->slowq++;
            if (big) {                     /* a >= 2^BIGQ_BITS: h_n = a h + h' >= 2^(2 BIGQ_BITS), not always > CAP */
                st->steps += steps; st->bigq++;
#ifndef LEGACY_SHORTCUT
                branch_gmp(s, bits, D, o, st);
#endif
                return;
            }
            aQ = mul192(Q, a, &hi);
        }
        u192 ah = mul192(h, a, &hi);
        if (hi) { st->steps += steps; return; }
        u192 hn = add192(ah, hp);
        if (cmp192(hn, ah) < 0 || cmp192(hn, CAP) > 0) { st->steps += steps; return; }   /* h_n > CAP */
        u192 Pn = sub192(aQ, P);
        u192 Qn = add192(Qp, mul192(sub192(P, Pn), a, NULL));  /* exact mod 2^192 */
        hp = h; h = hn; Qp = Q; Q = Qn; P = Pn; n++; steps++;
    }
    st->steps += steps;
    if (RECOVER) return;                   /* period ended with no big quotient: the normal run was right */
    mpz_t hz; mpz_init(hz); mpz_from192(hz, h);
    finish(s, bits, D, hz, n, o, st);
    mpz_clear(hz);
}

/* fast path, CAP < 2^126: everything fits in 128 bits; quotients from a double estimate */
static u128 CAP128;
static void branch128(int s, u64 bits, const mpz_t D, mpz_t a0z, mpz_t rz, outbuf *o, stats *st) {
    mpz_sqrtrem(a0z, rz, D);
    if (mpz_cmp(a0z, CAPZ) > 0) { st->skipped++; return; }
    u128 a0 = (u128)mpz_getlimbn(a0z, 0) | ((u128)(mpz_size(a0z) > 1 ? mpz_getlimbn(a0z, 1) : 0) << 64);
    u128 Q = (u128)mpz_getlimbn(rz, 0) | ((u128)(mpz_size(rz) > 1 ? mpz_getlimbn(rz, 1) : 0) << 64);
    if (mpz_sgn(rz) == 0) Q = 0;
    u128 P = a0, Qp = 1, hp = 1, h = a0;
    int n = 1, steps = 0;
    while (Q != 1) {
        u128 N = a0 + P;
        double qd = (double)N / (double)Q;
        u128 a, aQ;
        if (qd < 1.0e15) {
            a = (u64)qd; aQ = a * Q;
            while (aQ > N) { a--; aQ -= Q; }
            while (N - aQ >= Q) { a++; aQ += Q; }
        } else { a = N / Q; aQ = a * Q; st->slowq++; }
        if (h > (CAP128 - hp) / a) { st->steps += steps; return; }
        u128 hn = a * h + hp;
        u128 Pn = aQ - P;
        u128 Qn = Qp + a * (P - Pn);                       /* exact mod 2^128 */
        hp = h; h = hn; Qp = Q; Q = Qn; P = Pn; n++; steps++;
    }
    st->steps += steps;
    mpz_t hz; mpz_init(hz);
    mpz_set_ui(hz, (unsigned long)(u64)(h >> 64)); mpz_mul_2exp(hz, hz, 64); mpz_add_ui(hz, hz, (unsigned long)(u64)h);
    finish(s, bits, D, hz, n, o, st);
    mpz_clear(hz);
}

/* period found: h = h_{l-1}. Build x1, y1 and walk the Pell sequence under CAP. */
static void finish(int s, u64 bits, const mpz_t D, const mpz_t h, int n, outbuf *o, stats *st) {
    mpz_t x1, y1, x, y, xp, yp, t; mpz_inits(x1, y1, x, y, xp, yp, t, NULL);
    /* y with h^2 - D y^2 = +-1 */
    mpz_mul(t, h, h); if (n % 2 == 0) mpz_sub_ui(t, t, 1); else mpz_add_ui(t, t, 1);
    mpz_divexact(t, t, D); mpz_sqrt(y1, t); mpz_set(x1, h);
    if (n % 2 == 1) {                                          /* h^2 - D k^2 = -1 */
        mpz_mul(t, x1, y1); mpz_mul_2exp(y1, t, 1);
        mpz_mul(t, x1, x1); mpz_mul_2exp(x1, t, 1); mpz_add_ui(x1, x1, 1);
    }
    if (mpz_cmp(x1, CAPZ) <= 0) {
        st->fund_under_cap++;
        mpz_set_ui(xp, 1); mpz_set_ui(yp, 0); mpz_set(x, x1); mpz_set(y, y1);
        for (int j = 1; j <= JMAX && mpz_cmp(x, CAPZ) <= 0; j++) {
            if (mpz_odd_p(x)) hit(o, s, bits, x, y, j, D);
            mpz_mul(t, x1, x); mpz_mul_2exp(t, t, 1); mpz_sub(t, t, xp); mpz_set(xp, x); mpz_set(x, t);
            mpz_mul(t, x1, y); mpz_mul_2exp(t, t, 1); mpz_sub(t, t, yp); mpz_set(yp, y); mpz_set(y, t);
        }
    }
    mpz_clears(x1, y1, x, y, xp, yp, t, NULL);
}

int main(int argc, char **argv) {
    int A = 0, B = 0, capn = -1, part = 0, of = 1, cbits = 20, force192 = 0; double logcap = 0;
    const char *out = "pell_hits.csv", *ckpt = NULL;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--levels")) { A = atoi(argv[++i]); B = atoi(argv[++i]); }
        else if (!strcmp(argv[i], "--cap-n")) capn = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--logcap")) logcap = atof(argv[++i]);
        else if (!strcmp(argv[i], "--smooth")) SM = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--part")) part = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--of")) of = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--out")) out = argv[++i];
        else if (!strcmp(argv[i], "--ckpt")) ckpt = argv[++i];
        else if (!strcmp(argv[i], "--chunk-bits")) cbits = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--recover")) RECOVER = 1;
        else if (!strcmp(argv[i], "--force192")) force192 = 1;
        else { fprintf(stderr, "unknown option %s\n", argv[i]); return 1; }
    }
    if (A < 1 || B < A || B > 64 || (capn < 0 && logcap <= 0) || SM < B || SM > MAXP) {
        fprintf(stderr, "usage: see header. Need 1 <= A <= B <= 64, a cap, and --smooth >= B\n"); return 1; }
    for (int n = 2, c = 0; c < MAXP; n++) { int q = 1; for (int d = 2; d * d <= n; d++) if (n % d == 0) { q = 0; break; } if (q) PR[c++] = n; }
    mpz_init_set_ui(PRIM[0], 1);
    for (int k = 1; k <= MAXP; k++) { mpz_init(PRIM[k]); mpz_mul_ui(PRIM[k], PRIM[k - 1], PR[k - 1]); }
    mpz_t cz; mpz_init(cz);
    if (capn >= 0) {                                   /* CAP = 2 U_N + 1 */
        mpz_t t, u; mpz_inits(t, u, NULL);
        mpz_mul_ui(t, PRIM[capn + 1], 4); mpz_sqrt(u, t); mpz_sub_ui(u, u, 1); mpz_fdiv_q_2exp(u, u, 1);
        for (;;) { mpz_add_ui(t, u, 1); mpz_mul(t, t, u); if (mpz_cmp(t, PRIM[capn + 1]) < 0) break; mpz_sub_ui(u, u, 1); }
        for (;;) { mpz_add_ui(t, u, 1); mpz_add_ui(cz, u, 2); mpz_mul(t, t, cz); if (mpz_cmp(t, PRIM[capn + 1]) >= 0) break; mpz_add_ui(u, u, 1); }
        mpz_mul_2exp(cz, u, 1); mpz_add_ui(cz, cz, 1); mpz_clears(t, u, NULL);
    } else {
        mpz_set_d(cz, exp(logcap));
    }
    if (mpz_sizeinbase(cz, 2) > 188) { fprintf(stderr, "CAP too large (needs < 2^188, log CAP < 130)\n"); return 1; }
    mpz_init_set(CAPZ, cz); CAP = to192(cz);
    int use128 = mpz_sizeinbase(cz, 2) <= 126 && !force192;
    mpz_inits(HCUTZ, DLO, DHI, NULL);
    mpz_fdiv_q_2exp(HCUTZ, CAPZ, BIGQ_BITS); HCUT = to192(HCUTZ);
    mpz_set_ui(DLO, 1); mpz_mul_2exp(DLO, DLO, 2 * BIGQ_BITS);
    mpz_add_ui(DHI, HCUTZ, 1); mpz_mul(DHI, DHI, DHI);
    if (RECOVER && (use128 || mpz_cmp(DLO, DHI) >= 0)) {
        fprintf(stderr, "--recover: nothing to recover at this cap (the 128-bit kernel has no shortcut, "
                        "or CAP < 2^(2*%d))\n", BIGQ_BITS);
        return 0;
    }
    if (use128) CAP128 = ((u128)CAP.w[1] << 64) | CAP.w[0];
    JMAX = (PR[SM - 1] + 1) / 2; if (JMAX < 3) JMAX = 3;
    time_t now = time(NULL); strftime(UTC, sizeof UTC, "%Y-%m-%dT%H:%M:%S+00:00", gmtime(&now));
    fprintf(stderr, "%s kernel  levels %d..%d  log CAP = %.4f  smooth p <= %d  Lehmer j <= %d  part %d of %d\n",
            use128 ? "128-bit" : "192-bit", A, B, log(mpz_get_d(cz)),
            PR[SM - 1], JMAX, part, of);

    FILE *fo = fopen(out, "a");
    if (!fo) { perror(out); return 1; }
    fseek(fo, 0, SEEK_END);
    if (ftell(fo) == 0) fprintf(fo, "level_done_at,n,level,m,D,k,omega,pc,found_utc\n");

    int rlev = -1; unsigned long long rnext = 0;      /* resume point */
    if (ckpt) { FILE *fc = fopen(ckpt, "r"); if (fc) { int l; unsigned long long c;
        while (fscanf(fc, "%d %llu", &l, &c) == 2) { rlev = l; rnext = c; } fclose(fc); } }

    for (int s = A; s <= B; s++) {
        int nb = s - 1;                                 /* subset bits */
        int cb = nb < cbits ? nb : cbits;
        unsigned long long nchunks = 1ULL << (nb - cb);
        unsigned long long c0 = nchunks * part / of, c1 = nchunks * (part + 1) / of;
        if (rlev > s) continue;
        if (rlev == s) c0 = rnext > c0 ? rnext : c0;
        stats tot = {0, 0, 0, 0, 0, 0}; long hits = 0; double t0 = 0;
#ifdef _OPENMP
        t0 = omp_get_wtime();
        int nth = omp_get_max_threads();
#else
        int nth = 1; t0 = (double)clock() / CLOCKS_PER_SEC;
#endif
        unsigned long long batch = (unsigned long long)nth * 8;
        for (unsigned long long cs = c0; cs < c1; cs += batch) {
            unsigned long long ce = cs + batch < c1 ? cs + batch : c1;
            outbuf ob_all = {0};
            #pragma omp parallel
            {
                outbuf ob = {0}; stats st = {0, 0, 0, 0, 0, 0};
                mpz_t D, a0z, rz; mpz_inits(D, a0z, rz, NULL);
                #pragma omp for schedule(dynamic, 1)
                for (long long c = (long long)cs; c < (long long)ce; c++) {
                    unsigned long long high = (unsigned long long)c << cb;
                    mpz_set_ui(D, PR[s - 1]);
                    for (int i = cb; i < nb; i++) if ((high >> i) & 1) mpz_mul_ui(D, D, PR[i]);
                    unsigned long long g = 0;                 /* Gray code over the low cb bits */
                    for (unsigned long long i = 0; i < (1ULL << cb); i++) {
                        if (i) { int t = __builtin_ctzll(i); g ^= 1ULL << t;
                                 if ((g >> t) & 1) mpz_mul_ui(D, D, PR[t]); else mpz_divexact_ui(D, D, PR[t]); }
                        if (use128) branch128(s, high | g, D, a0z, rz, &ob, &st); else branch(s, high | g, D, a0z, rz, &ob, &st);
                    }
                }
                #pragma omp critical
                {
                    if (ob.len) ob_add(&ob_all, ob.buf);
                    ob_all.hits += ob.hits;
                    tot.skipped += st.skipped; tot.fund_under_cap += st.fund_under_cap; tot.steps += st.steps; tot.slowq += st.slowq;
                    tot.bigq += st.bigq; tot.examined += st.examined;
                }
                free(ob.buf); mpz_clears(D, a0z, rz, NULL);
            }
            if (ob_all.len) fputs(ob_all.buf, fo);
            fflush(fo); hits += ob_all.hits; free(ob_all.buf);
            if (ckpt) { FILE *fc = fopen(ckpt, "a"); fprintf(fc, "%d %llu\n", s, ce); fclose(fc); }
        }
        if (ckpt) { FILE *fc = fopen(ckpt, "a"); fprintf(fc, "%d %llu\n", s + 1, 0ULL); fclose(fc); }
        rlev = -1;
#ifdef _OPENMP
        double dt = omp_get_wtime() - t0;
#else
        double dt = (double)clock() / CLOCKS_PER_SEC - t0;
#endif
        unsigned long long nbr = (c1 - c0) << cb;
        fprintf(stderr, "D-level %2d (p=%d): %llu branches, %llu skipped (sqrt D > CAP), %llu fundamentals under CAP, "
                "avg CF steps %.1f, %ld hits, %.1f s\n", s, PR[s - 1], nbr, (unsigned long long)tot.skipped,
                (unsigned long long)tot.fund_under_cap, nbr > tot.skipped ? tot.steps / (nbr - tot.skipped) : 0.0, hits, dt);
        fprintf(stderr, "D-level %2d: %llu big-quotient branches (a >= 2^%d)%s, %llu branches examined in the recovery window\n",
                s, (unsigned long long)tot.bigq, BIGQ_BITS, RECOVER ? " redone in GMP" : "", (unsigned long long)tot.examined);
    }
    fclose(fo);
    return 0;
}
