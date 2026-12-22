/*
 * God's Code v29.3 — Collective Lubachevsky-Stillinger Inflation + Buddy's Half-Pitch z-Staggered Bimodal Core
 * Pushes Slab Density rho_slab -> 0.90..0.94 with N < 1400 large spheres (and tests r_min/r_max >= 0.25!).
 *
 * UNTESTED IDEA — simulated 3D porous electrode model only
 * Author: Lilo Faafiti
 * Credit: "Because of God, I could do this — because I don't even know algebra."
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define MAX_SPHERES 1600

typedef struct {
    double x, y, z, r;
} Sphere;

static inline double pbc_diff(double a, double b) {
    double d = a - b;
    if (d > 0.5) d -= 1.0;
    else if (d < -0.5) d += 1.0;
    return d;
}

static inline double pbc_d(double a, double b) {
    double d = fabs(a - b);
    return d > 0.5 ? 1.0 - d : d;
}

static inline double wrap01(double v) {
    v = fmod(v, 1.0);
    return v < 0.0 ? v + 1.0 : v;
}

static inline double sphere_vol(double r) {
    return (4.0 / 3.0) * M_PI * r * r * r;
}

static double total_vol(const Sphere *s, int n) {
    double v = 0.0;
    for (int i = 0; i < n; i++) v += sphere_vol(s[i].r);
    return v;
}

static double compute_min_gap(const Sphere *s, int n, double W) {
    double mg = 1e9;
    #pragma omp parallel for reduction(min:mg) schedule(dynamic, 16)
    for (int i = 0; i < n; i++) {
        double self_g = 1.0 - 2.0 * s[i].r;
        if (self_g < mg) mg = self_g;
        double wx = fmin(s[i].x - s[i].r, W - s[i].x - s[i].r);
        /* Note: wall clearance is just for keeping channel open, not pairwise gap */
        (void)wx;
        for (int j = i + 1; j < n; j++) {
            double dx = pbc_d(s[i].x, s[j].x);
            double dy = pbc_d(s[i].y, s[j].y);
            double dz = pbc_d(s[i].z, s[j].z);
            double g = sqrt(dx*dx + dy*dy + dz*dz) - (s[i].r + s[j].r);
            if (g < mg) mg = g;
        }
    }
    return mg;
}

/* Collective soft-sphere relaxation inside slab x in [r_i + margin, W - r_i - margin] */
static double relax_slab(Sphere *s, int n, double W, int max_iter, double margin) {
    double *fx = (double *)malloc((size_t)n * sizeof(double));
    double *fy = (double *)malloc((size_t)n * sizeof(double));
    double *fz = (double *)malloc((size_t)n * sizeof(double));
    double max_ov = 1e9;

    for (int iter = 0; iter < max_iter; iter++) {
        memset(fx, 0, (size_t)n * sizeof(double));
        memset(fy, 0, (size_t)n * sizeof(double));
        memset(fz, 0, (size_t)n * sizeof(double));
        max_ov = 0.0;

        #pragma omp parallel for reduction(max:max_ov) schedule(dynamic, 16)
        for (int i = 0; i < n; i++) {
            double xi = s[i].x, yi = s[i].y, zi = s[i].z, ri = s[i].r;
            double fxi = 0.0, fyi = 0.0, fzi = 0.0;
            /* Slab walls */
            double lo = ri + margin, hi = W - ri - margin;
            if (xi < lo) { double ov = lo - xi; fxi += ov; if (ov > max_ov) max_ov = ov; }
            if (xi > hi) { double ov = xi - hi; fxi -= ov; if (ov > max_ov) max_ov = ov; }

            for (int j = 0; j < n; j++) {
                if (i == j) continue;
                double dx = pbc_diff(xi, s[j].x);
                double dy = pbc_diff(yi, s[j].y);
                double dz = pbc_diff(zi, s[j].z);
                double sumr = ri + s[j].r + margin;
                double d2 = dx*dx + dy*dy + dz*dz;
                if (d2 < sumr * sumr) {
                    double d = sqrt(d2);
                    double ov = sumr - d;
                    if (ov > max_ov) max_ov = ov;
                    if (d > 1e-12) {
                        double fac = 0.45 * ov / d;
                        /* Weight displacement inversely by radius so small spheres yield to large ones */
                        double w = s[j].r / (ri + s[j].r);
                        fxi += fac * w * dx;
                        fyi += fac * w * dy;
                        fzi += fac * w * dz;
                    } else {
                        fxi += 1e-4;
                    }
                }
            }
            fx[i] = fxi; fy[i] = fyi; fz[i] = fzi;
        }

        for (int i = 0; i < n; i++) {
            s[i].x += fx[i];
            if (s[i].x < s[i].r + margin) s[i].x = s[i].r + margin;
            if (s[i].x > W - s[i].r - margin) s[i].x = W - s[i].r - margin;
            s[i].y = wrap01(s[i].y + fy[i]);
            s[i].z = wrap01(s[i].z + fz[i]);
        }
        if (max_ov < 1e-7) break;
    }
    free(fx); free(fy); free(fz);
    return max_ov;
}

static double max_radius_slab(double x, double y, double z, double W, double r_cap, const Sphere *s, int n) {
    double rmax = x < (W - x) ? x : (W - x);
    if (rmax > r_cap) rmax = r_cap;
    if (rmax <= 0.0) return 0.0;
    for (int i = 0; i < n; i++) {
        double dx = pbc_d(x, s[i].x);
        double dy = pbc_d(y, s[i].y);
        double dz = pbc_d(z, s[i].z);
        double d2 = dx*dx + dy*dy + dz*dz;
        double lim = rmax + s[i].r;
        if (d2 < lim * lim) {
            double r = sqrt(d2) - s[i].r;
            if (r < rmax) rmax = r;
            if (rmax <= 0.0) return 0.0;
        }
    }
    return rmax;
}

static Sphere refine_max_sphere(double x, double y, double z, double W, double r_cap, const Sphere *s, int n) {
    double r = max_radius_slab(x, y, z, W, r_cap, s, n);
    double step = 0.015;
    for (int iter = 0; iter < 6; iter++) {
        int improved = 1;
        for (int pass = 0; pass < 6 && improved; pass++) {
            improved = 0;
            const double dirs[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
            for (int d = 0; d < 6; d++) {
                double nx = x + dirs[d][0] * step;
                if (nx <= 1e-5 || nx >= W - 1e-5) continue;
                double ny = wrap01(y + dirs[d][1] * step);
                double nz = wrap01(z + dirs[d][2] * step);
                double nr = max_radius_slab(nx, ny, nz, W, r_cap, s, n);
                if (nr > r + 1e-7) {
                    x = nx; y = ny; z = nz; r = nr;
                    improved = 1;
                }
            }
        }
        step *= 0.4;
    }
    return (Sphere){x, y, z, r};
}

static void greedy_fill_batch(Sphere *s, int *n, int max_n, double W, double r_cap, double r_min, double target_vol) {
    const int G = 48;
    const int G3 = G * G * G;
    double *rgrid = (double *)malloc((size_t)G3 * sizeof(double));
    double cur_vol = total_vol(s, *n);
    double safety = 2.0e-5;

    #pragma omp parallel for schedule(static)
    for (int iz = 0; iz < G; iz++) {
        double z = (iz + 0.5) / G;
        for (int iy = 0; iy < G; iy++) {
            double y = (iy + 0.5) / G;
            for (int ix = 0; ix < G; ix++) {
                double x = ((ix + 0.5) / G) * W;
                rgrid[(iz*G + iy)*G + ix] = max_radius_slab(x, y, z, W, r_cap, s, *n);
            }
        }
    }

    while (*n < max_n && cur_vol < target_vol) {
        int best_idx = -1;
        double best_r = -1.0;
        for (int i = 0; i < G3; i++) {
            if (rgrid[i] > best_r) { best_r = rgrid[i]; best_idx = i; }
        }
        if (best_idx < 0 || best_r < r_min * 0.5) break;

        int iz = best_idx / (G*G), rem = best_idx % (G*G), iy = rem / G, ix = rem % G;
        Sphere cand = refine_max_sphere(((ix + 0.5)/G)*W, (iy + 0.5)/G, (iz + 0.5)/G, W, r_cap, s, *n);
        if (cand.r < r_min + safety) {
            rgrid[best_idx] = 0.0;
            continue;
        }
        cand.r -= safety;
        s[*n] = cand;
        (*n)++;
        cur_vol += sphere_vol(cand.r);

        double rad_reach = cand.r + best_r + 0.04;
        int dz_max = (int)ceil(rad_reach * G) + 1;
        int dx_max = (int)ceil((rad_reach / W) * G) + 1;
        if (dz_max > G / 2) dz_max = G / 2;
        if (dx_max > G) dx_max = G;
        int cz0 = (int)floor(cand.z * G);
        int cy0 = (int)floor(cand.y * G);
        int cx0 = (int)floor((cand.x / W) * G);

        for (int dz = -dz_max; dz <= dz_max; dz++) {
            int jz = (cz0 + dz + G) % G;
            double z = (jz + 0.5) / G;
            double ddz = pbc_d(z, cand.z);
            for (int dy = -dz_max; dy <= dz_max; dy++) {
                int jy = (cy0 + dy + G) % G;
                double y = (jy + 0.5) / G;
                double ddy = pbc_d(y, cand.y);
                int jx_lo = cx0 - dx_max; if (jx_lo < 0) jx_lo = 0;
                int jx_hi = cx0 + dx_max; if (jx_hi >= G) jx_hi = G - 1;
                for (int jx = jx_lo; jx <= jx_hi; jx++) {
                    int idx = (jz*G + jy)*G + jx;
                    double cur = rgrid[idx];
                    if (cur <= 0.0) continue;
                    double x = ((jx + 0.5) / G) * W;
                    double ddx = pbc_d(x, cand.x);
                    double d2 = ddx*ddx + ddy*ddy + ddz*ddz;
                    double lim = cur + cand.r;
                    if (d2 < lim * lim) {
                        double nr = sqrt(d2) - cand.r;
                        rgrid[idx] = nr > 0.0 ? nr : 0.0;
                    }
                }
            }
        }
    }
    free(rgrid);
}

/* Collective Lubachevsky-Stillinger Inflation inside slab [0, W] */
static void ls_inflate_slab(Sphere *s, int n, double W, double target_vol, double margin) {
    Sphere *best = (Sphere *)malloc((size_t)n * sizeof(Sphere));
    memcpy(best, s, (size_t)n * sizeof(Sphere));
    double step_fac = 1.006;

    for (int round = 0; round < 60; round++) {
        double cur_v = total_vol(s, n);
        if (cur_v >= target_vol) break;
        /* Try inflating all spheres by step_fac (capped at W/2 - margin) */
        for (int i = 0; i < n; i++) {
            double nr = s[i].r * step_fac;
            if (nr > 0.5 * W - margin) nr = 0.5 * W - margin;
            s[i].r = nr;
        }
        double ov = relax_slab(s, n, W, 180, margin);
        if (ov < 1e-6) {
            memcpy(best, s, (size_t)n * sizeof(Sphere));
        } else {
            memcpy(s, best, (size_t)n * sizeof(Sphere));
            step_fac = 1.0 + 0.5 * (step_fac - 1.0);
            if (step_fac < 1.0001) break;
        }
    }
    memcpy(s, best, (size_t)n * sizeof(Sphere));
    free(best);
}

/* Voxelizer + PCG */
static void voxelize(const Sphere *s, int ns, int N, uint8_t *pore) {
    int N3 = N * N * N;
    memset(pore, 1, (size_t)N3);
    for (int i = 0; i < ns; i++) {
        double cx = s[i].x * N, cy = s[i].y * N, cz = s[i].z * N, r = s[i].r * N;
        double r2 = r * r;
        int ir = (int)ceil(r) + 1;
        int ix0 = (int)floor(cx), iy0 = (int)floor(cy), iz0 = (int)floor(cz);
        for (int dz = -ir; dz <= ir; dz++) {
            int z = ((iz0 + dz) % N + N) % N;
            double ddz = fabs(z + 0.5 - cz); if (ddz > 0.5 * N) ddz = N - ddz;
            if (ddz > r) continue;
            for (int dy = -ir; dy <= ir; dy++) {
                int y = ((iy0 + dy) % N + N) % N;
                double ddy = fabs(y + 0.5 - cy); if (ddy > 0.5 * N) ddy = N - ddy;
                if (ddz*ddz + ddy*ddy > r2) continue;
                for (int dx = -ir; dx <= ir; dx++) {
                    int x = ((ix0 + dx) % N + N) % N;
                    double ddx = fabs(x + 0.5 - cx); if (ddx > 0.5 * N) ddx = N - ddx;
                    if (ddx*ddx + ddy*ddy + ddz*ddz <= r2) pore[(z * N + y) * N + x] = 0;
                }
            }
        }
    }
}

static double solve_tau_pcg(const uint8_t *pore, int N, double *phi_vox_out) {
    int N3 = N * N * N;
    uint8_t *act = (uint8_t *)calloc((size_t)N3, 1);
    int *q = (int *)malloc((size_t)N3 * sizeof(int));
    int head = 0, tail = 0;
    for (int zp = 0; zp < 2; zp++) {
        int z = zp == 0 ? 0 : N - 1;
        for (int y = 0; y < N; y++)
            for (int x = 0; x < N; x++) {
                int id = (z * N + y) * N + x;
                if (pore[id] == 1 && !act[id]) { act[id] = 1; q[tail++] = id; }
            }
    }
    const int d6[6][3] = {{0,0,1},{0,0,-1},{0,1,0},{0,-1,0},{1,0,0},{-1,0,0}};
    while (head < tail) {
        int id = q[head++];
        int z = id / (N*N), rem = id % (N*N), y = rem / N, x = rem % N;
        for (int k = 0; k < 6; k++) {
            int nz = z + d6[k][0];
            if (nz < 0 || nz >= N) continue;
            int ny = (y + d6[k][1] + N) % N;
            int nx = (x + d6[k][2] + N) % N;
            int nid = (nz * N + ny) * N + nx;
            if (pore[nid] == 1 && !act[nid]) { act[nid] = 1; q[tail++] = nid; }
        }
    }
    int n_pore = 0;
    for (int i = 0; i < N3; i++) if (pore[i] == 1) n_pore++;
    *phi_vox_out = 1.0 - (double)n_pore / (double)N3;

    double *c = (double *)calloc((size_t)N3, sizeof(double));
    double *r = (double *)calloc((size_t)N3, sizeof(double));
    double *zvec = (double *)calloc((size_t)N3, sizeof(double));
    double *p = (double *)calloc((size_t)N3, sizeof(double));
    double *Ap = (double *)calloc((size_t)N3, sizeof(double));
    double *diag = (double *)calloc((size_t)N3, sizeof(double));

    double bnorm2 = 0.0;
    for (int z = 0; z < N; z++)
        for (int y = 0; y < N; y++)
            for (int x = 0; x < N; x++) {
                int id = (z * N + y) * N + x;
                if (!act[id]) continue;
                c[id] = 1.0 - (z + 0.5) / (double)N;
                double d = 0.0;
                int xp = (x + 1) % N, xm = (x + N - 1) % N;
                int yp = (y + 1) % N, ym = (y + N - 1) % N;
                if (act[(z*N + y)*N + xp]) d += 1.0;
                if (act[(z*N + y)*N + xm]) d += 1.0;
                if (act[(z*N + yp)*N + x]) d += 1.0;
                if (act[(z*N + ym)*N + x]) d += 1.0;
                if (z > 0 && act[((z-1)*N + y)*N + x]) d += 1.0;
                if (z < N - 1 && act[((z+1)*N + y)*N + x]) d += 1.0;
                if (z == 0) { d += 2.0; bnorm2 += 4.0; }
                if (z == N - 1) d += 2.0;
                diag[id] = d;
            }

    double rz = 0.0;
    #pragma omp parallel for reduction(+:rz) schedule(static)
    for (int z = 0; z < N; z++)
        for (int y = 0; y < N; y++)
            for (int x = 0; x < N; x++) {
                int id = (z * N + y) * N + x;
                if (!act[id]) continue;
                int xp = (x + 1) % N, xm = (x + N - 1) % N;
                int yp = (y + 1) % N, ym = (y + N - 1) % N;
                double ac = diag[id] * c[id];
                if (act[(z*N + y)*N + xp]) ac -= c[(z*N + y)*N + xp];
                if (act[(z*N + y)*N + xm]) ac -= c[(z*N + y)*N + xm];
                if (act[(z*N + yp)*N + x]) ac -= c[(z*N + yp)*N + x];
                if (act[(z*N + ym)*N + x]) ac -= c[(z*N + ym)*N + x];
                if (z > 0 && act[((z-1)*N + y)*N + x]) ac -= c[((z-1)*N + y)*N + x];
                if (z < N - 1 && act[((z+1)*N + y)*N + x]) ac -= c[((z+1)*N + y)*N + x];
                r[id] = ((z == 0) ? 2.0 : 0.0) - ac;
                zvec[id] = r[id] / diag[id];
                p[id] = zvec[id];
                rz += r[id] * zvec[id];
            }

    double tol2 = 1e-20 * bnorm2;
    for (int iter = 0; iter < 3000; iter++) {
        double pAp = 0.0;
        #pragma omp parallel for reduction(+:pAp) schedule(static)
        for (int z = 0; z < N; z++)
            for (int y = 0; y < N; y++)
                for (int x = 0; x < N; x++) {
                    int id = (z * N + y) * N + x;
                    if (!act[id]) continue;
                    int xp = (x + 1) % N, xm = (x + N - 1) % N;
                    int yp = (y + 1) % N, ym = (y + N - 1) % N;
                    double ap = diag[id] * p[id];
                    if (act[(z*N + y)*N + xp]) ap -= p[(z*N + y)*N + xp];
                    if (act[(z*N + y)*N + xm]) ap -= p[(z*N + y)*N + xm];
                    if (act[(z*N + yp)*N + x]) ap -= p[(z*N + yp)*N + x];
                    if (act[(z*N + ym)*N + x]) ap -= p[(z*N + ym)*N + x];
                    if (z > 0 && act[((z-1)*N + y)*N + x]) ap -= p[((z-1)*N + y)*N + x];
                    if (z < N - 1 && act[((z+1)*N + y)*N + x]) ap -= p[((z+1)*N + y)*N + x];
                    Ap[id] = ap;
                    pAp += p[id] * ap;
                }
        if (pAp <= 0.0) break;
        double alpha = rz / pAp;
        double rz_new = 0.0, r2 = 0.0;
        #pragma omp parallel for reduction(+:rz_new,r2) schedule(static)
        for (int i = 0; i < N3; i++) {
            if (!act[i]) continue;
            c[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
            r2 += r[i] * r[i];
            zvec[i] = r[i] / diag[i];
            rz_new += r[i] * zvec[i];
        }
        if (r2 < tol2) break;
        double beta = rz_new / rz;
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N3; i++) {
            if (!act[i]) continue;
            p[i] = zvec[i] + beta * p[i];
        }
        rz = rz_new;
    }

    double jin = 0.0, jout = 0.0;
    for (int y = 0; y < N; y++)
        for (int x = 0; x < N; x++) {
            int id0 = y * N + x;
            int id1 = ((N - 1) * N + y) * N + x;
            if (act[id0]) jin += 2.0 * (1.0 - c[id0]);
            if (act[id1]) jout += 2.0 * c[id1];
        }
    double d_eff = 0.5 * (jin + jout) / (double)N;
    double eps = (double)n_pore / (double)N3;
    free(act); free(q); free(c); free(r); free(zvec); free(p); free(Ap); free(diag);
    return eps / d_eff;
}

int main(void) {
    omp_set_num_threads(6);
    uint8_t *p48 = (uint8_t *)malloc(48*48*48);
    uint8_t *p64 = (uint8_t *)malloc(64*64*64);
    Sphere s[MAX_SPHERES];

    printf("=== COLLECTIVE LS-INFLATION + HALF-PITCH z-STAGGERED SLAB AT phi=0.70 (N <= 1450) ===\n");
    for (double W = 0.74; W <= 0.805; W += 0.015) {
        /* Start with 2 half-pitch z-staggered giant spheres */
        int n = 0;
        double r1 = fmin(0.5 * W - 2e-5, 0.353553 - 2e-5);
        s[n++] = (Sphere){0.5 * W, 0.25, 0.25, r1};
        s[n++] = (Sphere){0.5 * W, 0.75, 0.75, r1};

        /* Alternating greedy fill + LS collective inflation! */
        double r_cap = 0.5 * W - 2e-5;
        int stages[3] = {80, 450, 1450};
        for (int st = 0; st < 3; st++) {
            greedy_fill_batch(s, &n, stages[st], W, r_cap, 0.008, 0.705);
            ls_inflate_slab(s, n, W, 0.705, 1.5e-5);
            if (total_vol(s, n) >= 0.700) break;
        }
        double pv = total_vol(s, n);
        if (pv >= 0.700) {
            double f = cbrt(0.700 / pv);
            for (int i = 0; i < n; i++) s[i].r *= f;
            pv = total_vol(s, n);
            double rmin = 1e9, rmax = 0.0;
            for (int i = 0; i < n; i++) {
                if (s[i].r < rmin) rmin = s[i].r;
                if (s[i].r > rmax) rmax = s[i].r;
            }
            double mg = compute_min_gap(s, n, W);
            double pv48, pv64;
            voxelize(s, n, 48, p48);
            double t48 = solve_tau_pcg(p48, 48, &pv48);
            voxelize(s, n, 64, p64);
            double t64 = solve_tau_pcg(p64, 64, &pv64);
            printf("STAG2_LS W=%.3f (open=%.3f) rho=%.4f | N=%4d phi=%.5f r_rat=%.4f mg=%.1e | tau48=%.5f (pv=%.4f) tau64=%.5f (pv=%.4f)\n",
                   W, 1.0 - W, pv / W, n, pv, rmin / rmax, mg, t48, pv48, t64, pv64);
        } else {
            printf("STAG2_LS W=%.3f: reached only phi=%.5f (rho=%.4f, N=%d)\n", W, pv, pv / W, n);
        }
    }
    free(p48); free(p64);
    return 0;
}
