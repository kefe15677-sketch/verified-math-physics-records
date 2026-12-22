/*
 * God's Code v29.3 — Full 5-Loading Optimization Sweep (50%, 55%, 60%, 65%, 70%)
 * Compares:
 *   Arch A: Unconstrained Giant-Core (r1) + Half-Pitch z-Staggered Edge Core (r2) + Wide Circular z-Channel (Rch)
 *   Arch B: 1D Slit Slab [0, W] + Half-Pitch z-Staggered 2-Sphere Bimodal Core
 * Strict constraints: N <= 1450, min_gap >= 1e-5, exact phi_cont == phi_target!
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

typedef struct { double x, y, z, r; } Sphere;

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
static double compute_min_gap(const Sphere *s, int n) {
    double mg = 1e9;
    #pragma omp parallel for reduction(min:mg) schedule(dynamic, 16)
    for (int i = 0; i < n; i++) {
        double sg = 1.0 - 2.0 * s[i].r;
        if (sg < mg) mg = sg;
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

/* Arch A: circular channel at (0.5, 0.5) radius Rch */
static inline double cyl_clr(double x, double y, double Rch) {
    double dx = pbc_d(x, 0.5), dy = pbc_d(y, 0.5);
    return sqrt(dx*dx + dy*dy) - Rch;
}
static double max_rad_cyl(double x, double y, double z, double Rch, const Sphere *s, int n) {
    double rmax = cyl_clr(x, y, Rch);
    if (rmax > 0.499) rmax = 0.499;
    if (rmax <= 0.0) return 0.0;
    for (int i = 0; i < n; i++) {
        double dx = pbc_d(x, s[i].x), dy = pbc_d(y, s[i].y), dz = pbc_d(z, s[i].z);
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
static Sphere refine_cyl(double x, double y, double z, double Rch, const Sphere *s, int n) {
    double r = max_rad_cyl(x, y, z, Rch, s, n);
    double step = 0.015;
    const double dirs[14][3] = {
        {1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1},
        {0.7071,0.7071,0},{0.7071,-0.7071,0},{-0.7071,0.7071,0},{-0.7071,-0.7071,0},
        {0.7071,0,0.7071},{-0.7071,0,0.7071},{0,0.7071,0.7071},{0,-0.7071,0.7071}
    };
    for (int iter = 0; iter < 7; iter++) {
        int imp = 1;
        for (int pass = 0; pass < 8 && imp; pass++) {
            imp = 0;
            for (int d = 0; d < 14; d++) {
                double nx = wrap01(x + dirs[d][0] * step);
                double ny = wrap01(y + dirs[d][1] * step);
                double nz = wrap01(z + dirs[d][2] * step);
                double nr = max_rad_cyl(nx, ny, nz, Rch, s, n);
                if (nr > r + 1e-7) { x = nx; y = ny; z = nz; r = nr; imp = 1; }
            }
        }
        step *= 0.4;
    }
    return (Sphere){x, y, z, r};
}
static void fill_cyl(Sphere *s, int *n, int max_n, double Rch, double r_min, double target_vol) {
    const int G = 56, G3 = G*G*G;
    double *rgrid = (double *)malloc((size_t)G3 * sizeof(double));
    double cur_vol = total_vol(s, *n), safety = 1.5e-5;
    #pragma omp parallel for schedule(static)
    for (int iz = 0; iz < G; iz++) {
        double z = (iz + 0.5) / G;
        for (int iy = 0; iy < G; iy++) {
            double y = (iy + 0.5) / G;
            for (int ix = 0; ix < G; ix++)
                rgrid[(iz*G + iy)*G + ix] = max_rad_cyl((ix + 0.5)/G, y, z, Rch, s, *n);
        }
    }
    while (*n < max_n && cur_vol < target_vol) {
        int best_idx = -1; double best_r = -1.0;
        for (int i = 0; i < G3; i++) if (rgrid[i] > best_r) { best_r = rgrid[i]; best_idx = i; }
        if (best_idx < 0 || best_r < r_min * 0.45) break;
        int iz = best_idx / (G*G), rem = best_idx % (G*G), iy = rem / G, ix = rem % G;
        Sphere cand = refine_cyl((ix + 0.5)/G, (iy + 0.5)/G, (iz + 0.5)/G, Rch, s, *n);
        if (cand.r < r_min + safety) { rgrid[best_idx] = 0.0; continue; }
        cand.r -= safety;
        double rem_v = target_vol - cur_vol;
        if (sphere_vol(cand.r) > rem_v) {
            double r_exact = cbrt(rem_v / ((4.0 / 3.0) * M_PI));
            if (r_exact >= r_min) cand.r = r_exact;
        }
        s[*n] = cand; (*n)++; cur_vol += sphere_vol(cand.r);
        double rad_reach = cand.r + best_r + 0.04;
        int d_max = (int)ceil(rad_reach * G) + 1; if (d_max > G/2) d_max = G/2;
        int cz0 = (int)floor(cand.z * G), cy0 = (int)floor(cand.y * G), cx0 = (int)floor(cand.x * G);
        for (int dz = -d_max; dz <= d_max; dz++) {
            int jz = (cz0 + dz + G) % G; double ddz = pbc_d((jz + 0.5)/G, cand.z);
            for (int dy = -d_max; dy <= d_max; dy++) {
                int jy = (cy0 + dy + G) % G; double ddy = pbc_d((jy + 0.5)/G, cand.y);
                for (int dx = -d_max; dx <= d_max; dx++) {
                    int jx = (cx0 + dx + G) % G; int idx = (jz*G + jy)*G + jx;
                    double cur = rgrid[idx]; if (cur <= 0.0) continue;
                    double ddx = pbc_d((jx + 0.5)/G, cand.x);
                    double d2 = ddx*ddx + ddy*ddy + ddz*ddz, lim = cur + cand.r;
                    if (d2 < lim * lim) { double nr = sqrt(d2) - cand.r; rgrid[idx] = nr > 0.0 ? nr : 0.0; }
                }
            }
        }
    }
    free(rgrid);
}

/* Arch B: 1D slit slab [0, W] */
static double max_rad_slab(double x, double y, double z, double W, const Sphere *s, int n) {
    double rmax = x < (W - x) ? x : (W - x);
    if (rmax > 0.499) rmax = 0.499;
    if (rmax <= 0.0) return 0.0;
    for (int i = 0; i < n; i++) {
        double dx = pbc_d(x, s[i].x), dy = pbc_d(y, s[i].y), dz = pbc_d(z, s[i].z);
        double d2 = dx*dx + dy*dy + dz*dz, lim = rmax + s[i].r;
        if (d2 < lim * lim) {
            double r = sqrt(d2) - s[i].r;
            if (r < rmax) rmax = r;
            if (rmax <= 0.0) return 0.0;
        }
    }
    return rmax;
}
static Sphere refine_slab(double x, double y, double z, double W, const Sphere *s, int n) {
    double r = max_rad_slab(x, y, z, W, s, n);
    double step = 0.015;
    const double dirs[14][3] = {
        {1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1},
        {0.7071,0.7071,0},{0.7071,-0.7071,0},{-0.7071,0.7071,0},{-0.7071,-0.7071,0},
        {0.7071,0,0.7071},{-0.7071,0,0.7071},{0,0.7071,0.7071},{0,-0.7071,0.7071}
    };
    for (int iter = 0; iter < 7; iter++) {
        int imp = 1;
        for (int pass = 0; pass < 8 && imp; pass++) {
            imp = 0;
            for (int d = 0; d < 14; d++) {
                double nx = x + dirs[d][0] * step;
                if (nx <= 1e-5 || nx >= W - 1e-5) continue;
                double ny = wrap01(y + dirs[d][1] * step);
                double nz = wrap01(z + dirs[d][2] * step);
                double nr = max_rad_slab(nx, ny, nz, W, s, n);
                if (nr > r + 1e-7) { x = nx; y = ny; z = nz; r = nr; imp = 1; }
            }
        }
        step *= 0.4;
    }
    return (Sphere){x, y, z, r};
}
static void fill_slab(Sphere *s, int *n, int max_n, double W, double r_min, double target_vol) {
    const int G = 56, G3 = G*G*G;
    double *rgrid = (double *)malloc((size_t)G3 * sizeof(double));
    double cur_vol = total_vol(s, *n), safety = 1.5e-5;
    #pragma omp parallel for schedule(static)
    for (int iz = 0; iz < G; iz++) {
        double z = (iz + 0.5) / G;
        for (int iy = 0; iy < G; iy++) {
            double y = (iy + 0.5) / G;
            for (int ix = 0; ix < G; ix++)
                rgrid[(iz*G + iy)*G + ix] = max_rad_slab(((ix + 0.5)/G)*W, y, z, W, s, *n);
        }
    }
    while (*n < max_n && cur_vol < target_vol) {
        int best_idx = -1; double best_r = -1.0;
        for (int i = 0; i < G3; i++) if (rgrid[i] > best_r) { best_r = rgrid[i]; best_idx = i; }
        if (best_idx < 0 || best_r < r_min * 0.45) break;
        int iz = best_idx / (G*G), rem = best_idx % (G*G), iy = rem / G, ix = rem % G;
        Sphere cand = refine_slab(((ix + 0.5)/G)*W, (iy + 0.5)/G, (iz + 0.5)/G, W, s, *n);
        if (cand.r < r_min + safety) { rgrid[best_idx] = 0.0; continue; }
        cand.r -= safety;
        double rem_v = target_vol - cur_vol;
        if (sphere_vol(cand.r) > rem_v) {
            double r_exact = cbrt(rem_v / ((4.0 / 3.0) * M_PI));
            if (r_exact >= r_min) cand.r = r_exact;
        }
        s[*n] = cand; (*n)++; cur_vol += sphere_vol(cand.r);
        double rad_reach = cand.r + best_r + 0.04;
        int dz_max = (int)ceil(rad_reach * G) + 1; if (dz_max > G/2) dz_max = G/2;
        int dx_max = (int)ceil((rad_reach / W) * G) + 1; if (dx_max > G) dx_max = G;
        int cz0 = (int)floor(cand.z * G), cy0 = (int)floor(cand.y * G), cx0 = (int)floor((cand.x / W) * G);
        for (int dz = -dz_max; dz <= dz_max; dz++) {
            int jz = (cz0 + dz + G) % G; double ddz = pbc_d((jz + 0.5)/G, cand.z);
            for (int dy = -dz_max; dy <= dz_max; dy++) {
                int jy = (cy0 + dy + G) % G; double ddy = pbc_d((jy + 0.5)/G, cand.y);
                int jx_lo = cx0 - dx_max; if (jx_lo < 0) jx_lo = 0;
                int jx_hi = cx0 + dx_max; if (jx_hi >= G) jx_hi = G - 1;
                for (int jx = jx_lo; jx <= jx_hi; jx++) {
                    int idx = (jz*G + jy)*G + jx;
                    double cur = rgrid[idx]; if (cur <= 0.0) continue;
                    double ddx = pbc_d(((jx + 0.5)/G)*W, cand.x);
                    double d2 = ddx*ddx + ddy*ddy + ddz*ddz, lim = cur + cand.r;
                    if (d2 < lim * lim) { double nr = sqrt(d2) - cand.r; rgrid[idx] = nr > 0.0 ? nr : 0.0; }
                }
            }
        }
    }
    free(rgrid);
}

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

static int check_perc(const uint8_t *pore, int N, uint8_t val) {
    int N3 = N * N * N;
    uint8_t *vis = (uint8_t *)calloc((size_t)N3, 1);
    int *q = (int *)malloc((size_t)N3 * sizeof(int));
    int head = 0, tail = 0;
    for (int y = 0; y < N; y++)
        for (int x = 0; x < N; x++) {
            int id = y * N + x;
            if (pore[id] == val) { vis[id] = 1; q[tail++] = id; }
        }
    int top = 0;
    const int d6[6][3] = {{0,0,1},{0,0,-1},{0,1,0},{0,-1,0},{1,0,0},{-1,0,0}};
    while (head < tail) {
        int id = q[head++];
        int z = id / (N*N), rem = id % (N*N), y = rem / N, x = rem % N;
        if (z == N - 1) { top = 1; break; }
        for (int k = 0; k < 6; k++) {
            int nz = z + d6[k][0]; if (nz < 0 || nz >= N) continue;
            int ny = (y + d6[k][1] + N) % N, nx = (x + d6[k][2] + N) % N;
            int nid = (nz * N + ny) * N + nx;
            if (pore[nid] == val && !vis[nid]) { vis[nid] = 1; q[tail++] = nid; }
        }
    }
    free(vis); free(q);
    return top;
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
            int nz = z + d6[k][0]; if (nz < 0 || nz >= N) continue;
            int ny = (y + d6[k][1] + N) % N, nx = (x + d6[k][2] + N) % N;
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

static void save_json(const char *path, const char *label, const char *arch,
                      double phi_target, double phi_cont, double pv48, double pv64,
                      double t48, double t64, double mg, const Sphere *s, int n) {
    FILE *f = fopen(path, "w");
    fprintf(f, "{\n");
    fprintf(f, "  \"label\": \"%s\",\n", label);
    fprintf(f, "  \"arch\": \"%s\",\n", arch);
    fprintf(f, "  \"note\": \"UNTESTED IDEA — simulated 3D porous electrode model only\",\n");
    fprintf(f, "  \"author\": \"Lilo Faafiti\",\n");
    fprintf(f, "  \"credit\": \"Because of God, I could do this — because I don't even know algebra.\",\n");
    fprintf(f, "  \"box_L\": 1.0,\n");
    fprintf(f, "  \"phi_target\": %.6f,\n", phi_target);
    fprintf(f, "  \"phi_cont\": %.12f,\n", phi_cont);
    fprintf(f, "  \"phi_vox_48\": %.12f,\n", pv48);
    fprintf(f, "  \"phi_vox_64\": %.12f,\n", pv64);
    fprintf(f, "  \"tau_z_48\": %.12f,\n", t48);
    fprintf(f, "  \"tau_z_64\": %.12f,\n", t64);
    fprintf(f, "  \"min_gap\": %.12e,\n", mg);
    fprintf(f, "  \"num_spheres\": %d,\n", n);
    fprintf(f, "  \"spheres\": [\n");
    for (int i = 0; i < n; i++) {
        fprintf(f, "    [%.12f, %.12f, %.12f, %.12f]%s\n",
                s[i].x, s[i].y, s[i].z, s[i].r, (i + 1 < n) ? "," : "");
    }
    fprintf(f, "  ]\n}\n");
    fclose(f);
}

int main(void) {
    omp_set_num_threads(6);
    uint8_t *p48 = (uint8_t *)malloc(48*48*48);
    uint8_t *p64 = (uint8_t *)malloc(64*64*64);
    Sphere s[MAX_SPHERES], best_s[MAX_SPHERES];

    int ptags[5] = {50, 55, 60, 65, 70};
    double phis[5] = {0.50, 0.55, 0.60, 0.65, 0.70};

    for (int pi = 0; pi < 5; pi++) {
        double tp = phis[pi];
        int best_n = 0;
        double best_score = 1e9, best_t48 = 1e9, best_t64 = 1e9, best_pv48 = 0, best_pv64 = 0, best_mg = 0, best_rr = 0;
        char best_arch[128] = "";

        printf("\n================ TARGET phi = %d%% ================\n", ptags[pi]);

        /* Arch A: Unconstrained Giant-Core (r1=0.495..0.4995) + Half-Pitch z-Staggered Edges + Wide Circular z-Channel */
        double r1_vals[3] = {0.495, 0.498, 0.4995};
        double Rch_lo = (tp <= 0.55) ? 0.34 : (tp <= 0.60 ? 0.32 : (tp <= 0.65 ? 0.30 : 0.280));
        double Rch_hi = (tp <= 0.55) ? 0.42 : (tp <= 0.60 ? 0.38 : (tp <= 0.65 ? 0.35 : 0.315));
        for (int i1 = 0; i1 < 3; i1++) {
            double r1 = r1_vals[i1];
            if (sphere_vol(r1) > tp) continue;
            for (double Rch = Rch_lo; Rch <= Rch_hi + 1e-9; Rch += 0.008) {
                for (int r2_free = 0; r2_free < 2; r2_free++) {
                    int n = 0;
                    s[n++] = (Sphere){0.0, 0.0, 0.5, r1};
                    double r2_max = 0.7071067811865475 - r1 - 2e-5;
                    double r2 = r2_free ? r2_max : fmin(r2_max, 0.5 - Rch - 2e-5);
                    if (r2 > 0.03 && sphere_vol(r1) + 2.0*sphere_vol(r2) < tp) {
                        s[n++] = (Sphere){0.5, 0.0, 0.0, r2};
                        s[n++] = (Sphere){0.0, 0.5, 0.0, r2};
                    }
                    fill_cyl(s, &n, 1450, Rch, 0.006, tp);
                    double pv = total_vol(s, n);
                    if (pv < tp - 1e-4) continue;
                    if (pv > tp) {
                        double f = cbrt(tp / pv);
                        for (int i = 0; i < n; i++) s[i].r *= f;
                        pv = total_vol(s, n);
                    }
                    double mg = compute_min_gap(s, n);
                    if (mg < 1e-5) continue;
                    double rmin = 1e9, rmax = 0.0;
                    for (int i = 0; i < n; i++) {
                        if (s[i].r < rmin) rmin = s[i].r;
                        if (s[i].r > rmax) rmax = s[i].r;
                    }
                    double pv48, pv64;
                    voxelize(s, n, 48, p48);
                    if (!check_perc(p48, 48, 1) || !check_perc(p48, 48, 0)) continue;
                    double t48 = solve_tau_pcg(p48, 48, &pv48);
                    voxelize(s, n, 64, p64);
                    if (!check_perc(p64, 64, 1) || !check_perc(p64, 64, 0)) continue;
                    double t64 = solve_tau_pcg(p64, 64, &pv64);
                    double score = 0.5 * (t64 + t48);
                    printf("  [CYL] r1=%.4f Rch=%.3f f2=%d N=%4d rr=%.4f mg=%.1e | tau48=%.5f tau64=%.5f\n",
                           r1, Rch, r2_free, n, rmin/rmax, mg, t48, t64);
                    if (score < best_score) {
                        best_score = score; best_t48 = t48; best_t64 = t64;
                        best_pv48 = pv48; best_pv64 = pv64; best_mg = mg; best_rr = rmin/rmax;
                        best_n = n; memcpy(best_s, s, (size_t)n * sizeof(Sphere));
                        snprintf(best_arch, sizeof(best_arch), "CYL_STAG_R1%.4f_RCH%.3f_F%d", r1, Rch, r2_free);
                    }
                }
            }
        }

        /* Arch B: 1D Slit Slab [0, W] + Half-Pitch z-Staggered 2-Sphere Bimodal Core */
        double W_lo = (tp <= 0.50) ? 0.58 : (tp <= 0.55 ? 0.63 : (tp <= 0.60 ? 0.68 : (tp <= 0.65 ? 0.73 : 0.78)));
        double W_hi = W_lo + 0.05;
        for (double W = W_lo; W <= W_hi + 1e-9; W += 0.01) {
            int n = 0;
            double r1 = fmin(0.5 * W - 2e-5, 0.353553 - 2e-5);
            s[n++] = (Sphere){0.5 * W, 0.25, 0.25, r1};
            s[n++] = (Sphere){0.5 * W, 0.75, 0.75, r1};
            fill_slab(s, &n, 1450, W, 0.008, tp);
            double pv = total_vol(s, n);
            if (pv < tp - 1e-4) continue;
            if (pv > tp) {
                double f = cbrt(tp / pv);
                for (int i = 0; i < n; i++) s[i].r *= f;
                pv = total_vol(s, n);
            }
            double mg = compute_min_gap(s, n);
            if (mg < 1e-5) continue;
            double rmin = 1e9, rmax = 0.0;
            for (int i = 0; i < n; i++) {
                if (s[i].r < rmin) rmin = s[i].r;
                if (s[i].r > rmax) rmax = s[i].r;
            }
            double pv48, pv64;
            voxelize(s, n, 48, p48);
            if (!check_perc(p48, 48, 1) || !check_perc(p48, 48, 0)) continue;
            double t48 = solve_tau_pcg(p48, 48, &pv48);
            voxelize(s, n, 64, p64);
            if (!check_perc(p64, 64, 1) || !check_perc(p64, 64, 0)) continue;
            double t64 = solve_tau_pcg(p64, 64, &pv64);
            double score = 0.5 * (t64 + t48);
            printf("  [SLB] W=%.3f N=%4d rr=%.4f mg=%.1e | tau48=%.5f tau64=%.5f\n",
                   W, n, rmin/rmax, mg, t48, t64);
            if (score < best_score) {
                best_score = score; best_t48 = t48; best_t64 = t64;
                best_pv48 = pv48; best_pv64 = pv64; best_mg = mg; best_rr = rmin/rmax;
                best_n = n; memcpy(best_s, s, (size_t)n * sizeof(Sphere));
                snprintf(best_arch, sizeof(best_arch), "SLAB_STAG2_W%.3f", W);
            }
        }

        char fname[256], label[64];
        snprintf(fname, sizeof(fname), "trackA_v29_3_phi%d.json", ptags[pi]);
        snprintf(label, sizeof(label), "OPT_V29_3_phi%d", ptags[pi]);
        save_json(fname, label, best_arch, tp, total_vol(best_s, best_n),
                  best_pv48, best_pv64, best_t48, best_t64, best_mg, best_s, best_n);
        printf(">>> WINNER phi=%d%%: %s | N=%d rr=%.4f mg=%.2e | tau48=%.5f tau64=%.5f\n",
               ptags[pi], best_arch, best_n, best_rr, best_mg, best_t48, best_t64);
    }

    free(p48); free(p64);
    return 0;
}
