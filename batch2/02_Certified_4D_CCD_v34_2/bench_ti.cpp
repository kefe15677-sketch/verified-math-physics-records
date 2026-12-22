#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <time.h>
#include <tight_inclusion/ccd.hpp>

struct __attribute__((packed)) QueryRec {
    double p[24];
    uint8_t is_vf;
    uint8_t is_sim;
    uint8_t gt;
    uint8_t pad;
    uint32_t file_id;
    uint32_t q_idx;
};

static inline double now_sec() {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

int main(int argc, char** argv) {
    const char* bin_path = "data/nyu_sample_queries.bin";
    const char* out_json = "ti_v111_results.json";
    double tol = 1e-6;
    long max_itr = 10000000L; // Wang et al. 2021 standard: tol=1e-6, max_itr=1e7 (or -1)
    if (argc > 1) tol = atof(argv[1]);
    if (argc > 2) max_itr = atol(argv[2]);

    FILE* f = fopen(bin_path, "rb");
    if (!f) { perror("fopen"); return 1; }
    char magic[8];
    uint64_t n = 0;
    if (fread(magic, 1, 8, f) != 8 || memcmp(magic, "NYUCCD01", 8) != 0) {
        fprintf(stderr, "Bad magic\n"); return 1;
    }
    if (fread(&n, 8, 1, f) != 1) { fprintf(stderr, "Bad count\n"); return 1; }
    std::vector<QueryRec> qs(n);
    if (fread(qs.data(), sizeof(QueryRec), n, f) != n) {
        fprintf(stderr, "Short read\n"); return 1;
    }
    fclose(f);

    // 4 groups: 0=Handcrafted EE, 1=Handcrafted VF, 2=Sim EE, 3=Sim VF
    const char* gnames[4] = {"Handcrafted EE", "Handcrafted VF", "Simulation EE", "Simulation VF"};
    uint64_t cnt[4] = {0}, pos[4] = {0}, fn[4] = {0}, fp[4] = {0};
    double sum_us[4] = {0};
    std::vector<double> times_us[4];
    std::vector<uint64_t> fp_ids[4], fn_ids[4];

    ticcd::Array3 err(-1.0, -1.0, -1.0);
    double ms = 0.0;
    double t_max = 1.0;

    // Warmup 100 queries
    for (size_t i = 0; i < 100 && i < n; ++i) {
        const double* p = qs[i].p;
        ticcd::Scalar toi = 0, out_tol = 0;
        if (qs[i].is_vf) {
            ticcd::vertexFaceCCD(
                ticcd::Vector3(p[0],p[1],p[2]), ticcd::Vector3(p[3],p[4],p[5]),
                ticcd::Vector3(p[6],p[7],p[8]), ticcd::Vector3(p[9],p[10],p[11]),
                ticcd::Vector3(p[12],p[13],p[14]), ticcd::Vector3(p[15],p[16],p[17]),
                ticcd::Vector3(p[18],p[19],p[20]), ticcd::Vector3(p[21],p[22],p[23]),
                err, ms, toi, tol, t_max, max_itr, out_tol, false,
                ticcd::CCDRootFindingMethod::BUCKET_DEPTH_FIRST_SEARCH);
        } else {
            ticcd::edgeEdgeCCD(
                ticcd::Vector3(p[0],p[1],p[2]), ticcd::Vector3(p[3],p[4],p[5]),
                ticcd::Vector3(p[6],p[7],p[8]), ticcd::Vector3(p[9],p[10],p[11]),
                ticcd::Vector3(p[12],p[13],p[14]), ticcd::Vector3(p[15],p[16],p[17]),
                ticcd::Vector3(p[18],p[19],p[20]), ticcd::Vector3(p[21],p[22],p[23]),
                err, ms, toi, tol, t_max, max_itr, out_tol, false,
                ticcd::CCDRootFindingMethod::BUCKET_DEPTH_FIRST_SEARCH);
        }
    }

    for (uint64_t i = 0; i < n; ++i) {
        const auto& q = qs[i];
        const double* p = q.p;
        int g = (q.is_sim ? 2 : 0) + (q.is_vf ? 1 : 0);
        ticcd::Scalar toi = 0, out_tol = 0;
        double t0 = now_sec();
        bool hit;
        if (q.is_vf) {
            hit = ticcd::vertexFaceCCD(
                ticcd::Vector3(p[0],p[1],p[2]), ticcd::Vector3(p[3],p[4],p[5]),
                ticcd::Vector3(p[6],p[7],p[8]), ticcd::Vector3(p[9],p[10],p[11]),
                ticcd::Vector3(p[12],p[13],p[14]), ticcd::Vector3(p[15],p[16],p[17]),
                ticcd::Vector3(p[18],p[19],p[20]), ticcd::Vector3(p[21],p[22],p[23]),
                err, ms, toi, tol, t_max, max_itr, out_tol, false,
                ticcd::CCDRootFindingMethod::BUCKET_DEPTH_FIRST_SEARCH);
        } else {
            hit = ticcd::edgeEdgeCCD(
                ticcd::Vector3(p[0],p[1],p[2]), ticcd::Vector3(p[3],p[4],p[5]),
                ticcd::Vector3(p[6],p[7],p[8]), ticcd::Vector3(p[9],p[10],p[11]),
                ticcd::Vector3(p[12],p[13],p[14]), ticcd::Vector3(p[15],p[16],p[17]),
                ticcd::Vector3(p[18],p[19],p[20]), ticcd::Vector3(p[21],p[22],p[23]),
                err, ms, toi, tol, t_max, max_itr, out_tol, false,
                ticcd::CCDRootFindingMethod::BUCKET_DEPTH_FIRST_SEARCH);
        }
        double dt_us = (now_sec() - t0) * 1e6;
        cnt[g]++;
        if (q.gt) pos[g]++;
        if (q.gt && !hit) { fn[g]++; fn_ids[g].push_back(i); }
        if (!q.gt && hit) { fp[g]++; fp_ids[g].push_back(i); }
        sum_us[g] += dt_us;
        times_us[g].push_back(dt_us);
    }

    FILE* jf = fopen(out_json, "w");
    fprintf(jf, "{\n  \"solver\": \"Tight-Inclusion v1.1.1 (Bucket DFS)\",\n  \"tol\": %g,\n  \"max_itr\": %ld,\n  \"groups\": {\n", tol, max_itr);
    for (int g = 0; g < 4; ++g) {
        auto& v = times_us[g];
        std::sort(v.begin(), v.end());
        double mean = sum_us[g] / (double)cnt[g];
        double med = v[v.size() / 2];
        double p99 = v[(size_t)(v.size() * 0.99)];
        double mx = v.back();
        printf("%-16s | N=%6lu pos=%3lu | FN=%lu FP=%4lu | mean=%8.3f us  med=%6.3f us  p99=%9.3f us  max=%10.3f us\n",
               gnames[g], cnt[g], pos[g], fn[g], fp[g], mean, med, p99, mx);
        fprintf(jf, "    \"%s\": {\"n\": %lu, \"pos\": %lu, \"fn\": %lu, \"fp\": %lu, \"mean_us\": %.6f, \"median_us\": %.6f, \"p99_us\": %.6f, \"max_us\": %.6f, \"total_ms\": %.3f}%s\n",
                gnames[g], cnt[g], pos[g], fn[g], fp[g], mean, med, p99, mx, sum_us[g]/1000.0, (g < 3 ? "," : ""));
    }
    fprintf(jf, "  }\n}\n");
    fclose(jf);
    return 0;
}
