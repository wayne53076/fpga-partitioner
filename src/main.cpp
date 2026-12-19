// main.cpp — 用法：./partitioner <input> <output>
#include <cstdio>
#include <random>
#include <vector>
#include "checker.h"
#include "io.h"
#include "pipeline.h"
#include "timer.h"

// 每筆測資限時 300 秒；留 30 秒餘裕給讀檔、寫檔和評分機器的速度差異
static constexpr double TIME_LIMIT = 270.0;

int main(int argc, char** argv) {
    if (argc != 3) {
        std::fprintf(stderr, "usage: %s <input> <output>\n", argv[0]);
        return 1;
    }
    Timer timer;
    std::mt19937 rng(12345);

    Problem prob = readInput(argv[1]);
    const Hypergraph& g = prob.g;
    const Topology& topo = prob.topo;
    std::fprintf(stderr, "[read] N=%d K=%d M=%zu  %.2fs\n", g.n, topo.K, g.edges.size(), timer.elapsed());

    std::vector<int> result;
    bool ok = runPipeline(g, topo, timer, TIME_LIMIT, rng, result, /*verbose=*/true);

    // 一律經過完整檢查才輸出
    CheckResult r;
    if (result.size() == (size_t)g.n) r = evaluate(g, topo, result);
    if (!ok || !r.legal) {
        std::fprintf(stderr, "warning: no legal solution found%s%s\n",
                     r.reason.empty() ? "" : ": ", r.reason.c_str());
        writeOutput(argv[2], result.size() == (size_t)g.n ? result : std::vector<int>(g.n, 0));
        return 0;
    }
    writeOutput(argv[2], result);
    std::fprintf(stderr, "[done] TLC=%lld  %.2fs\n", r.tlc, timer.elapsed());
    return 0;
}
