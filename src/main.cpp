// main.cpp
//
// 用法：./partitioner <input> <output> [A|B|C|D|base|greedy]
//   第三個參數可省略（預設 C），只在做實驗比較時用：
//     A / B / C / D / base  多層流程的各組（說明見 pipeline.h）
//     greedy                舊的做法 2：原始貪婪（保證放滿）→ SA
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>
#include "checker.h"
#include "greedy.h"
#include "io.h"
#include "partition.h"
#include "pipeline.h"
#include "refine.h"
#include "timer.h"

#ifndef TIME_LIMIT_SEC
#define TIME_LIMIT_SEC 270.0      // 留 30 秒餘裕；測試時可用 -DTIME_LIMIT_SEC=60 縮短
#endif
static const double TIME_LIMIT = TIME_LIMIT_SEC;

int main(int argc, char** argv) {
    if (argc < 3) { std::fprintf(stderr, "usage: %s <input> <output> [A|B|C|D|base|greedy]\n", argv[0]); return 1; }
    const std::string mode = argc >= 4 ? argv[3] : "C";
    Timer timer;
    std::mt19937 rng(12345);

    Problem prob = readInput(argv[1]);
    const Hypergraph& g = prob.g;
    const Topology& topo = prob.topo;
    std::fprintf(stderr, "[read]  N=%d K=%d M=%zu  %.2fs\n", g.n, topo.K, g.edges.size(), timer.elapsed());

    std::vector<int> result;
    bool ok = false;
    Variant var;
    if (parseVariant(mode, var)) {
        ok = runPipeline(g, topo, var, timer, TIME_LIMIT, rng, result, /*verbose=*/true);
    } else if (mode == "greedy") {
        bool greedyLegal = false;
        if (simpleGreedy(g, topo, rng, result, &greedyLegal)) {
            Partition p(g, topo, result);
            SAResult r = simulatedAnnealing(p, timer, TIME_LIMIT, rng, SAParams{});
            if (r.foundLegal) { result = r.best; ok = true; }
            else ok = greedyLegal;
        }
    } else {
        std::fprintf(stderr, "unknown mode '%s'\n", mode.c_str());
        return 1;
    }

    // 一律經過 checker 才輸出
    CheckResult r = ok ? evaluate(g, topo, result) : CheckResult{};
    if (!ok || !r.legal) {
        std::fprintf(stderr, "warning: no legal solution found%s%s\n",
                     r.reason.empty() ? "" : ": ", r.reason.c_str());
        writeOutput(argv[2], result.size() == (size_t)g.n ? result : std::vector<int>(g.n, 0));
        return 0;
    }
    writeOutput(argv[2], result);
    std::fprintf(stderr, "[done]  mode=%s TLC=%lld  %.2fs\n", mode.c_str(), r.tlc, timer.elapsed());
    return 0;
}
