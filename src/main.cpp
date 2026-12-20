// main.cpp — 用法：./partitioner <input> <output>
#include <algorithm>
#include <cstdio>
#include <random>
#include <vector>
#include "checker.h"
#include "io.h"
#include "pipeline.h"
#include "timer.h"

// 每筆測資限時 300 秒；留 30 秒餘裕給讀檔、寫檔和評分機器的速度差異
static constexpr double TIME_LIMIT = 270.0;
static constexpr double SA_SECONDS = 5.0;   // 每次 runPipeline 的 SA 最多跑幾秒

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

    // 多次呼叫 runPipeline（每次的 rng 狀態不同，起點就不同），保留最好的：合法優先，再比 TLC。
    // 只有 S1、S2 不能中斷，所以用「看過最長的一次」估計下一次要多久：
    //   剩餘時間 >= 1.5 倍：照常再跑一次
    //   剩餘時間介於 1 ~ 1.5 倍：有點冒險，先把目前最好的寫進輸出檔，再跑最後一次
    //   剩餘時間 < 1 倍：停
    std::vector<int> best;
    long long bestTlc = -1;              // -1 = 還沒有合法解
    double longestRun = 0;
    bool lastRun = false;
    for (int run = 0;; ++run) {
        const double t0 = timer.elapsed();
        if (run > 0) {
            const double remaining = TIME_LIMIT - t0;
            if (lastRun || remaining < longestRun) break;
            if (remaining < 1.5 * longestRun) {
                if (best.size() == (size_t)g.n) writeOutput(argv[2], best);
                std::fprintf(stderr, "[save] best=%lld written, one last run  %.2fs\n", bestTlc, timer.elapsed());
                lastRun = true;
            }
        }
        std::vector<int> result;
        runPipeline(g, topo, timer, TIME_LIMIT, SA_SECONDS, rng, result, /*verbose=*/run == 0);
        longestRun = std::max(longestRun, timer.elapsed() - t0);
        if (result.size() != (size_t)g.n) continue;
        CheckResult r = evaluate(g, topo, result);
        if (r.legal && (bestTlc < 0 || r.tlc < bestTlc)) { best = result; bestTlc = r.tlc; }
        else if (bestTlc < 0 && best.empty()) best = result;    // 都不合法時，至少留第一個
        std::fprintf(stderr, "[run %d] %s TLC=%lld  best=%lld  %.2fs\n",
                     run, r.legal ? "legal" : "illegal", r.tlc, bestTlc, timer.elapsed());
    }

    // 輸出
    if (bestTlc < 0) {
        std::fprintf(stderr, "warning: no legal solution found\n");
        writeOutput(argv[2], best.size() == (size_t)g.n ? best : std::vector<int>(g.n, 0));
        return 0;
    }
    writeOutput(argv[2], best);
    std::fprintf(stderr, "[done] TLC=%lld  %.2fs\n", bestTlc, timer.elapsed());
    return 0;
}
