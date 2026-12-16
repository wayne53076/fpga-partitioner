// main.cpp — 整體流程（第 1～4 步怎麼串起來）
#include <cstdio>
#include <random>
#include <vector>
#include "checker.h"
#include "initial.h"
#include "io.h"
#include "multilevel.h"
#include "partition.h"
#include "refine.h"
#include "timer.h"

static const double TIME_LIMIT = 270.0;   // 留 30 秒餘裕

int main(int argc, char** argv) {
    if (argc != 3) { std::fprintf(stderr, "usage: %s <input> <output>\n", argv[0]); return 1; }
    Timer timer;
    std::mt19937 rng(12345);

    // ===== 第 1 步：讀檔、建圖 =====
    Problem prob = readInput(argv[1]);
    const Hypergraph& g = prob.g;
    const Topology& topo = prob.topo;

    std::vector<int> best;        // 目前最佳的合法解（保底）
    long long bestTlc = -1;
    auto tryUpdateBest = [&](const std::vector<int>& a) {
        CheckResult r = evaluate(g, topo, a);
        if (r.legal && (bestTlc < 0 || r.tlc < bestTlc)) { best = a; bestTlc = r.tlc; }
    };

    // ===== 第 4 步：multilevel（沒寫完前可以整段跳過，直接走下面的第 2 步）=====
    std::vector<Level> levels = coarsen(g, topo, /*capRatio=*/0.4,
                                        /*targetNodes=*/20 * topo.K, rng);
    std::vector<int> assign;
    int lv = (int)levels.size() - 1;
    // 最粗層找不到合法解就往細一層退
    while (lv >= 0 && !greedyInitial(levels[lv].g, topo, rng, 50, assign)) --lv;

    if (lv >= 0) {
        for (;; --lv) {
            Partition p(levels[lv].g, topo, assign);
            fmRefine(p, timer, TIME_LIMIT, /*maxPasses=*/5);
            assign = p.assignment();
            if (lv == 0) break;
            assign = project(assign, levels[lv - 1].toCoarse);   // 拆一層
        }
        tryUpdateBest(assign);
    }

    // ===== 第 2 步：直接在原始圖上找初始解（第 4 步失敗時的備案）=====
    if (bestTlc < 0 && greedyInitial(g, topo, rng, 50, assign)) tryUpdateBest(assign);

    if (bestTlc < 0) {   // 真的找不到合法解：至少輸出一個完整分配
        std::fprintf(stderr, "warning: no legal solution found\n");
        writeOutput(argv[2], std::vector<int>(g.n, 0));
        return 0;
    }

    // ===== 第 3 步：在原始圖上用剩下的時間跑 SA =====
    {
        Partition p(g, topo, best);
        std::vector<int> saBest = best;
        long long saBestTlc = bestTlc;
        simulatedAnnealing(p, timer, TIME_LIMIT, rng, SAParams{}, saBest, saBestTlc);
        tryUpdateBest(saBest);      // 一律經過 checker 才採用
    }

    // ===== 輸出 =====
    writeOutput(argv[2], best);
    std::fprintf(stderr, "TLC = %lld, time = %.1fs\n", bestTlc, timer.elapsed());
    return 0;
}
