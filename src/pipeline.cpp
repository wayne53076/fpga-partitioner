// pipeline.cpp — 多層流程與時間表（說明見 pipeline.h）
#include "pipeline.h"

#include <algorithm>
#include <cstdio>
#include "fm.h"
#include "initial.h"
#include "multilevel.h"
#include "partition.h"
#include "refine.h"

bool runPipeline(const Hypergraph& g, const Topology& topo,
                 const Timer& timer, double tEnd, double saSeconds, std::mt19937& rng,
                 std::vector<int>& out, bool verbose){
    auto now = [&]() { return timer.elapsed(); };

    // ===== Stage 1 打包（log 標為 [S1]）=====
    std::vector<Level> levels = coarsen(g, topo, /*capRatio=*/0.2,
                                        /*targetNodes=*/std::max(30 * topo.K, 200), rng);
    const int L = (int)levels.size() - 1;
    if (verbose)
        std::fprintf(stderr, "[S1] %d levels, coarsest n=%d  %.2fs\n", L + 1, levels[L].g.n, now());

    // ===== Stage 2 在最小的一層產生初始解（log 標為 [S2]）=====
    // 產生的分配一定符合容量，但可能還有 link / I/O 違規（交給後面的 FM / SA 修）。
    // 只有容量放不下（節點太大）時，才退到較大的一層再試。
    std::vector<int> assign;
    bool legal = false;
    int lv = L;
    for (; lv >= 0; --lv) {
        if (initialPartition(levels[lv].g, topo, rng, assign, legal)) break;
    }
    if (lv < 0) {
        if (verbose) std::fprintf(stderr, "[S2] capacity infeasible  %.2fs\n", now());
        return false;
    }
    if (verbose) {
        Partition p(levels[lv].g, topo, assign);
        std::fprintf(stderr, "[S2] level %d (n=%d) TLC=%lld violation=%lld%s  %.2fs\n",
                     lv, levels[lv].g.n, p.tlc(), p.violation(), legal ? " (legal)" : "", now());
    }

    // ===== Stage 3 逐層 FM（第 lv 層 ~ 第 0 層），每層 FM 後投影到下一層（log 標為 [S3]）=====
    // 投影時拆出來的每個節點都留在合併後節點所在的 FPGA 上，所以投影前後 TLC、違規量都完全不變。
    // FM 的成本是 TLC + λ × 違規（λ 很大），所以不合法的起點會先被修；
    // 最後是否合法由 Stage 4 負責（SA 的 λ 會在不合法時自動調大）。
    // 第 0 層（原始的圖）也在這裡跑 FM，並記錄 best / fallback 給 Stage 4 用：
    //   best：目前最好的合法解；fallback：完全沒有合法解時，違規最少的分配
    std::vector<int> best, fallback;
    long long bestTlc = -1, fallbackViol = -1;
    // 每層的 FM 跑到自己的停止條件（改進 < 0.1% 或 10 輪）；只有時間到 tEnd 才會被打斷
    for (int l = lv; l >= 0; --l) {
        const double t0 = now();
        long long tlcBefore = 0, violBefore = 0, tlcAfter = 0, violAfter = 0; // for log
        int passes = 0;
        {
            Partition p(levels[l].g, topo, assign); // Partition 只依賴於這一層的 graph、topology、node 所在的 FPGA
            tlcBefore = p.tlc(); violBefore = p.violation();
            tlcAfter = tlcBefore; violAfter = violBefore;
            if (l == 0) {                           // FM 之前的原始圖分配也算一個候選
                fallback = assign; fallbackViol = p.violation();
                if (p.legal()) { best = assign; bestTlc = p.tlc(); }
            }
            if (t0 < tEnd) {
                FMStats st = fmRefine(p, timer, tEnd, rng, FMParams{});
                passes = st.passes;
                assign = p.assignment();
                tlcAfter = p.tlc(); violAfter = p.violation();
            }
            if (l == 0) {                           // FM 之後
                if (p.legal() && (bestTlc < 0 || p.tlc() < bestTlc)) { best = assign; bestTlc = p.tlc(); }
                else if (bestTlc < 0 && p.violation() < fallbackViol) { fallback = assign; fallbackViol = p.violation(); }
            }
        }
        if (verbose)
            std::fprintf(stderr, "[S3] level %2d n=%7d TLC %lld -> %lld  violation %lld -> %lld  "
                         "used %.2fs  passes=%d\n",
                         l, levels[l].g.n, tlcBefore, tlcAfter, violBefore, violAfter,
                         now() - t0, passes);
        if (l > 0) assign = project(assign, levels[l - 1].toCoarse);
    }

    // ===== Stage 4 在原始的圖上做低溫 SA（log 標為 [S4]）=====
    if (now() < tEnd) {
        // 有合法解就從它開始降 TLC；沒有就從違規最少的分配開始（SA cost function 中的 λ 會自動調大）
        const double saEnd = std::min(tEnd, now() + saSeconds);   // SA 最多跑 saSeconds 秒
        Partition q(g, topo, bestTlc >= 0 ? best : fallback);
        SAResult r = simulatedAnnealing(q, timer, saEnd, rng, SAParams{});
        if (r.foundLegal && (bestTlc < 0 || r.bestTlc < bestTlc)) { best = r.best; bestTlc = r.bestTlc; }
        if (verbose) std::fprintf(stderr, "[S4] SA iters=%lld best=%lld  %.2fs\n", r.iters, bestTlc, now());
    }

    if (bestTlc >= 0) { out = best; return true; }
    out = fallback;                                  // 沒有合法解：至少輸出違規最少的
    if (verbose) std::fprintf(stderr, "[S4] no legal solution, violation=%lld\n", fallbackViol);
    return false;
}
