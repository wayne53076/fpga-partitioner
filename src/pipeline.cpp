// pipeline.cpp — 多層流程與時間表（說明見 pipeline.h）
#include "pipeline.h"

#include <algorithm>
#include <cstdio>
#include "fm.h"
#include "initial.h"
#include "multilevel.h"
#include "partition.h"
#include "refine.h"

namespace {

SAParams lowTempSA() {
    SAParams prm;
    prm.startAccept = SA_START_ACCEPT;
    prm.Tend_ratio = SA_TEND_RATIO;
    prm.t0Quantile = SA_T0_QUANTILE;
    return prm;
}

}  // namespace

bool runPipeline(const Hypergraph& g, const Topology& topo,
                 const Timer& timer, double tEnd, std::mt19937& rng,
                 std::vector<int>& out, bool verbose) {
    auto now = [&]() { return timer.elapsed(); };

    // ===== S1 打包 =====
    std::vector<Level> levels = coarsen(g, topo, /*capRatio=*/0.2,
                                        /*targetNodes=*/std::max(30 * topo.K, 200), rng);
    const int L = (int)levels.size() - 1;
    if (verbose)
        std::fprintf(stderr, "[S1] %d levels, coarsest n=%d  %.2fs\n", L + 1, levels[L].g.n, now());

    // ===== S2 最粗層初始分配 =====
    // 產生的分配一定符合容量，但可能還有 link / I/O 違規（交給後面的 FM / SA 修）。
    // 只有容量放不下（包裹太大）時，才退到細一層再試。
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

    // ===== S3 逐層拆包（第 lv 層 ~ 第 1 層），每層跑 FM =====
    // 拆包時每個原始節點都留在它包裹的 FPGA 上，所以投影前後 TLC、違規量都完全不變。
    // FM 的成本是 TLC + λ × 違規（λ 很大），所以不合法的起點會先被修；
    // 只要違規量沒有變多，就採用 FM 的結果（起點合法時，等於要求結果也合法）。
    const double s3Budget = S3_FRAC * std::max(0.0, tEnd - now());
    double W = 0;
    for (int l = lv; l >= 1; --l) W += levels[l].g.n;
    double carry = 0;
    for (int l = lv; l >= 1; --l) {
        const double share = (W > 0 ? s3Budget * levels[l].g.n / W : 0.0) + carry; // 分配每層的時間，node 數越多時間越長
        const double t0 = now();
        const double dl = std::min(tEnd, t0 + share);
        long long tlcBefore = 0, violBefore = 0, tlcAfter = 0, violAfter = 0; // for log
        int passes = 0;
        {
            Partition p(levels[l].g, topo, assign); // Partition 只依賴於這一層的 graph、topology、node 所在的 FPGA
            tlcBefore = p.tlc(); violBefore = p.violation();
            tlcAfter = tlcBefore; violAfter = violBefore;
            if (dl > t0) {
                FMStats st = fmRefine(p, timer, dl, rng, FMParams{});
                passes = st.passes;
                assign = p.assignment();
                tlcAfter = p.tlc(); violAfter = p.violation();
            }
        }
        carry = std::max(0.0, dl - now());
        if (verbose)
            std::fprintf(stderr, "[S3] level %2d n=%7d TLC %lld -> %lld  violation %lld -> %lld  "
                         "budget %.2fs used %.2fs  passes=%d\n",
                         l, levels[l].g.n, tlcBefore, tlcAfter, violBefore, violAfter,
                         share, now() - t0, passes);
        assign = project(assign, levels[l - 1].toCoarse);
    }

    // ===== S4 原始的圖（第 0 層）：跑 FM 完剩下的時間給低溫 SA =====
    // best：目前最好的合法解；fallback：完全沒有合法解時，違規最少的分配
    std::vector<int> best, fallback = assign;
    long long bestTlc = -1, fallbackViol;
    {
        Partition p(g, topo, assign);
        fallbackViol = p.violation();
        if (p.legal()) { best = assign; bestTlc = p.tlc(); }
        if (verbose) std::fprintf(stderr, "[S4] start TLC=%lld violation=%lld  %.2fs\n",
                                  p.tlc(), p.violation(), now());
        FMStats st = fmRefine(p, timer, tEnd, rng, FMParams{});
        if (p.legal() && (bestTlc < 0 || p.tlc() < bestTlc)) { best = p.assignment(); bestTlc = p.tlc(); }
        else if (bestTlc < 0 && p.violation() < fallbackViol) { fallback = p.assignment(); fallbackViol = p.violation(); }
        if (verbose) std::fprintf(stderr, "[S4] FM passes=%d TLC=%lld violation=%lld  %.2fs\n",
                                  st.passes, p.tlc(), p.violation(), now());
    }
    if (now() < tEnd) {
        // 有合法解就從它開始降 TLC；沒有就從違規最少的分配開始（SA cost function 中的 λ 會自動調大）
        Partition q(g, topo, bestTlc >= 0 ? best : fallback);
        SAResult r = simulatedAnnealing(q, timer, tEnd, rng, lowTempSA());
        if (r.foundLegal && (bestTlc < 0 || r.bestTlc < bestTlc)) { best = r.best; bestTlc = r.bestTlc; }
        if (verbose) std::fprintf(stderr, "[S4] SA iters=%lld best=%lld  %.2fs\n", r.iters, bestTlc, now());
    }

    if (bestTlc >= 0) { out = best; return true; }
    out = fallback;                                  // 沒有合法解：至少輸出違規最少的
    if (verbose) std::fprintf(stderr, "[S4] no legal solution, violation=%lld\n", fallbackViol);
    return false;
}
