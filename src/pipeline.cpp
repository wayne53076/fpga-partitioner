// pipeline.cpp — 多層流程與時間表（說明見 pipeline.h）
#include "pipeline.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include "fm.h"
#include "initial.h"
#include "multilevel.h"
#include "partition.h"
#include "refine.h"

bool parseVariant(const std::string& s, Variant& v) {
    if (s == "A") v = Variant::A_FM;
    else if (s == "B") v = Variant::B_SA;
    else if (s == "C") v = Variant::C_FMSA;
    else if (s == "D") v = Variant::D_ENDS;
    else if (s == "base") v = Variant::BASE;
    else return false;
    return true;
}

const char* variantName(Variant v) {
    switch (v) {
        case Variant::A_FM: return "A(FM)";
        case Variant::B_SA: return "B(SA)";
        case Variant::C_FMSA: return "C(FM+SA)";
        case Variant::D_ENDS: return "D(ends only)";
        case Variant::BASE: return "base";
    }
    return "?";
}

namespace {

SAParams lowTempSA() {
    SAParams prm;
    prm.startAccept = SA_START_ACCEPT;
    prm.Tend_ratio = SA_TEND_RATIO;
    prm.t0Quantile = SA_T0_QUANTILE;
    prm.giveUpTime = 0;
    if (std::getenv("SA_VERBOSE")) prm.verbose = true;   // 除錯用
    return prm;
}

// 在某一層上微調 a（就地更新為這段時間內最好的合法解）
void refineLevel(const Hypergraph& gl, const Topology& topo, std::vector<int>& a,
                 bool useSA, const Timer& timer, double deadline, std::mt19937& rng,
                 int& passes) {
    Partition p(gl, topo, a);
    if (useSA) {
        SAResult r = simulatedAnnealing(p, timer, deadline, rng, lowTempSA());
        if (r.foundLegal) a = r.best;
    } else {
        FMStats st = fmRefine(p, timer, deadline, rng, FMParams{});
        passes = st.passes;
        if (p.legal()) a = p.assignment();
    }
}

}  // namespace

bool runPipeline(const Hypergraph& g, const Topology& topo, Variant var,
                 const Timer& timer, double tEnd, std::mt19937& rng,
                 std::vector<int>& out, bool verbose) {
    auto now = [&]() { return timer.elapsed(); };
    auto tlcOf = [&](const Hypergraph& gl, const std::vector<int>& a) {
        Partition p(gl, topo, a);
        return p.tlc();
    };

    // ===== S1 打包 =====
    std::vector<Level> levels = coarsen(g, topo, /*capRatio=*/0.2,
                                        /*targetNodes=*/std::max(30 * topo.K, 200), rng);
    const int L = (int)levels.size() - 1;
    if (verbose)
        std::fprintf(stderr, "[S1] %s: %d levels, coarsest n=%d  %.2fs\n",
                     variantName(var), L + 1, levels[L].g.n, now());

    // ===== S2 最粗層初始解 =====
    const double s2End = std::min(tEnd, now() + S2_FRAC * tEnd);
    std::vector<int> a;
    int lv = L;
    for (; lv >= 0; --lv) {
        double budget = s2End - now();
        if (budget <= 0) { lv = -1; break; }
        if (multilevelInitial(levels[lv].g, topo, rng, /*maxTries=*/1000, a, budget)) break;
    }
    if (lv < 0) {
        if (verbose) std::fprintf(stderr, "[S2] no legal solution  %.2fs\n", now());
        return false;
    }
    if (verbose)
        std::fprintf(stderr, "[S2] legal at level %d (n=%d) TLC=%lld  %.2fs\n",
                     lv, levels[lv].g.n, tlcOf(levels[lv].g, a), now());

    if (var == Variant::BASE) {
        for (int l = lv; l > 0; --l) a = project(a, levels[l - 1].toCoarse);
        out = a;
        return true;
    }

    // ===== S3 逐層拆包（第 lv 層 ~ 第 1 層）=====
    const double s3Budget = S3_FRAC * std::max(0.0, tEnd - now());
    double W = 0;
    for (int l = lv; l >= 1; --l) W += levels[l].g.n;
    double carry = 0;
    for (int l = lv; l >= 1; --l) {
        const double share = (W > 0 ? s3Budget * levels[l].g.n / W : 0.0) + carry;
        const double t0 = now();
        const double dl = std::min(tEnd, t0 + share);
        const bool doRefine = !(var == Variant::D_ENDS && l != lv);
        long long before = verbose ? tlcOf(levels[l].g, a) : 0;
        int passes = 0;
        if (doRefine && dl > t0)
            refineLevel(levels[l].g, topo, a, var == Variant::B_SA, timer, dl, rng, passes);
        carry = std::max(0.0, dl - now());
        if (verbose)
            std::fprintf(stderr, "[S3] level %2d n=%7d TLC %lld -> %lld  budget %.2fs used %.2fs%s  passes=%d\n",
                         l, levels[l].g.n, before, tlcOf(levels[l].g, a), share, now() - t0,
                         doRefine ? "" : " (skipped)", passes);
        a = project(a, levels[l - 1].toCoarse);
    }

    // ===== S4 最細層 =====
    auto pp = std::make_unique<Partition>(g, topo, a);
    const Partition& p0 = *pp;
    std::vector<int> best = a;
    long long bestTlc = p0.tlc();
    auto keepIfBetter = [&](const std::vector<int>& cand, long long t) {
        if (t < bestTlc) { best = cand; bestTlc = t; }
    };
    if (verbose) std::fprintf(stderr, "[S4] start TLC=%lld  %.2fs\n", bestTlc, now());

    if (var == Variant::B_SA) {
        SAResult r = simulatedAnnealing(*pp, timer, tEnd, rng, lowTempSA());
        if (r.foundLegal) keepIfBetter(r.best, r.bestTlc);
        if (verbose) std::fprintf(stderr, "[S4] SA iters=%lld best=%lld  %.2fs\n", r.iters, bestTlc, now());
    } else {
        // 第一段：FM 跑到收斂（A、C、D 都一樣）
        FMStats st = fmRefine(*pp, timer, tEnd, rng, FMParams{});
        if (pp->legal()) keepIfBetter(pp->assignment(), pp->tlc());
        if (verbose) std::fprintf(stderr, "[S4] FM passes=%d TLC=%lld  %.2fs\n", st.passes, bestTlc, now());

        if (var == Variant::A_FM) {
            // 第二段：擾動 + FM，比最佳差就退回最佳
            int rounds = 0, improved = 0;
            while (now() < tEnd) {
                perturb(*pp, PERTURB_FRAC, rng);
                fmRefine(*pp, timer, tEnd, rng, FMParams{});
                ++rounds;
                if (pp->legal() && pp->tlc() < bestTlc) { keepIfBetter(pp->assignment(), pp->tlc()); ++improved; }
                else if (now() < tEnd) pp = std::make_unique<Partition>(g, topo, best);   // 退回最佳
            }
            if (verbose) std::fprintf(stderr, "[S4] perturb rounds=%d improved=%d best=%lld  %.2fs\n",
                                      rounds, improved, bestTlc, now());
        } else {
            // 第二段（C、D）：低溫 SA 用完剩下的時間
            Partition q(g, topo, best);
            SAResult r = simulatedAnnealing(q, timer, tEnd, rng, lowTempSA());
            if (r.foundLegal) keepIfBetter(r.best, r.bestTlc);
            if (verbose) std::fprintf(stderr, "[S4] SA iters=%lld best=%lld  %.2fs\n", r.iters, bestTlc, now());
        }
    }
    out = best;
    return true;
}
