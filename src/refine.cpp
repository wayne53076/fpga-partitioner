// refine.cpp — 模擬退火
//
// 目標函數：cost = TLC + λ × (linkViol + ioOver)
//   - 容量是硬限制：只做容量允許的搬移 / 交換。
//   - λ 會自動調整：不合法時變大（逼它修違規），合法時慢慢變小（讓它有空間降 TLC）。
// 溫度依「經過的時間比例」指數下降：T = T0 × (Tend/T0)^progress，
// 所以不管測資大小或機器快慢，都會剛好在時限內從高溫降到低溫。
#include "refine.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace {

// 挑一個目標 FPGA：大多從鄰居所在的 FPGA 挑，偶爾完全隨機
int pickTarget(Partition& p, int v, int K, std::mt19937& rng, double nbrProb,
               std::vector<int>& buf) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    if (U(rng) < nbrProb) {
        p.neighborTargets(v, buf);
        if (!buf.empty()) return buf[rng() % buf.size()];
    }
    if (K <= 1) return -1;
    int b = (int)(rng() % (K - 1));
    if (b >= p.part(v)) ++b;            // 跳過自己所在的 FPGA
    return b;
}

// 一次嘗試：挑節點 v、目標 b；放得下就評估搬移，放不下就（機率性地）評估交換。
// 回傳是否找到可評估的動作；有的話 d、swapWith 填好（swapWith = -1 表示單純搬移）。
bool proposeMove(Partition& p, int K, std::mt19937& rng, const SAParams& prm,
                 std::vector<int>& buf, int& v, int& b, int& swapWith, Partition::Delta& d) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    const Hypergraph& g = p.graph();
    v = (int)(rng() % g.n);
    if (g.srcOf[v].empty() && g.sinkOf[v].empty()) return false;   // 孤立節點：搬了也沒差
    b = pickTarget(p, v, K, rng, prm.nbrProb, buf);
    if (b < 0) return false;
    if (p.canMove(v, b)) {
        swapWith = -1;
        d = p.moveDelta(v, b);
        return true;
    }
    if (U(rng) >= prm.swapProb) return false;
    const auto& mem = p.members(b);
    if (mem.empty()) return false;
    int u = mem[rng() % mem.size()];
    if (!p.canSwap(v, u)) return false;
    swapWith = u;
    d = p.swapDelta(v, u);
    return true;
}

}  // namespace

SAResult simulatedAnnealing(Partition& p, const Timer& timer, double timeLimit,
                            std::mt19937& rng, const SAParams& prm) {
    SAResult res;
    const Topology& topo = p.topology();
    const int K = topo.K;
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::vector<int> buf;

    auto saveIfBest = [&]() {
        if (p.legal() && (!res.foundLegal || p.tlc() < res.bestTlc)) {
            res.foundLegal = true;
            res.bestTlc = p.tlc();
            res.best = p.assignment();
        }
    };
    saveIfBest();
    if (p.numNodes() == 0 || K <= 1) return res;

    // ---- λ：初始值 = 2 × 最大 link 成本（修好一個違規一定比任何單一 link 的成本划算）----
    long long maxCost = 1;
    for (int a = 0; a < K; ++a)
        for (int b = 0; b < K; ++b) maxCost = std::max<long long>(maxCost, topo.cost[a][b]);
    const double lambdaMin = prm.lambda0 > 0 ? prm.lambda0 : 2.0 * maxCost;
    double lambda = lambdaMin;
    auto costOf = [&](const Partition::Delta& d) { return (double)d.tlc + lambda * (double)d.viol(); };

    // ---- T0：取樣一些移動，讓一開始「變差移動」的平均接受率約為 startAccept ----
    double T0 = prm.T0;
    if (T0 <= 0) {
        std::vector<double> ups;
        for (int i = 0; i < 4000 && ups.size() < 500; ++i) {
            int v, b, u; Partition::Delta d;
            if (!proposeMove(p, K, rng, prm, buf, v, b, u, d)) continue;
            double c = costOf(d);
            if (c > 0) ups.push_back(c);
        }
        double ref = 1.0;
        if (!ups.empty()) {
            if (prm.t0Quantile > 0 && prm.t0Quantile < 1) {
                size_t k = (size_t)(prm.t0Quantile * (ups.size() - 1));
                std::nth_element(ups.begin(), ups.begin() + k, ups.end());
                ref = ups[k];
            } else {
                double sum = 0; for (double c : ups) sum += c;
                ref = sum / ups.size();
            }
        }
        T0 = ref / -std::log(prm.startAccept);
    }
    const double Tend = T0 * prm.Tend_ratio;
    const double tStart = timer.elapsed();
    const double span = std::max(1e-3, timeLimit - tStart);

    const double saveGap = std::min(0.2, 0.02 * span);
    double T = T0;
    long long accepted = 0, lastSaveIter = 0;
    double lastSaveTime = tStart;

    for (long long it = 0;; ++it) {
        if ((it & 1023) == 0) {
            double now = timer.elapsed();
            if (now >= timeLimit) break;
            if (prm.giveUpTime > 0 && !res.foundLegal && now >= prm.giveUpTime) break;
            double prog = (now - tStart) / span;
            T = T0 * std::pow(Tend / T0, prog);

            // 每 ~16k 次調整一次 λ
            if ((it & 16383) == 0 && it > 0) {
                if (p.violation() > 0) lambda *= prm.lambdaUp;
                else lambda = std::max(lambdaMin, lambda * prm.lambdaDown);
            }
            // 合法且比最佳好：最多每 saveGap 秒存一次（大測資複製整個陣列很花時間）。
            // saveGap 取 0.2 秒和「這段時間的 2%」的較小者，短時間的 SA 也能存得夠頻繁。
            if (p.legal() && (!res.foundLegal || p.tlc() < res.bestTlc) &&
                (!res.foundLegal || now - lastSaveTime > saveGap)) {
                saveIfBest();
                lastSaveTime = now;
                lastSaveIter = it;
            }
            if (prm.verbose && (it & ((1 << 20) - 1)) == 0)
                std::fprintf(stderr, "[SA] t=%.1fs T=%.3g λ=%.1f tlc=%lld link=%lld io=%lld best=%lld acc=%lld\n",
                             now, T, lambda, p.tlc(), p.linkViol(), p.ioOver(), res.bestTlc, accepted);
        }

        int v, b, u; Partition::Delta d;
        if (!proposeMove(p, K, rng, prm, buf, v, b, u, d)) continue;
        double c = costOf(d);
        if (c <= 0 || U(rng) < std::exp(-c / T)) {
            if (u < 0) p.move(v, b);
            else p.swap(v, u);
            ++accepted;
        }
        res.iters = it;
    }
    saveIfBest();
    (void)lastSaveIter;
    return res;
}
