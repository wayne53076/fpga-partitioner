// refine.cpp — 模擬退火（四個要素的說明見 refine.h）
//   解空間：符合容量的分配（link、IO 可暫時違反）
//   移動：  把一個節點搬到它的鄰居 FPGA
//   cost function：f = TLC + λ × (linkViol + ioOver)，λ 依合法與否自動調整
//   排程：  T0 由取樣的變差量決定，依時間比例指數降溫，記錄看過的最佳合法解
#include "refine.h"

#include <algorithm>
#include <cmath>

namespace {

// 一次嘗試：隨機挑 v，從 v 的鄰居所在的 FPGA 隨機挑目標 b，算出搬過去的 delta。
// v 沒有鄰居 FPGA，或 b 放不下 v，就回傳 false（這一步跳過）。
bool proposeMove(Partition& p, std::mt19937& rng, std::vector<int>& buf,
                 int& v, int& b, Partition::Delta& d) {
    v = (int)(rng() % p.numNodes());
    p.neighborTargets(v, buf);
    if (buf.empty()) return false;                 // 沒有鄰居 FPGA：搬去哪裡都只會變差
    b = buf[rng() % buf.size()];
    if (!p.canMove(v, b)) return false;            // 放不下
    d = p.moveDelta(v, b);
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
    const double lambdaMin = 2.0 * maxCost;
    double lambda = lambdaMin;
    // Δf = f(x′) − f(x)：從目前的分配 x，做一次移動換到 x′ 之後，cost function 變了多少。
    auto deltaOf = [&](const Partition::Delta& d) { return (double)d.tlc + lambda * (double)d.viol(); };

    // ---- T0：取樣一些移動的「變差量」，取第 t0Quantile 分位數當基準 ref，
    //      找一個 T0 讓一個常見的小幅度變差，一開始有 startAccept 的機率被接受：exp(−ref / T0) = startAccept ----
    double T0 = 1.0;
    {
        std::vector<double> ups; // 變差的 
        for (int i = 0; i < 4000 && ups.size() < 500; ++i) {
            int v, b; Partition::Delta d;
            if (!proposeMove(p, rng, buf, v, b, d)) continue;
            double c = deltaOf(d);
            if (c > 0) ups.push_back(c);
        }
        double ref = 1.0;
        if (!ups.empty()) {
            if (prm.t0Quantile > 0 && prm.t0Quantile < 1) {
                size_t k = (size_t)(prm.t0Quantile * (ups.size() - 1));
                std::nth_element(ups.begin(), ups.begin() + k, ups.end());
                ref = ups[k];
            }
        }
        T0 = ref / -std::log(prm.startAccept);
    }
    const double Tend = T0 * prm.Tend_ratio;
    const double tStart = timer.elapsed();
    const double span = std::max(1e-3, timeLimit - tStart);

    const double saveGap = std::min(0.2, 0.02 * span);
    double T = T0;
    double lastSaveTime = tStart;

    for (long long it = 0;; ++it) {
        if ((it & 1023) == 0) {
            double now = timer.elapsed();
            if (now >= timeLimit) break;
            double prog = (now - tStart) / span;
            T = T0 * std::pow(Tend / T0, prog); // 每 1024 次迭代依經過的時間更新一次溫度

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
            }
        }

        int v, b; Partition::Delta d;
        if (!proposeMove(p, rng, buf, v, b, d)) continue;
        double c = deltaOf(d);
        if (c <= 0 || U(rng) < std::exp(-c / T)) p.move(v, b);
        res.iters = it;
    }
    saveIfBest();
    return res;
}
