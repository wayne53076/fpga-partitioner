// fm.cpp — K-way FM 局部優化
#include "fm.h"

#include <algorithm>
#include <cstdint>
#include <queue>
#include <tuple>

namespace {

// 更新鄰居 gain 時，pin 數超過這個值的超邊跳過（避免一次更新上萬個節點）。
// 被跳過的鄰居 gain 可能過期，但取出時一定會重新計算，所以不影響正確性。
constexpr int UPDATE_FANOUT = 64;
// 每次移動最多更新這麼多個鄰居
constexpr int UPDATE_CAP = 256;

struct Best {
    int to = -1;
    double cost = 0;   // 搬過去的成本變化（負 = 變好）
};

class FMPass {
public:
    FMPass(Partition& p, double lambda) : p_(p), g_(p.graph()), lambda_(lambda) {
        const int n = g_.n;
        locked_.assign(n, 0);
        ver_.assign(n, 0);
    }

    double cost() const { return (double)p_.tlc() + lambda_ * (double)p_.violation(); }

    // 回傳這一輪的改進量（>= 0）
    double run(const Timer& timer, double deadline, std::mt19937& rng,
               const FMParams& prm, bool& timedOut, long long& kept) {
        std::fill(locked_.begin(), locked_.end(), 0);
        heap_ = {};
        moves_.clear();

        // 1. 邊界節點進佇列
        std::vector<int> order(g_.n);
        for (int v = 0; v < g_.n; ++v) order[v] = v;
        std::shuffle(order.begin(), order.end(), rng);   // 同分時的順序隨機
        int boundary = 0;
        for (int v : order) {
            if ((v & 4095) == 0 && timer.elapsed() >= deadline) { timedOut = true; return 0; }
            Best b = bestMove(v);
            if (b.to < 0) continue;
            ++boundary;
            heap_.push({-b.cost, ++ver_[v], v});
        }
        const long long M = std::max<long long>(prm.earlyExitMin, (long long)(prm.earlyExitFrac * boundary));

        // 2. 依 gain 由大到小搬
        const double start = cost();
        double cur = start, bestCost = start;
        size_t bestIdx = 0;               // moves_[0, bestIdx) 是要保留的
        long long sinceBest = 0;
        long long step = 0;
        while (!heap_.empty()) {
            if ((++step & 63) == 0 && timer.elapsed() >= deadline) { timedOut = true; break; }
            auto [negc, ver, v] = heap_.top(); heap_.pop();
            if (locked_[v] || ver != ver_[v]) continue;          // 過期的項目
            Best b = bestMove(v);                                 // 重新確認
            if (b.to < 0) continue;
            if (-b.cost < negc - 1e-9) {                          // gain 變差了：放回去重排
                heap_.push({-b.cost, ++ver_[v], v});
                continue;
            }
            int from = p_.part(v);
            p_.move(v, b.to);
            locked_[v] = 1;
            moves_.push_back({v, from});
            cur += b.cost;
            if (cur < bestCost - 1e-9) { bestCost = cur; bestIdx = moves_.size(); sinceBest = 0; }
            else if (++sinceBest > M) break;                      // 提早結束
            updateNeighbors(v);
        }

        // 3. 倒帶回最佳時刻
        for (size_t i = moves_.size(); i > bestIdx; --i) p_.move(moves_[i - 1].first, moves_[i - 1].second);
        kept += (long long)bestIdx;
        return start - bestCost;
    }

private:
    Partition& p_;
    const Hypergraph& g_;
    double lambda_;
    std::vector<char> locked_;
    std::vector<unsigned> ver_;
    std::priority_queue<std::tuple<double, unsigned, int>> heap_;   // (gain, 版本, 節點)
    std::vector<std::pair<int, int>> moves_;                         // (節點, 原本的 FPGA)
    std::vector<int> buf_, cand_, order_;
    std::vector<double> fast_;

    // 1. 候選 = 容量允許的鄰居 FPGA
    // 2. fastGains 一次算出每個候選的 ΔTLC + λ·ΔlinkViol（不含 I/O）
    // 3. 依這個值由小到大，用 moveDelta 確認精確成本（含 I/O）。
    //    目前沒有 I/O 超出時，精確成本 >= 快速值，所以一旦「下一個候選的快速值」
    //    已經不比目前最佳的精確成本好，就可以停了 —— 通常只需要確認 1 個。
    Best bestMove(int v) {
        Best b;
        p_.neighborTargets(v, buf_);
        cand_.clear();
        for (int to : buf_) if (p_.canMove(v, to)) cand_.push_back(to);
        if (cand_.empty()) return b;
        p_.fastGains(v, cand_, lambda_, fast_);

        order_.resize(cand_.size());
        for (size_t i = 0; i < cand_.size(); ++i) order_[i] = (int)i;
        std::sort(order_.begin(), order_.end(), [&](int x, int y) { return fast_[x] < fast_[y]; });

        const bool noIoOver = p_.ioOver() == 0;
        for (int i : order_) {
            if (b.to >= 0 && noIoOver && fast_[i] >= b.cost) break;
            Partition::Delta d = p_.moveDelta(v, cand_[i]);
            double c = (double)d.tlc + lambda_ * (double)d.viol();
            if (b.to < 0 || c < b.cost) { b.to = cand_[i]; b.cost = c; }
        }
        return b;
    }

    void updateNeighbors(int v) {
        int updated = 0;
        auto touch = [&](int u) {
            if (u == v || locked_[u] || updated >= UPDATE_CAP) return;
            ++updated;
            Best b = bestMove(u);
            if (b.to >= 0) heap_.push({-b.cost, ++ver_[u], u});
        };
        for (int e : g_.srcOf[v]) {
            const Hyperedge& he = g_.edges[e];
            if ((int)he.sinks.size() + 1 > UPDATE_FANOUT) continue;
            for (int t : he.sinks) touch(t);
        }
        for (int e : g_.sinkOf[v]) {
            const Hyperedge& he = g_.edges[e];
            touch(he.src);
            if ((int)he.sinks.size() + 1 > UPDATE_FANOUT) continue;
            for (int t : he.sinks) touch(t);
        }
    }
};

}  // namespace

FMStats fmRefine(Partition& p, const Timer& timer, double deadline,
                 std::mt19937& rng, const FMParams& prm) {
    FMStats st;
    const Topology& topo = p.topology();
    long long maxCost = 1;
    for (int a = 0; a < topo.K; ++a)
        for (int b = 0; b < topo.K; ++b) maxCost = std::max<long long>(maxCost, topo.cost[a][b]);
    const double lambda = prm.lambda > 0 ? prm.lambda : 100.0 * maxCost;

    FMPass pass(p, lambda);
    for (int i = 0; i < prm.maxPasses; ++i) {
        if (timer.elapsed() >= deadline) { st.timedOut = true; break; }
        double before = pass.cost();
        bool to = false;
        double imp = pass.run(timer, deadline, rng, prm, to, st.moves);
        ++st.passes;
        if (to) { st.timedOut = true; break; }
        if (imp <= prm.minImprove * before) break;
    }
    return st;
}

int perturb(Partition& p, double frac, std::mt19937& rng) {
    const Hypergraph& g = p.graph();
    std::vector<int> boundary, buf;
    for (int v = 0; v < g.n; ++v) {
        p.neighborTargets(v, buf);
        if (!buf.empty()) boundary.push_back(v);
    }
    if (boundary.empty()) return 0;
    std::shuffle(boundary.begin(), boundary.end(), rng);
    int want = std::max(1, (int)(frac * boundary.size())), moved = 0;
    for (int i = 0; i < (int)boundary.size() && moved < want; ++i) {
        int v = boundary[i];
        p.neighborTargets(v, buf);
        std::shuffle(buf.begin(), buf.end(), rng);
        for (int to : buf) if (p.canMove(v, to)) { p.move(v, to); ++moved; break; }
    }
    return moved;
}
