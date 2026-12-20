// fm.cpp — K-way FM 局部優化
#include "fm.h"

#include <functional>
#include <algorithm>
#include <cstdint>
#include <queue>
#include <tuple>

namespace {

constexpr int UPDATE_FANOUT = 64;

struct Best {
    int to = -1;
    double delta = 0;   // 搬過去後成本 TLC + λ × V 的變化（負 = 變好）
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

        // 1. 把每個邊界節點的 delta 算出來，放進 min heap。
        std::vector<int> order(g_.n);
        for (int v = 0; v < g_.n; ++v) order[v] = v;
        std::shuffle(order.begin(), order.end(), rng);   // delta 相同時，順序隨機打亂
        int boundary = 0;
        for (int v : order) {
            if ((v & 4095) == 0 && timer.elapsed() >= deadline) { timedOut = true; return 0; }
            Best b = bestMove(v);
            if (b.to < 0) continue;
            ++boundary;
            heap_.push({b.delta, ++ver_[v], v});
        }
        const long long M = std::max<long long>(prm.earlyExitMin, (long long)(prm.earlyExitFrac * boundary));

        // 2. 每次拿出 delta 最小、還沒鎖住的節點，不管變好變差都搬，然後鎖住它，並更新鄰居的 delta。
        const double start = cost();
        double cur = start, bestCost = start;
        size_t bestIdx = 0;               // 只保留 moves_[0, bestIdx) 的移動，就是這一輪目前成本最低的狀態
        long long sinceBest = 0;
        long long step = 0;
        while (!heap_.empty()) {
            if ((++step & 63) == 0 && timer.elapsed() >= deadline) { timedOut = true; break; }
            auto [heapDelta, ver, v] = heap_.top(); heap_.pop();
            if (locked_[v] || ver != ver_[v]) continue;           // 過期的跳過
            Best b = bestMove(v);                                 // 重新確認 bestMove
            if (b.to < 0) continue;
            if (b.delta > heapDelta + 1e-9) {                          // delta 變差了：放回去重排
                heap_.push({b.delta, ++ver_[v], v});
                continue;
            }
            int from = p_.part(v);
            p_.move(v, b.to);
            locked_[v] = 1;
            moves_.push_back({v, from});
            cur += b.delta;
            if (cur < bestCost - 1e-9) { bestCost = cur; bestIdx = moves_.size(); sinceBest = 0; }
            else if (++sinceBest > M) break;                      // 連續 M 次搬移都沒有比最低點更好就提早結束。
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
    std::vector<char> locked_;                                       // 已經鎖住的節點
    std::vector<unsigned> ver_;
    using Item = std::tuple<double, unsigned, int>;                                    // (delta, 版本, 節點)
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> heap_;            // min heap：delta 最小的在最上面
    std::vector<std::pair<int, int>> moves_;                         // 回溯移動用 (節點, 原本的 FPGA)
    std::vector<int> buf_, cand_, order_;
    std::vector<double> fast_;

    // 找出 v 最好的搬移：在「鄰居所在、容量放得下」的 FPGA 中，挑 delta（TLC + λ × V 的變化）最小的那顆
    Best bestMove(int v) {
        Best b;
        p_.neighborTargets(v, buf_);
        cand_.clear();
        for (int to : buf_) if (p_.canMove(v, to)) cand_.push_back(to);
        if (cand_.empty()) return b;
        // cand_ : 容量允許的鄰居 FPGA
        // 算出每個候選的 ΔTLC + λ·ΔlinkViol（不含 I/O），估計的分數放在 fast_ (快速值)
        p_.fastDeltas(v, cand_, lambda_, fast_);

        order_.resize(cand_.size());
        for (size_t i = 0; i < cand_.size(); ++i) order_[i] = (int)i;
        std::sort(order_.begin(), order_.end(), [&](int x, int y) { return fast_[x] < fast_[y]; });

        const bool noIoOver = p_.ioOver() == 0;
        // 依快速值由小到大，用 moveDelta 確認精確 delta（= 快速值 + ΔioOver）。
        // 沒有 IO 超出時 ΔioOver ≥ 0，快速值是下限：
        // 下一個的快速值 ≥ 目前最好的精確 delta，後面都不可能更好。
        for (int i : order_) {
            if (b.to >= 0 && noIoOver && fast_[i] >= b.delta) break;
            Partition::Delta d = p_.moveDelta(v, cand_[i]);
            double c = (double)d.tlc + lambda_ * (double)d.viol();
            if (b.to < 0 || c < b.delta) { b.to = cand_[i]; b.delta = c; }
        }
        return b;
    }

    // v 剛搬走，要重算 v 鄰居的 delta
    void updateNeighbors(int v) {
        auto touch = [&](int u) { // 重新算鄰居 u 的 delta
            if (u == v || locked_[u]) return;
            Best b = bestMove(u);
            if (b.to >= 0) heap_.push({b.delta, ++ver_[u], u});
        };
        // 更新鄰居 delta 時，pin 數超過 UPDATE_FANOUT 的超邊跳過（加速）。
        // 被跳過的鄰居 delta 可能過期，但取出時一定會重新計算，所以不影響正確性。
        // 大超邊上的某一個節點搬走，通常只是讓這條超邊少接收一顆 FPGA，對其他節點的 delta 影響很小
        for (int e : g_.srcOf[v]) {                        // v 是 source 的超邊
            const Hyperedge& he = g_.edges[e];
            if ((int)he.sinks.size() + 1 > UPDATE_FANOUT) continue;
            for (int t : he.sinks) touch(t);               // 鄰居是所有 sink
        }
        for (int e : g_.sinkOf[v]) {                       // v 是 sink 的超邊
            const Hyperedge& he = g_.edges[e];
            touch(he.src);                                 // 鄰居是 source 一定更新
            if ((int)he.sinks.size() + 1 > UPDATE_FANOUT) continue;
            for (int t : he.sinks) touch(t);               // 鄰居是其他 sink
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
        double improve = pass.run(timer, deadline, rng, prm, to, st.moves);
        ++st.passes;
        if (to) { st.timedOut = true; break; }
        if (improve <= prm.minImprove * before) break;
    }
    return st;
}

