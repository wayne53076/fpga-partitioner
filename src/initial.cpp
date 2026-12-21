// initial.cpp — 在某一層的圖上產生初始分配（pipeline 的 Stage 2 用）
//
// 名詞（和報告一致）
//   虛擬拓樸  所有 FPGA 兩兩相連、link 成本都是 1、I/O 沒有上限；容量和實際的拓樸相同。
//   block     partition 分出來的 K 組節點，編號 0..K−1。block p 的容量和 FPGA p 相同，
//             但還沒決定放到哪顆 FPGA（由 mapParts 決定）。
//             partition 時（Builder、descend）程式裡說的「FPGA」都是 block。
//   切割成本 C  C = Σ（每條超邊 e）w(e) ×（e 的節點分布在幾個 block − 1）。
//             在虛擬拓樸上，TLC 就等於 C。LocalSearch 直接算 C（變數 cut）。
//   違規量 V   V = linkViol + ioOver（不含容量，容量為硬限制）。Probe 在實際的拓樸上算。
//              linkViol = Σ（每個 sink）w，只算「所在 FPGA 和 source 所在 FPGA 沒有 link」的 sink
//              （以 sink 數計：超邊的 sink 一個一個搬走時，違規量才會逐步下降）
//              ioOver   = Σ（每顆 FPGA）max(0, IO 用量 − IO 上限)
//   目標量    partition 時每個 block 要填到的量 ≈ 總需求 × 它的容量 / 總容量（type 1、type 2 各一個）
//   起點順序  一開始就算好、之後不變的節點順序（大小優先，再看連接的超邊數，乘上 ±15% 的擾動），
//             決定一個 block 從哪個節點開始填。
//   gain      填 block 時，節點 u 和目前這個 block 裡的節點共用的超邊權重加總（同一條超邊上
//             每有一個節點在這個 block 裡就加一次 w）。是 C 會省多少的估計值，不精確。
//
// 做法：partition 再 mapping
// 1. partition：在虛擬拓樸上，只在容量限制下把節點分到 K 個 block，讓 C 越小越好：
//      (a) 第一步，依序填滿每個 block：一次處理一個 block，先放入起點順序最前面的節點，
//          之後不斷加入 gain 最大的節點；沒有可以加的鄰居，就再放入起點順序中的下一個節點，
//          直到這個 block 達到目標量，再換下一個。
//          沒被放進任何 block 的剩餘節點，隨機放到容量還放得下的 block。
//      (b) 第二步，hill climbing：逐一嘗試把節點搬到鄰居所在的 block，只接受讓 C 變小的搬移。
// 2. mapping：依 block 之間的通訊量 T[p][q]，決定每個 block 放到哪顆 FPGA（排列搜尋），
//    讓通訊多的兩個 block 落在有 link、成本低的 FPGA 上。
// 1、2 重複產生候選，找到 V = 0 的就停，否則回傳 V 最小的。
// 回傳的分配一定符合容量，但 V 可能不是 0 —— 交給後面帶懲罰的 FM / SA 修。

#include "initial.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <numeric>
#include <queue>
#include <utility>
#include <vector>

namespace {

// 填 block 時更新 gain，sink 超過這個數量的高 fanout 超邊就跳過（展開太慢，也幾乎不提供資訊）
constexpr int FANOUT_SKIP = 200;

// 稀疏計數表：(fpga, count)，只存 count > 0 的
using CntList = std::vector<std::pair<int, int>>;

void cntAdd(CntList& lst, int f, int d) {
    for (size_t i = 0; i < lst.size(); ++i) {
        if (lst[i].first == f) {
            lst[i].second += d;
            if (lst[i].second == 0) { lst[i] = lst.back(); lst.pop_back(); }
            return;
        }
    }
    if (d > 0) lst.push_back({f, d});
}

// partition 第一步：依序填滿每個 block（只考慮容量，在虛擬拓樸上）
struct Builder {
    const Hypergraph& g;
    const Topology& topo;                        // 只用到 FPGA 數量與容量

    std::vector<int> assign;                     // -1 = 還沒放
    std::vector<std::array<long long, 2>> used;  // 每顆 FPGA 已用的容量

    using Item = std::pair<double, int>;
    // gain[u]：見檔頭定義，只對 gainOwner[u] 這個 block 有意義
    std::vector<double> gain;
    std::vector<int> gainOwner;
    std::priority_queue<Item> heap;

    Builder(const Hypergraph& g_, const Topology& t_) : g(g_), topo(t_) {}

    void reset() {
        assign.assign(g.n, -1);
        used.assign(topo.K, {0, 0});
    }

    // 更新 gain，push 進 heap
    void bump(int u, double w, int f) {
        if (assign[u] >= 0) return;
        if (gainOwner[u] != f) { gainOwner[u] = f; gain[u] = 0; }
        gain[u] += w;
        heap.push({gain[u], u});
    }

    // u 剛放進 f：u 的每個鄰居（同一條超邊上的其他節點）gain 加上該超邊的 w
    // sink 數超過 FANOUT_SKIP 的超邊不展開 sink（source 仍會加），
    // 因為 1. 計算量太大 2. 本來就幾乎一定會被切開
    void forNeighbors(int u, int f) {
        // u 是 source 的超邊
        for (int e : g.srcOf[u]) {
            const Hyperedge& he = g.edges[e];
            if ((int)he.sinks.size() > FANOUT_SKIP) continue;
            for (int t : he.sinks) bump(t, (double)he.w, f);
        }
        // u 是 sink 的超邊
        for (int e : g.sinkOf[u]) {
            const Hyperedge& he = g.edges[e];
            bump(he.src, (double)he.w, f);
            if ((int)he.sinks.size() > FANOUT_SKIP) continue;
            for (int t : he.sinks) if (t != u) bump(t, (double)he.w, f);
        }
    }

    // 剩下的節點：在容量放得下的 FPGA 中隨機挑一顆
    int chooseLeftover(int v, std::mt19937& rng) {
        int best = -1;
        unsigned bestR = 0;
        for (int f = 0; f < topo.K; ++f) {
            if (used[f][0] + g.nodeRes[v][0] > topo.fpga[f].cap[0] ||
                used[f][1] + g.nodeRes[v][1] > topo.fpga[f].cap[1]) continue;   // 放不下
            unsigned r = rng();
            if (best < 0 || r > bestR) { best = f; bestR = r; }
        }
        return best;
    }

    // 成功（所有節點都放得下容量）回傳 true
    bool build(std::mt19937& rng) {
        reset();
        const int n = g.n, K = topo.K;

        // 每個 block 的目標量（見檔頭定義）
        std::array<long long, 2> demand{0, 0}, capSum{0, 0};
        for (int v = 0; v < n; ++v) { demand[0] += g.nodeRes[v][0]; demand[1] += g.nodeRes[v][1]; }
        for (int f = 0; f < K; ++f) { capSum[0] += topo.fpga[f].cap[0]; capSum[1] += topo.fpga[f].cap[1]; }
        if (demand[0] > capSum[0] || demand[1] > capSum[1]) return false;

        // 起點順序（見檔頭定義）：決定 block 從哪個節點開始填
        std::uniform_real_distribution<double> noise(0.85, 1.15);
        std::vector<double> key(n);
        for (int v = 0; v < n; ++v) {
            double size = g.nodeRes[v][0] + g.nodeRes[v][1];
            double deg = (double)g.srcOf[v].size() + g.sinkOf[v].size();
            key[v] = (size * 1e6 + deg) * noise(rng);
        }
        std::vector<int> seeds(n);
        std::iota(seeds.begin(), seeds.end(), 0);
        std::sort(seeds.begin(), seeds.end(), [&](int a, int b) { return key[a] > key[b]; });
        size_t seedPtr = 0;

        gain.assign(n, 0.0);
        gainOwner.assign(n, -1);

        // 依隨機順序填每個 block（這一步不考慮拓樸）
        std::vector<int> order(K);
        std::iota(order.begin(), order.end(), 0);
        std::shuffle(order.begin(), order.end(), rng);

        for (int f : order) {
            std::array<long long, 2> target;
            for (int t = 0; t < 2; ++t) {
                long long cap = topo.fpga[f].cap[t];
                target[t] = capSum[t] == 0 ? 0 : std::min(cap, demand[t] * cap  / capSum[t] + 1);
            }

            heap = std::priority_queue<Item>();

            int seedFails = 0;
            while (used[f][0] < target[0] || used[f][1] < target[1]) { 
                if (heap.empty()) {
                    // seedPtr 之前的節點都放完了，直接從後面開始找
                    while (seedPtr < seeds.size() && assign[seeds[seedPtr]] >= 0) ++seedPtr;
                    int found = -1;
                    // 沒有可以加的鄰居：放入起點順序中下一個還沒放、放進去還在目標量內的節點
                    for (size_t i = seedPtr; i < seeds.size(); ++i) {
                        int u = seeds[i];
                        if (assign[u] < 0 &&
                            used[f][0] + g.nodeRes[u][0] <= target[0] &&
                            used[f][1] + g.nodeRes[u][1] <= target[1]) { found = u; break; }
                    }
                    if (found < 0 || ++seedFails > 1000) break;
                    heap.push({0.0, found});
                    if (gainOwner[found] != f) { gainOwner[found] = f; gain[found] = 0; }
                }
                auto [gv, u] = heap.top(); heap.pop();
                if (assign[u] >= 0) continue;
                if (gv < gain[u]) continue;   // 過期的項目（u 之後又被加過分，有更新的那筆）
                if (used[f][0] + g.nodeRes[u][0] > target[0] ||
                    used[f][1] + g.nodeRes[u][1] > target[1]) continue; // FPGA 放不下
                // 把 u 放到 f 裡
                used[f][0] += g.nodeRes[u][0];
                used[f][1] += g.nodeRes[u][1];
                assign[u] = f;
                forNeighbors(u, f);
            }
        }

        // 剩下的節點：依起點順序逐一放
        for (int u : seeds) {
            if (assign[u] >= 0) continue;
            int f = chooseLeftover(u, rng);
            if (f < 0) return false;               // 容量真的放不下
            used[f][0] += g.nodeRes[u][0];
            used[f][1] += g.nodeRes[u][1];
            assign[u] = f;
        }
        return true;
    }
};

// partition 第二步：hill climbing
//   descend()   在一個完整的分配上降低 C
// 只用在虛擬拓樸：只用到 FPGA 數量與容量，不看 link 成本、link 有無、IO。
struct LocalSearch {
    const Hypergraph& g;
    const Topology& topo;                        // 只用到 FPGA 數量與容量

    std::vector<int> assign;
    std::vector<std::array<long long, 2>> used;
    std::vector<CntList> sinkCnt;                // 每條超邊：在各 FPGA 上的 sink 數

    long long cut = 0;                           // C（見檔頭定義）

    LocalSearch(const Hypergraph& g_, const Topology& t_, const std::vector<int>& a)
        : g(g_), topo(t_), assign(a) {
        const int K = topo.K;
        used.assign(K, {0, 0});
        sinkCnt.assign(g.edges.size(), {});
        for (int v = 0; v < g.n; ++v) {
            int f = assign[v];
            used[f][0] += g.nodeRes[v][0];
            used[f][1] += g.nodeRes[v][1];
            for (int e : g.sinkOf[v]) cntAdd(sinkCnt[e], f, 1);
        }
        for (int e = 0; e < (int)g.edges.size(); ++e) applyEdge(e, assign[g.edges[e].src], +1);
    }

    // 把一條超邊對 C 的貢獻加入（sign = +1）或扣除（sign = −1）。
    // 貢獻 = w ×（有 sink、而且不是 source 那顆的 FPGA 數）
    void applyEdge(int e, int srcF, int sign) {
        const long long w = g.edges[e].w;
        for (const auto& p : sinkCnt[e])
            if (p.first != srcF) cut += sign * w;   // sink 和 source 在同一顆 FPGA 的不算
    }

    // 把 v 從 fromF 搬到 toF 的 ΔC（搬之後 − 搬之前），不改變狀態。
    long long moveDelta(int v, int toF) {
        const int fromF = assign[v];
        long long dT = 0;
        // v 是 source：sink 不動，source 從 fromF 換到 toF
        for (int e : g.srcOf[v]) {
            const long long w = g.edges[e].w;
            for (const auto& p : sinkCnt[e]) {
                if (p.first == fromF) dT += w;   // fromF 原本有 sink，現在要開始接收
                if (p.first == toF)   dT -= w;   // toF 原本要接收，現在變成 source 那顆
            }
        }
        // v 是 sink：source 不動，一個 sink 從 fromF 移動到 toF
        for (int e : g.sinkOf[v]) {
            const long long w = g.edges[e].w;
            const int srcF = assign[g.edges[e].src];
            int cFrom = 0, cTo = 0;                     // fromF、toF 上原本的 sink 數
            for (const auto& p : sinkCnt[e]) {
                if (p.first == fromF) cFrom = p.second;
                if (p.first == toF)   cTo   = p.second;
            }
            if (cFrom == 1 && fromF != srcF) dT -= w;   // fromF 不用再接收
            if (cTo == 0   && toF   != srcF) dT += w;     // toF 開始要接收
        }
        return dT;
    }

    // 把 v 從 fromF 搬到 toF，更新 C、FPGA 容量
    void move(int v, int toF) {
        const int fromF = assign[v];
        for (int e : g.srcOf[v]) applyEdge(e, fromF, -1);
        for (int e : g.sinkOf[v]) applyEdge(e, assign[g.edges[e].src], -1);
        for (int e : g.sinkOf[v]) { cntAdd(sinkCnt[e], fromF, -1); cntAdd(sinkCnt[e], toF, +1); }
        used[fromF][0] -= g.nodeRes[v][0]; used[fromF][1] -= g.nodeRes[v][1];
        used[toF][0]   += g.nodeRes[v][0]; used[toF][1]   += g.nodeRes[v][1];
        assign[v] = toF;
        for (int e : g.srcOf[v]) applyEdge(e, toF, +1);
        for (int e : g.sinkOf[v]) applyEdge(e, assign[g.edges[e].src], +1);
    }

    // 列出節點 v 的鄰居所在、但 v 自己不在的那些 FPGA（不重複），放在 out。
    // 目標是讓 C 變小時，只有搬到這些 FPGA 才可能變好；
    // 沒有鄰居 block 的節點會得到空集合，直接跳過。
    // 加入 f 的條件：f 不是 v 現在所在的 fromF，而且這次還沒加過（mark[f] != stamp）
    void neighborTargets(int v, std::vector<int>& out, std::vector<std::int64_t>& mark, std::int64_t& stamp) {
        out.clear();
        ++stamp;
        const int fromF = assign[v];                 // v 現在所在的 FPGA
        // v 是 source 的超邊：sink 所在的 FPGA
        for (int e : g.srcOf[v])
            for (const auto& p : sinkCnt[e]) {
                int f = p.first;
                if (f != fromF && mark[f] != stamp) { mark[f] = stamp; out.push_back(f); }
            }
        // v 是 sink 的超邊：source 所在的 FPGA，以及其他 sink 所在的 FPGA
        for (int e : g.sinkOf[v]) {
            int srcF = assign[g.edges[e].src];
            if (srcF != fromF && mark[srcF] != stamp) { mark[srcF] = stamp; out.push_back(srcF); }
            for (const auto& p : sinkCnt[e]) {
                int f = p.first;
                if (f != fromF && mark[f] != stamp) { mark[f] = stamp; out.push_back(f); }
            }
        }
    }

    // hill climbing：每一輪把所有節點（順序打亂）都試一次，最多 maxPasses 輪。
    // 每個節點試著搬到鄰居所在的 FPGA，不能超過容量；
    // 只接受讓 C 變小的搬移。
    void descend(std::mt19937& rng, int maxPasses) {
        std::vector<int> order(g.n), cand;
        std::iota(order.begin(), order.end(), 0);
        std::vector<std::int64_t> mark(topo.K, -1);
        std::int64_t stamp = 0;
        for (int pass = 0; pass < maxPasses; ++pass) {
            std::shuffle(order.begin(), order.end(), rng);
            long long gained = 0;
            for (int v : order) {
                neighborTargets(v, cand, mark, stamp);    // 只看鄰居所在的 block；沒有鄰居 block 的節點會得到空集合
                int bestTo = -1;                          // 最好的目的地，-1 = 不搬
                long long bestDT = 0;                     // 0 = 不搬；只有比不搬更好的才會被記下
                for (int toF : cand) {                    // toF：要搬去的 FPGA
                    if (used[toF][0] + g.nodeRes[v][0] > topo.fpga[toF].cap[0] ||
                        used[toF][1] + g.nodeRes[v][1] > topo.fpga[toF].cap[1]) continue;   // 放不下
                    long long dT = moveDelta(v, toF);
                    if (dT < bestDT) { bestTo = toF; bestDT = dT; }
                }
                if (bestTo >= 0) { move(v, bestTo); gained -= bestDT; }
            }
            if (gained * 1000 <= cut) break;      // 改進不到 0.1% 就停
        }
    }
};

// 評估候選：在一個完整的分配上（實際的拓樸），算出違規量 V 和容量超出量。
//   violation() 回傳 V（用在 initialPartition 評估候選）
struct Probe {
    long long linkViol = 0, ioOver = 0;          // 見檔頭定義
    long long capOver = 0;                       // 所有 FPGA 的容量超出量加總

    Probe(const Hypergraph& g, const Topology& topo, const std::vector<int>& assign) {
        const int K = topo.K;
        std::vector<std::array<long long, 2>> used(K, {0, 0});
        std::vector<long long> ioUsed(K, 0);     // FPGA f 用了多少 IO 腳位
        for (int v = 0; v < g.n; ++v) {
            used[assign[v]][0] += g.nodeRes[v][0];
            used[assign[v]][1] += g.nodeRes[v][1];
        }
        CntList cnt;                             // 這條超邊：在各 FPGA 上的 sink 數
        for (const Hyperedge& he : g.edges) {
            cnt.clear();
            for (int t : he.sinks) cntAdd(cnt, assign[t], 1);
            const int srcF = assign[he.src];
            const long long w = he.w;
            bool any = false;
            for (const auto& p : cnt) {
                int f = p.first;
                if (f == srcF) continue;         // sink 和 source 在同一顆 FPGA
                any = true;
                ioUsed[f] += w;                  // FPGA f 要用 w 個腳位接收
                if (!topo.reachable(srcF, f)) linkViol += w * p.second;   // 兩個 FPGA 沒有 link，更新 linkViol
            }
            if (any) ioUsed[srcF] += w;          // source 那顆要用 w 個腳位送出
        }
        for (int f = 0; f < K; ++f) {
            ioOver += std::max(0LL, ioUsed[f] - topo.fpga[f].io);
            for (int t = 0; t < 2; ++t) capOver += std::max(0LL, used[f][t] - topo.fpga[f].cap[t]);
        }
    }

    long long capOverflow() const { return capOver; }
    long long violation() const { return linkViol + ioOver; }
};

// mapping：決定每個 block 放到哪顆 FPGA（一個排列 π），讓通訊多的兩個 block 落在有 link、成本低的 FPGA 上。
//
// 衡量標準（用到的資料都只看 partition 的結果，和 π 無關）
//   T[p][q]  block p 和 q 之間的通訊量（不分方向，T[p][q] = T[q][p]）：
//            每條超邊，source 在 p、且有 sink 在 q（q ≠ p）時，T[p][q]、T[q][p] 各加一次 w。
//            link 是雙向的（cost[a][b] = cost[b][a]），所以只需要兩顆之間的總通訊量。
//   io[p]    block p 的 IO 用量（送出 + 接收）
//   used[p]  block p 的容量用量（type 1、type 2）
//   cost function g(π) = total(π) = Σ（p < q，π(p)、π(q) 有 link）T[p][q] × cost[π(p)][π(q)]       ← TLC
//                + BIG ×（Σ（p < q，沒有 link）T[p][q] + Σ_p IO 超出量）              ← 違規（近似 V）
//                + HUGE_PEN × Σ_p 容量超出量                                          ← 容量
//
// 作法：成對交換的局部搜尋。從 π = 恆等（block p → FPGA p）開始，試著交換每一對 (p, q)，
//       代價變低就保留，直到沒有改進；再從 29 個隨機排列重做（K ≤ 2 時只做一次），取代價最低的。
std::vector<int> mapParts(const Hypergraph& g, const Topology& topo,
                          const std::vector<int>& part, std::mt19937& rng) {
    const int K = topo.K;
    std::vector<std::vector<long long>> T(K, std::vector<long long>(K, 0));
    std::vector<long long> io(K, 0);
    std::vector<std::array<long long, 2>> used(K, {0, 0});
    for (int v = 0; v < g.n; ++v) { used[part[v]][0] += g.nodeRes[v][0]; used[part[v]][1] += g.nodeRes[v][1]; }
    std::vector<int> mark(K, -1);
    for (int e = 0; e < (int)g.edges.size(); ++e) {
        const Hyperedge& he = g.edges[e];
        int p = part[he.src];
        mark[p] = e;
        bool any = false;
        for (int t : he.sinks) {
            int q = part[t];
            if (mark[q] == e) continue;
            mark[q] = e;
            T[p][q] += he.w; T[q][p] += he.w;   // p 和 q 之間的通訊（不分方向）
            io[q] += he.w;                      // q 要用 w 個腳位接收
            any = true;
        }
        if (any) io[p] += he.w;                 // p 要用 w 個腳位送出
    }

    const long long BIG = 1000000;
    const long long HUGE_PEN = 1000000000000LL;   // 容量是硬限制：比任何 link 違規都重
    struct Cost {
        const Topology& topo;
        int K;
        const std::vector<std::vector<long long>>& T;
        const std::vector<long long>& io;
        const std::vector<std::array<long long, 2>>& used;
        long long BIG, HUGE_PEN;

        // block p 放在 FPGA f：HUGE_PEN × 容量超出量 + BIG × IO 超出量
        long long selfCost(int p, int f) const {
            long long c = 0;
            for (int t = 0; t < 2; ++t) c += std::max(0LL, used[p][t] - topo.fpga[f].cap[t]) * HUGE_PEN;
            c += std::max(0LL, io[p] - topo.fpga[f].io) * BIG;
            return c;
        }
        // FPGA f 和 h 之間通訊量 w 的代價：有 link → w × cost，沒有 link → w × BIG
        long long pairCost(int f, int h, long long w) const {
            if (w == 0 || f == h) return 0;
            return topo.reachable(f, h) ? w * topo.cost[f][h] : w * BIG;
        }
        // 排列 π 的總代價（見上方公式）= Σ_p selfCost + Σ（p < q）pairCost
        long long total(const std::vector<int>& pi) const {
            long long c = 0;
            for (int p = 0; p < K; ++p) {
                c += selfCost(p, pi[p]);
                for (int q = p + 1; q < K; ++q) c += pairCost(pi[p], pi[q], T[p][q]);
            }
            return c;
        }
        // 和 p、q 有關、交換 p、q 後可能改變的代價：
        // p、q 各自的 selfCost，以及 p、q 和其他每一顆 r 之間的通訊。
        // p↔q 之間的通訊不算：交換前後走的是同一條 link，不變。
        long long local(const std::vector<int>& pi, int p, int q) const {
            long long c = selfCost(p, pi[p]) + selfCost(q, pi[q]);
            for (int r = 0; r < K; ++r) {
                if (r == p || r == q) continue;
                c += pairCost(pi[p], pi[r], T[p][r]) + pairCost(pi[q], pi[r], T[q][r]);
            }
            return c;
        }
    };
    const Cost cost{topo, K, T, io, used, BIG, HUGE_PEN};

    std::vector<int> best(K);
    std::iota(best.begin(), best.end(), 0);
    long long bestCost = cost.total(best);
    int restarts = K <= 2 ? 1 : 30;
    for (int rs = 0; rs < restarts; ++rs) {
        std::vector<int> pi(K);
        std::iota(pi.begin(), pi.end(), 0);
        if (rs > 0) std::shuffle(pi.begin(), pi.end(), rng);
        bool improved = true;
        while (improved) {
            improved = false;
            for (int p = 0; p < K; ++p)
                for (int q = p + 1; q < K; ++q) {
                    long long before = cost.local(pi, p, q);
                    std::swap(pi[p], pi[q]);
                    long long after = cost.local(pi, p, q);
                    if (after < before) improved = true;
                    else std::swap(pi[p], pi[q]);
                }
        }
        long long c = cost.total(pi);
        if (c < bestCost) { bestCost = c; best = pi; }
    }
    return best;
}

// partition：在虛擬拓樸上用第一步分到 K 個 block，再用第二步 hill climbing 讓 C 變小。
//   虛擬拓樸全連接、I/O 無上限，所以這裡只有容量限制。
bool partitionIgnoringTopology(const Hypergraph& g, const Topology& virt, std::mt19937& rng, std::vector<int>& out) {
    Builder b(g, virt);
    // 第一步：依序填滿每個 block
    if (!b.build(rng)) return false;              // 容量放不下
    LocalSearch r(g, virt, b.assign);
    r.descend(rng, 10);                           // 第二步：hill climbing 讓 C 變小
    out = r.assign;
    return true;
}

}  // namespace

// 主流程：重複「partition → mapping」產生候選，找到 V = 0 的就停；
// 否則最多產生 MAX_CANDIDATES 個，回傳 V 最小的那個（可能不合法）
bool initialPartition(const Hypergraph& g, const Topology& topo, std::mt19937& rng, std::vector<int>& out, bool& legal) {
    const int MAX_CANDIDATES = 8;

    // 虛擬拓樸（見檔頭定義）：給 partition 用
    Topology virt = topo;
    for (int a = 0; a < topo.K; ++a) {
        virt.fpga[a].io = (long long)4e18;
        virt.adj[a].clear();
        for (int b = 0; b < topo.K; ++b) {
            virt.cost[a][b] = (a == b) ? 0 : 1;
            if (a != b) virt.adj[a].push_back(b);
        }
    }

    long long bestViol = -1;
    out.clear();
    for (int c = 0; c < MAX_CANDIDATES; ++c) {
        std::vector<int> assign;
        if (!partitionIgnoringTopology(g, virt, rng, assign)) break;
        std::vector<int> pi = mapParts(g, topo, assign, rng);
        std::vector<int> cand(g.n);
        for (int v = 0; v < g.n; ++v) cand[v] = pi[assign[v]];    // 節點 → FPGA
        Probe probe(g, topo, cand);                               // 只用來算 V
        if (probe.capOverflow() > 0) continue;                    // 容量不合：丟掉
        if (bestViol < 0 || probe.violation() < bestViol) { bestViol = probe.violation(); out = cand; }
        if (bestViol == 0) break;
    }
    legal = (bestViol == 0);
    return bestViol >= 0;
}
