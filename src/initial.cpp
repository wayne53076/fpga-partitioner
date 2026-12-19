// initial.cpp — 在某一層的圖上產生初始分配（pipeline 的 S2 用）
//
// 做法：分割再對應
// 1. 分割：先假設所有 FPGA 兩兩相連、成本都是 1、I/O 沒有上限（「虛擬拓樸」），
//    只在容量限制下把節點切成 K 份，並讓被切開的超邊越少越好：
//      (a) 區域成長：一顆一顆填 FPGA。每顆從一個種子開始，不斷加入和目前區域連最緊的節點，
//          直到達到依容量比例分配的目標量；填不完的剩餘節點，最後放到容量還夠的地方。
//      (b) 下降：逐一嘗試把節點搬到鄰居所在的 FPGA，只接受讓切割量變少的搬移。
// 2. 對應：依各份之間的通訊量，決定每一份放到哪顆真正的 FPGA（排列搜尋），
//    讓通訊多的兩份落在有 link、成本低的 FPGA 上。
// 1、2 重複產生候選，找到合法的就停，否則回傳違規最少的。
// 回傳的分配一定符合容量，但可能還有 link / I/O 違規 —— 交給後面帶懲罰的 FM / SA 修。

#include "initial.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <numeric>
#include <queue>
#include <utility>
#include <vector>

namespace {

// 區域成長展開鄰居時，sink 超過這個數量的超邊就跳過（高扇出訊號展開太慢，也沒什麼指引作用）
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

bool fits(const std::array<long long, 2>& used, const std::array<int, 2>& res,
          const std::array<int, 2>& cap) {
    return used[0] + res[0] <= cap[0] && used[1] + res[1] <= cap[1];
}

// 區域成長（只考慮容量，給虛擬拓樸上的分割用）
struct Builder {
    const Hypergraph& g;
    const Topology& topo;                        // 只用到 FPGA 數量與容量

    std::vector<int> assign;                     // -1 = 還沒放
    std::vector<std::array<long long, 2>> used;  // 每顆 FPGA 已用的容量

    using Item = std::pair<double, int>;
    // gain[u] = node u 和 Owner FPGA 上已放節點的連結強度（只對 Owner FPGA 有意義）
    std::vector<double> gain;
    std::vector<int> gainOwner;
    std::priority_queue<Item> heap;

    Builder(const Hypergraph& g_, const Topology& t_) : g(g_), topo(t_) {}

    void reset() {
        assign.assign(g.n, -1);
        used.assign(topo.K, {0, 0});
    }

    bool fitsIn(int v, int f) const { return fits(used[f], g.nodeRes[v], topo.fpga[f].cap); }

    void place(int v, int f) {
        used[f][0] += g.nodeRes[v][0];
        used[f][1] += g.nodeRes[v][1];
        assign[v] = f;
    }

    void bump(int u, double w, int f) {
        if (assign[u] >= 0) return;
        if (gainOwner[u] != f) { gainOwner[u] = f; gain[u] = 0; }
        gain[u] += w;
        heap.push({gain[u], u});
    }

    // 對 u 相連的所有 pin 做 fn(pin, w)（跳過高扇出邊）
    void forNeighbors(int u, int f) {
        for (int e : g.srcOf[u]) {
            const Hyperedge& he = g.edges[e];
            if ((int)he.sinks.size() > FANOUT_SKIP) continue;
            for (int t : he.sinks) bump(t, (double)he.w, f);
        }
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
            if (!fitsIn(v, f)) continue;
            unsigned r = rng();
            if (best < 0 || r > bestR) { best = f; bestR = r; }
        }
        return best;
    }

    // FPGA 是否填的夠滿
    bool withinTarget(int u, int f, const std::array<long long, 2>& target) const { 
        return used[f][0] + g.nodeRes[u][0] <= target[0] &&
            used[f][1] + g.nodeRes[u][1] <= target[1];
    }

    // 成功（所有節點都放得下容量）回傳 true
    bool build(std::mt19937& rng) {
        reset();
        const int n = g.n, K = topo.K;

        // 每顆 FPGA 的目標填充量：依容量比例分配總需求
        std::array<long long, 2> demand{0, 0}, capSum{0, 0};
        for (int v = 0; v < n; ++v) { demand[0] += g.nodeRes[v][0]; demand[1] += g.nodeRes[v][1]; }
        for (int f = 0; f < K; ++f) { capSum[0] += topo.fpga[f].cap[0]; capSum[1] += topo.fpga[f].cap[1]; }
        if (demand[0] > capSum[0] || demand[1] > capSum[1]) return false;

        // 決定 node 填入 FPGA 的優先順序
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

        // 隨機填進 FPGA （這一步不考慮拓樸）
        std::vector<int> order(K);
        std::iota(order.begin(), order.end(), 0);
        std::shuffle(order.begin(), order.end(), rng);

        for (int f : order) {
            std::array<long long, 2> target;
            for (int t = 0; t < 2; ++t) {
                long long cap = topo.fpga[f].cap[t];
                target[t] = capSum[t] == 0 ? 0
                          : std::min(cap, (demand[t] * cap + capSum[t] - 1) / capSum[t]);
            }

            heap = std::priority_queue<Item>();

            int seedFails = 0;
            while (used[f][0] < target[0] || used[f][1] < target[1]) { 
                if (heap.empty()) {
                    // 找新的種子：還沒放、而且放得進去 FPGA 的節點，優先順序高的先放
                    while (seedPtr < seeds.size() && assign[seeds[seedPtr]] >= 0) ++seedPtr;
                    int found = -1;
                    for (size_t i = seedPtr; i < seeds.size(); ++i) {
                        int u = seeds[i];
                        if (assign[u] < 0 && withinTarget(u, f, target)) { found = u; break; }
                    }
                    if (found < 0 || ++seedFails > 1000) break;
                    heap.push({0.0, found});
                    if (gainOwner[found] != f) { gainOwner[found] = f; gain[found] = 0; }
                }
                auto [gv, u] = heap.top(); heap.pop();
                if (assign[u] >= 0) continue;
                if (gainOwner[u] == f && gv < gain[u]) continue;   // 過期的項目
                if (!withinTarget(u, f, target)) continue; // FPGA 放不下
                place(u, f);
                forNeighbors(u, f);
            }
        }

        // 剩下的節點：依種子順序逐一放
        for (int u : seeds) {
            if (assign[u] >= 0) continue;
            int f = chooseLeftover(u, rng);
            if (f < 0) return false;               // 容量真的放不下
            place(u, f);
        }
        return true;
    }
};

// =============================================================================
// 局部搜尋：在一個完整的分配上，增量地計算搬移後的 TLC 與違規量變化。
//   descend()  下降：只接受讓成本變低的搬移。用在分割（虛擬拓樸）上，減少切割量。
//   violation() 評估候選：違規量 V = Σ(落在「和 source 沒有 link 的 FPGA」上的 sink 數 × w)
//                                  + Σ max(0, 腳位用量 − 上限)
// =============================================================================
struct LocalSearch {
    const Hypergraph& g;
    const Topology& topo;

    std::vector<int> assign;
    std::vector<std::array<long long, 2>> used;
    std::vector<long long> ioUsed;
    std::vector<CntList> sinkCnt;                // 每條超邊：各 FPGA 上的 sink 數

    long long tlc = 0, linkW = 0, ioOver = 0;

    std::vector<long long> ioDelta;              // 評估用暫存
    std::vector<int> touched;

    LocalSearch(const Hypergraph& g_, const Topology& t_, const std::vector<int>& a)
        : g(g_), topo(t_), assign(a) {
        const int K = topo.K;
        used.assign(K, {0, 0});
        ioUsed.assign(K, 0);
        sinkCnt.assign(g.edges.size(), {});
        ioDelta.assign(K, 0);
        for (int v = 0; v < g.n; ++v) {
            int f = assign[v];
            used[f][0] += g.nodeRes[v][0];
            used[f][1] += g.nodeRes[v][1];
            for (int e : g.sinkOf[v]) cntAdd(sinkCnt[e], f, 1);
        }
        for (int e = 0; e < (int)g.edges.size(); ++e) applyEdge(e, assign[g.edges[e].src], +1);
    }

    long long capOverflow() const {
        long long c = 0;
        for (int f = 0; f < topo.K; ++f)
            for (int t = 0; t < 2; ++t) c += std::max(0LL, used[f][t] - topo.fpga[f].cap[t]);
        return c;
    }

    long long over(int f, long long io) const { return std::max(0LL, io - topo.fpga[f].io); }
    long long violation() const { return linkW + ioOver; }

    void changeIo(int f, long long d) {
        ioOver -= over(f, ioUsed[f]);
        ioUsed[f] += d;
        ioOver += over(f, ioUsed[f]);
    }

    // 把超邊 e（source 在 srcF）目前的貢獻以 sign 加入 / 移出總量
    void applyEdge(int e, int srcF, int sign) {
        const long long w = g.edges[e].w;
        bool any = false;
        for (const auto& p : sinkCnt[e]) {
            int f = p.first;
            if (f == srcF) continue;
            any = true;
            changeIo(f, sign * w);
            if (topo.reachable(srcF, f)) tlc += sign * w * topo.cost[srcF][f];
            else linkW += sign * w * p.second;
        }
        if (any) changeIo(srcF, sign * w);
    }

    // 評估用：超邊 e 在「src 在 srcF、sink 計數做 decF−1 / incF+1 調整」下的貢獻，乘上 sign 累加
    void edgeContrib(int e, int srcF, int decF, int incF, int sign,
                     long long& dT, long long& dL) {
        const long long w = g.edges[e].w;
        bool any = false, incSeen = false;
        for (const auto& p : sinkCnt[e]) {
            int f = p.first, c = p.second;
            if (f == decF) --c;
            if (f == incF) { ++c; incSeen = true; }
            if (c <= 0 || f == srcF) continue;
            any = true;
            addIo(f, sign * w);
            if (topo.reachable(srcF, f)) dT += sign * w * topo.cost[srcF][f];
            else dL += sign * w * c;
        }
        if (incF >= 0 && !incSeen && incF != srcF) {
            any = true;
            addIo(incF, sign * w);
            if (topo.reachable(srcF, incF)) dT += sign * w * topo.cost[srcF][incF];
            else dL += sign * w;
        }
        if (any) addIo(srcF, sign * w);
    }

    void addIo(int f, long long d) {
        if (ioDelta[f] == 0) touched.push_back(f);
        ioDelta[f] += d;
    }

    // 把 v 搬到 b 的 (ΔV, ΔTLC)。不改變狀態。
    void moveDelta(int v, int b, long long& dV, long long& dT) {
        const int a = assign[v];
        long long dL = 0;
        dT = 0;
        for (int e : g.srcOf[v]) {
            edgeContrib(e, a, -1, -1, -1, dT, dL);
            edgeContrib(e, b, -1, -1, +1, dT, dL);
        }
        for (int e : g.sinkOf[v]) {
            int s = assign[g.edges[e].src];
            edgeContrib(e, s, -1, -1, -1, dT, dL);
            edgeContrib(e, s, a, b, +1, dT, dL);
        }
        long long dIo = 0;
        for (int f : touched) {
            if (ioDelta[f] != 0) dIo += over(f, ioUsed[f] + ioDelta[f]) - over(f, ioUsed[f]);
            ioDelta[f] = 0;
        }
        touched.clear();
        dV = dL + dIo;
    }

    void move(int v, int b) {
        const int a = assign[v];
        for (int e : g.srcOf[v]) applyEdge(e, a, -1);
        for (int e : g.sinkOf[v]) applyEdge(e, assign[g.edges[e].src], -1);
        for (int e : g.sinkOf[v]) { cntAdd(sinkCnt[e], a, -1); cntAdd(sinkCnt[e], b, +1); }
        used[a][0] -= g.nodeRes[v][0]; used[a][1] -= g.nodeRes[v][1];
        used[b][0] += g.nodeRes[v][0]; used[b][1] += g.nodeRes[v][1];
        assign[v] = b;
        for (int e : g.srcOf[v]) applyEdge(e, b, +1);
        for (int e : g.sinkOf[v]) applyEdge(e, assign[g.edges[e].src], +1);
    }

    bool canMove(int v, int b) const {
        return used[b][0] + g.nodeRes[v][0] <= topo.fpga[b].cap[0] &&
               used[b][1] + g.nodeRes[v][1] <= topo.fpga[b].cap[1];
    }

    // 鄰居所在的 FPGA（不含自己所在的）。在少切的目標下，只有搬到這些 FPGA 才可能變好；
    // 完全沒有對外連線的內部節點會得到空集合，直接跳過。
    static void addTarget(int f, int a, std::vector<int>& out, std::vector<std::int64_t>& mark, std::int64_t stamp) {
        if (f != a && mark[f] != stamp) { mark[f] = stamp; out.push_back(f); }
    }

    void neighborTargets(int v, std::vector<int>& out, std::vector<std::int64_t>& mark, std::int64_t& stamp) {
        out.clear();
        ++stamp;
        const int a = assign[v];
        for (int e : g.srcOf[v]) for (const auto& p : sinkCnt[e]) addTarget(p.first, a, out, mark, stamp);
        for (int e : g.sinkOf[v]) {
            addTarget(assign[g.edges[e].src], a, out, mark, stamp);
            for (const auto& p : sinkCnt[e]) addTarget(p.first, a, out, mark, stamp);
        }
    }

    // 下降：只接受 ΔV <= 0 且 ΔTLC < 0 的搬移，逐輪掃過所有節點，直到沒有改進。
    // 用在分割的虛擬拓樸上（全連接、成本 1）時，就是在最小化「切開的 FPGA 數 × w」。
    void descend(std::mt19937& rng, int maxPasses) {
        std::vector<int> order(g.n), cand;
        std::iota(order.begin(), order.end(), 0);
        std::vector<std::int64_t> mark(topo.K, -1);
        std::int64_t stamp = 0;
        for (int pass = 0; pass < maxPasses; ++pass) {
            std::shuffle(order.begin(), order.end(), rng);
            long long gained = 0;
            for (int v : order) {
                neighborTargets(v, cand, mark, stamp);    // 只看鄰居所在的 FPGA；內部節點會得到空集合
                int bestB = -1;
                long long bestDT = 0, bestDV = 0;
                for (int b : cand) {
                    if (!canMove(v, b)) continue;
                    long long dV, dT;
                    moveDelta(v, b, dV, dT);
                    if (dV > 0) continue;
                    if (dV < bestDV || (dV == bestDV && dT < bestDT)) { bestB = b; bestDT = dT; bestDV = dV; }
                }
                if (bestB >= 0 && (bestDV < 0 || bestDT < 0)) { move(v, bestB); gained -= bestDT; }
            }
            if (gained * 1000 <= tlc) break;      // 改進不到 0.1% 就停
        }
    }
};

// 把「part → FPGA」做成一個排列，讓通訊多的 part 放在有 link、成本低的 FPGA 對上。
//   T[p][q] = Σ w，超邊 source 在 part p、且有 sink 在 part q（q ≠ p，每條邊每個 q 算一次）
//   這個排列的代價 = 缺 link 的 T 總和 × 大權重 + 容量 / I/O 超出 × 大權重 + Σ T × cost
// 用成對交換的局部搜尋，多次隨機重啟取最好的
std::vector<int> mapParts(const Hypergraph& g, const Topology& topo,
                          const std::vector<int>& part, std::mt19937& rng) {
    const int K = topo.K;
    std::vector<std::vector<long long>> T(K, std::vector<long long>(K, 0));
    std::vector<long long> io(K, 0);
    std::vector<std::array<long long, 2>> use(K, {0, 0});
    for (int v = 0; v < g.n; ++v) { use[part[v]][0] += g.nodeRes[v][0]; use[part[v]][1] += g.nodeRes[v][1]; }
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
            T[p][q] += he.w; io[q] += he.w; any = true;
        }
        if (any) io[p] += he.w;
    }

    const long long BIG = 1000000;
    const long long HUGE_PEN = 1000000000000LL;   // 容量是硬限制：比任何 link 違規都重
    struct Cost {
        const Topology& topo;
        int K;
        const std::vector<std::vector<long long>>& T;
        const std::vector<long long>& io;
        const std::vector<std::array<long long, 2>>& use;
        long long BIG, HUGE_PEN;

        // part p 放在 FPGA f 本身的代價（容量、I/O）
        long long selfCost(int p, int f) const {
            long long c = 0;
            for (int t = 0; t < 2; ++t) c += std::max(0LL, use[p][t] - topo.fpga[f].cap[t]) * HUGE_PEN;
            c += std::max(0LL, io[p] - topo.fpga[f].io) * BIG;
            return c;
        }
        long long pairCost(int f, int h, long long w) const {   // 流量 w 從 FPGA f 到 h
            if (w == 0 || f == h) return 0;
            return topo.reachable(f, h) ? w * topo.cost[f][h] : w * BIG;
        }
        // pi[p] = FPGA
        long long total(const std::vector<int>& pi) const {
            long long c = 0;
            for (int p = 0; p < K; ++p) {
                c += selfCost(p, pi[p]);
                for (int q = 0; q < K; ++q) c += pairCost(pi[p], pi[q], T[p][q]);
            }
            return c;
        }
        // 和 p 或 q 有關的代價（交換前後只有這些會變）
        long long local(const std::vector<int>& pi, int p, int q) const {
            long long c = selfCost(p, pi[p]) + selfCost(q, pi[q]);
            for (int r = 0; r < K; ++r) {
                c += pairCost(pi[p], pi[r], T[p][r]) + pairCost(pi[r], pi[p], T[r][p]);
                if (r != p) c += pairCost(pi[q], pi[r], T[q][r]) + pairCost(pi[r], pi[q], T[r][q]);
            }
            c -= pairCost(pi[p], pi[q], T[p][q]) + pairCost(pi[q], pi[p], T[q][p]);   // 上面重複算了 p<->q
            return c;
        }
    };
    const Cost cost{topo, K, T, io, use, BIG, HUGE_PEN};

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

// 分割（給虛擬拓樸用：只求少切）
//   在虛擬拓樸上用區域成長切成 K 份，再用下降減少被切開的超邊。
//   虛擬拓樸全連接、I/O 無上限，所以這裡只有容量限制。
bool partitionIgnoringTopology(const Hypergraph& g, const Topology& virt, std::mt19937& rng, std::vector<int>& out) {
    Builder b(g, virt);
    if (!b.build(rng)) return false;              // 容量放不下
    LocalSearch r(g, virt, b.assign);
    r.descend(rng, 10);                           // 下降：減少切割量
    out = r.assign;
    return true;
}

}  // namespace

// 主流程：重複「分割 → 對應」產生候選，找到合法的就停；
// 否則最多產生 MAX_CANDIDATES 個，回傳違規最少的那個（可能不合法）
bool initialPartition(const Hypergraph& g, const Topology& topo, std::mt19937& rng, std::vector<int>& out, bool& legal) {
    const int MAX_CANDIDATES = 8;

    // 虛擬拓樸：全連接、成本 1、I/O 無上限 —— 用來做「不管拓樸、只求少切」的分割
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
        std::vector<int> a;
        if (!partitionIgnoringTopology(g, virt, rng, a)) break;
        std::vector<int> pi = mapParts(g, topo, a, rng);
        std::vector<int> cand(g.n);
        for (int v = 0; v < g.n; ++v) cand[v] = pi[a[v]];         // 節點 → 份 → FPGA
        LocalSearch probe(g, topo, cand);                         // 只用來算違規量
        if (probe.capOverflow() > 0) continue;                    // 容量不合：丟掉
        if (bestViol < 0 || probe.violation() < bestViol) { bestViol = probe.violation(); out = cand; }
        if (bestViol == 0) break;
    }
    legal = (bestViol == 0);
    return bestViol >= 0;
}
