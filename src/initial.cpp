// initial.cpp — 備案：多層分割＋對應＋修復 產生合法初始解
//
// 單純「一個一個放、放了不回頭」的貪婪法，在 mesh / ring 這類稀疏拓樸上幾乎一定卡死
// （link 限制），在全連接拓樸上也常在後段爆 I/O。所以分成兩個階段：
//
// 階段 A：建構（兩種方式輪流使用）
//   A1. 分割再對應：先在「虛擬全連接拓樸」上做區域成長 + 下降，得到切得少的 K 份；
//       再把 K 份對應到真正的 FPGA（排列搜尋），讓通訊多的兩份落在有 link 的 FPGA 上。
//   A2. 直接在真拓樸上做區域成長（下面說明），當作備案。
//
// 區域成長（region growing）
//   依拓樸的 BFS 順序一顆一顆填 FPGA。每顆 FPGA 從「和已填好的相鄰 FPGA 連最緊」的節點開始，
//   不斷加入和這個區域連最緊的節點，直到達到按容量比例分配的目標量。
//   這樣相連的節點會落在同一顆或相鄰的 FPGA，自然滿足大部分 link 限制、切得少也省 I/O。
//   放置時用「部分解」檢查（只看已放好的節點）：
//     - source 還沒放的超邊暫不計；source 已放時 R(e) = 已放 sink 所在、不是 src 所在的 FPGA。
//     - 這些量只增不減，所以部分解合法是最後合法的必要條件。
//   區域長不下去的剩餘節點，最後再逐一放到合法（或至少容量允許）的地方。
//
// 階段 B：修復（repair）
//   建構完可能還有少量 link / I/O 違規。用 min-conflicts 局部搜尋：
//   隨機挑一個違規（缺 link 的超邊，或爆 I/O 的 FPGA），從相關節點中找一個
//   「違規量下降最多（平手看 TLC）」的搬移或交換，重複到違規歸零或時間用完。
//
// 兩個階段都用「每條超邊在各 FPGA 上的 sink 數量」這種摘要，不需要掃描超邊所有 pin。

#include "initial.h"
#include "multilevel.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <numeric>
#include <queue>
#include <utility>
#include <vector>
#ifdef INIT_DEBUG
#include <cstdio>
#endif

namespace {

// 展開鄰居時，sink 超過這個數量的超邊就跳過（高扇出訊號展開太慢，也沒什麼指引作用）
constexpr int FANOUT_SKIP = 200;
// K 不超過這個值時，直接試全部 FPGA；否則只試相關的候選
constexpr int FULL_SCAN_K = 128;
// 多層分割打包時，一個包裹最多佔平均 FPGA 容量的比例
constexpr double ML_CAP_RATIO = 0.2;

using Clock = std::chrono::steady_clock;

// 稀疏計數表：(fpga, count)，只存 count > 0 的
using CntList = std::vector<std::pair<int, int>>;

int cntOf(const CntList& lst, int f) {
    for (const auto& p : lst) if (p.first == f) return p.second;
    return 0;
}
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

// =============================================================================
// 階段 A：建構（部分解）
// =============================================================================
struct Builder {
    const Hypergraph& g;
    const Topology& topo;

    std::vector<int> assign;                     // -1 = 還沒放
    std::vector<std::array<long long, 2>> used;
    std::vector<long long> ioUsed;
    std::vector<CntList> sinkCnt;                // 已放好的 sink 在各 FPGA 的數量
    std::vector<std::vector<int>> members;       // 每顆 FPGA 放了哪些節點

    std::vector<long long> ioDelta;              // 評估用暫存
    std::vector<int> touched;
    std::vector<std::int64_t> mark;
    std::int64_t stamp = 0;

    // 虛擬拓樸（全連接、I/O 無上限）時，合法性只剩容量，可以跳過昂貴的 link / I/O 檢查
    bool capOnly = false;

    Builder(const Hypergraph& g_, const Topology& t_) : g(g_), topo(t_) {
        capOnly = true;
        for (int f = 0; f < topo.K && capOnly; ++f) {
            if ((int)topo.adj[f].size() < topo.K - 1) capOnly = false;
            if (topo.fpga[f].io < (long long)1e18) capOnly = false;
        }
    }

    void reset() {
        assign.assign(g.n, -1);
        used.assign(topo.K, {0, 0});
        ioUsed.assign(topo.K, 0);
        sinkCnt.assign(g.edges.size(), {});
        members.assign(topo.K, {});
        ioDelta.assign(topo.K, 0);
        touched.clear();
        mark.assign(topo.K, -1);
        stamp = 0;
    }

    void addIo(int f, long long w) {
        if (ioDelta[f] == 0) touched.push_back(f);
        ioDelta[f] += w;
    }
    void clearIo() {
        for (int f : touched) ioDelta[f] = 0;
        touched.clear();
    }

    // 走過 v 相連的超邊：檢查 link、累加腳位增量（ioDelta）、成本增量、親近度。
    // link 不合法回傳 false。
    bool evalEdges(int v, int f, long long& dCost, long long& affinity) {
        dCost = 0;
        affinity = 0;
        // v 是 source：放之後 R(e) = 已有 sink 的 FPGA − {f}
        for (int e : g.srcOf[v]) {
            const long long w = g.edges[e].w;
            bool anyRecv = false;
            for (const auto& p : sinkCnt[e]) {
                int h = p.first;
                if (h == f) { affinity += w; continue; }
                if (!topo.reachable(f, h)) return false;
                dCost += w * topo.cost[f][h];
                addIo(h, w);
                anyRecv = true;
            }
            if (anyRecv) addIo(f, w);
        }
        // v 是 sink：只有 source 已放、且 f 是這條邊的「新」FPGA 時才有變化
        for (int e : g.sinkOf[v]) {
            const long long w = g.edges[e].w;
            int s = assign[g.edges[e].src];
            const CntList& lst = sinkCnt[e];
            if (s < 0) { if (cntOf(lst, f) > 0) affinity += w; continue; }
            if (s == f || cntOf(lst, f) > 0) { affinity += w; continue; }
            if (!topo.reachable(s, f)) return false;
            dCost += w * topo.cost[s][f];
            addIo(f, w);
            bool recvEmpty = lst.empty() || (lst.size() == 1 && lst[0].first == s);
            if (recvEmpty) addIo(s, w);           // 這條邊從「沒切開」變成「切開」
        }
        return true;
    }

    // 容量 + link + I/O 全部合法才回傳 true
    bool legal(int v, int f, long long& dCost, long long& affinity) {
        if (!fits(used[f], g.nodeRes[v], topo.fpga[f].cap)) return false;
        if (capOnly) { dCost = 0; affinity = 0; return true; }
        bool ok = evalEdges(v, f, dCost, affinity);
        if (ok)
            for (int h : touched)
                if (ioUsed[h] + ioDelta[h] > topo.fpga[h].io) { ok = false; break; }
        clearIo();
        return ok;
    }

    // 放置（不檢查合法性；違規的部分留給階段 B 修）
    void place(int v, int f) {
        // evalEdges 遇到 link 違規會提早回傳，腳位會算不完整；
        // 這裡改用不會提早回傳的版本來更新腳位。
        if (!capOnly) {
            accumulateIoNoCheck(v, f);
            for (int h : touched) ioUsed[h] += ioDelta[h];
            clearIo();
        }
        used[f][0] += g.nodeRes[v][0];
        used[f][1] += g.nodeRes[v][1];
        assign[v] = f;
        members[f].push_back(v);
        for (int e : g.sinkOf[v]) cntAdd(sinkCnt[e], f, 1);
    }

    void accumulateIoNoCheck(int v, int f) {
        for (int e : g.srcOf[v]) {
            const long long w = g.edges[e].w;
            bool anyRecv = false;
            for (const auto& p : sinkCnt[e])
                if (p.first != f) { addIo(p.first, w); anyRecv = true; }
            if (anyRecv) addIo(f, w);
        }
        for (int e : g.sinkOf[v]) {
            const long long w = g.edges[e].w;
            int s = assign[g.edges[e].src];
            const CntList& lst = sinkCnt[e];
            if (s < 0 || s == f || cntOf(lst, f) > 0) continue;
            addIo(f, w);
            bool recvEmpty = lst.empty() || (lst.size() == 1 && lst[0].first == s);
            if (recvEmpty) addIo(s, w);
        }
    }

    // ---- 拓樸的 BFS 順序（從度數最小的 FPGA 開始，通常是角落 / 邊緣）----
    std::vector<int> fpgaOrder(std::mt19937& rng) {
        const int K = topo.K;
        std::vector<int> start(K);
        std::iota(start.begin(), start.end(), 0);
        std::shuffle(start.begin(), start.end(), rng);
        std::stable_sort(start.begin(), start.end(), [&](int a, int b) {
            return topo.adj[a].size() < topo.adj[b].size();
        });
        std::vector<int> order;
        std::vector<char> seen(K, 0);
        for (int s : start) {
            if (seen[s]) continue;
            std::queue<int> q;
            q.push(s); seen[s] = 1;
            while (!q.empty()) {
                int f = q.front(); q.pop();
                order.push_back(f);
                std::vector<int> nb = topo.adj[f];
                std::shuffle(nb.begin(), nb.end(), rng);
                for (int h : nb) if (!seen[h]) { seen[h] = 1; q.push(h); }
            }
        }
        return order;
    }

    // 對 u 相連的所有 pin 做 fn(pin, w)（跳過高扇出邊）
    template <class Fn>
    void forNeighbors(int u, Fn fn) {
        for (int e : g.srcOf[u]) {
            const Hyperedge& he = g.edges[e];
            if ((int)he.sinks.size() > FANOUT_SKIP) continue;
            for (int t : he.sinks) fn(t, he.w);
        }
        for (int e : g.sinkOf[u]) {
            const Hyperedge& he = g.edges[e];
            fn(he.src, he.w);
            if ((int)he.sinks.size() > FANOUT_SKIP) continue;
            for (int t : he.sinks) if (t != u) fn(t, he.w);
        }
    }

    // ---- 為剩下的節點挑 FPGA：合法中成本最低；都不合法就挑容量放得下、親近度最高的 ----
    int chooseLeftover(int v, std::mt19937& rng) {
        int best = -1, fallback = -1;
        long long bestCost = 0, bestAff = -1, fbAff = -1;
        unsigned bestR = 0, fbR = 0;
        for (int f = 0; f < topo.K; ++f) {
            if (!fits(used[f], g.nodeRes[v], topo.fpga[f].cap)) continue;
            long long dc, af;
            unsigned r = rng();
            if (legal(v, f, dc, af)) {
                if (best < 0 || dc < bestCost || (dc == bestCost && (af > bestAff || (af == bestAff && r > bestR)))) {
                    best = f; bestCost = dc; bestAff = af; bestR = r;
                }
            } else {
                // 親近度：f 上有多少和 v 相連的東西
                long long aff = 0;
                for (int e : g.srcOf[v]) aff += (long long)g.edges[e].w * cntOf(sinkCnt[e], f);
                for (int e : g.sinkOf[v]) {
                    if (assign[g.edges[e].src] == f) aff += g.edges[e].w;
                    aff += (long long)g.edges[e].w * cntOf(sinkCnt[e], f);
                }
                if (fallback < 0 || aff > fbAff || (aff == fbAff && r > fbR)) {
                    fallback = f; fbAff = aff; fbR = r;
                }
            }
        }
        return best >= 0 ? best : fallback;
    }

    // ---- 主建構：成功（所有節點都放得下容量）回傳 true；違規可能還在 ----
    bool build(std::mt19937& rng) {
        reset();
        const int n = g.n, K = topo.K;

        // 每顆 FPGA 的目標填充量：依容量比例分配總需求
        std::array<long long, 2> demand{0, 0}, capSum{0, 0};
        for (int v = 0; v < n; ++v) { demand[0] += g.nodeRes[v][0]; demand[1] += g.nodeRes[v][1]; }
        for (int f = 0; f < K; ++f) { capSum[0] += topo.fpga[f].cap[0]; capSum[1] += topo.fpga[f].cap[1]; }
        if (demand[0] > capSum[0] || demand[1] > capSum[1]) return false;

        // 種子候選：度數（和大小）由大到小，加一點隨機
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

        std::vector<double> gain(n, 0.0);
        std::vector<int> gainOwner(n, -1);
        std::vector<char> done(K, 0);

        for (int f : fpgaOrder(rng)) {
            std::array<long long, 2> target;
            for (int t = 0; t < 2; ++t) {
                long long cap = topo.fpga[f].cap[t];
                target[t] = capSum[t] == 0 ? 0
                          : std::min(cap, (demand[t] * cap + capSum[t] - 1) / capSum[t]);
            }

            using Item = std::pair<double, int>;
            std::priority_queue<Item> heap;
            auto bump = [&](int u, double w) {
                if (assign[u] >= 0) return;
                if (gainOwner[u] != f) { gainOwner[u] = f; gain[u] = 0; }
                gain[u] += w;
                heap.push({gain[u], u});
            };

            // 和已填好的相鄰 FPGA 連在一起的節點，先給一點吸引力（讓區域沿著拓樸接續）。
            // 全連接拓樸（例如虛擬拓樸）上每顆都相鄰，這一步沒有意義又很慢，跳過。
            const bool complete = (int)topo.adj[f].size() >= K - 1;
            if (!complete) for (int h : topo.adj[f]) {
                if (!done[h]) continue;
                for (int x : members[h]) forNeighbors(x, [&](int u, int w) { bump(u, 0.5 * w); });
            }

            auto needMore = [&]() {
                return used[f][0] < target[0] || used[f][1] < target[1];
            };
            auto withinTarget = [&](int u) {
                return used[f][0] + g.nodeRes[u][0] <= target[0] &&
                       used[f][1] + g.nodeRes[u][1] <= target[1];
            };

            int seedFails = 0;
            while (needMore()) {
                if (heap.empty()) {
                    // 找新的種子：還沒放、型別還需要、而且放進 f 合法的高度數節點
                    while (seedPtr < seeds.size() && assign[seeds[seedPtr]] >= 0) ++seedPtr;
                    int found = -1, tried = 0;
                    for (size_t i = seedPtr; i < seeds.size() && tried < 200; ++i) {
                        int u = seeds[i];
                        if (assign[u] >= 0 || !withinTarget(u)) continue;
                        ++tried;
                        long long dc, af;
                        if (legal(u, f, dc, af)) { found = u; break; }
                    }
                    if (found < 0 || ++seedFails > 1000) break;
                    heap.push({0.0, found});
                    if (gainOwner[found] != f) { gainOwner[found] = f; gain[found] = 0; }
                }
                auto [gv, u] = heap.top(); heap.pop();
                if (assign[u] >= 0) continue;
                if (gainOwner[u] == f && gv < gain[u]) continue;   // 過期的項目
                if (!withinTarget(u)) continue;
                long long dc, af;
                if (!legal(u, f, dc, af)) continue;
                place(u, f);
                forNeighbors(u, [&](int x, int w) { bump(x, (double)w); });
            }
            done[f] = 1;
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
// 階段 B：修復（完整解，min-conflicts 局部搜尋）
//   違規量 V = Σ(落在「和 source 沒有 link 的 FPGA」上的 sink 數 × w) + Σ max(0, 腳位用量 − 上限)
//   （缺 link 以 sink 數計而不是以 FPGA 數計：大超邊的 sink 一個一個搬走時，違規量才會逐步下降）
// =============================================================================
struct Repair {
    const Hypergraph& g;
    const Topology& topo;

    std::vector<int> assign;
    std::vector<std::array<long long, 2>> used;
    std::vector<long long> ioUsed;
    std::vector<CntList> sinkCnt;                // 每條超邊：各 FPGA 上的 sink 數
    std::vector<std::vector<int>> members;       // 每顆 FPGA 的節點
    std::vector<int> posInFpga;

    long long tlc = 0, linkW = 0, ioOver = 0;
    std::vector<int> bad;                        // bad[e] = 超邊 e 有幾顆 R(e) FPGA 缺 link
    std::vector<int> badEdges, badPos;           // bad[e] > 0 的超邊集合

    std::vector<long long> ioDelta;
    std::vector<int> touched;
    std::vector<int> lastMoved;                  // tabu：節點上次被搬的迭代
    long long iter = 0;

    Repair(const Hypergraph& g_, const Topology& t_, const std::vector<int>& a)
        : g(g_), topo(t_), assign(a) {
        const int K = topo.K;
        used.assign(K, {0, 0});
        ioUsed.assign(K, 0);
        sinkCnt.assign(g.edges.size(), {});
        members.assign(K, {});
        posInFpga.assign(g.n, -1);
        bad.assign(g.edges.size(), 0);
        badPos.assign(g.edges.size(), -1);
        ioDelta.assign(K, 0);
        lastMoved.assign(g.n, -1000000);
        for (int v = 0; v < g.n; ++v) {
            int f = assign[v];
            used[f][0] += g.nodeRes[v][0];
            used[f][1] += g.nodeRes[v][1];
            posInFpga[v] = (int)members[f].size();
            members[f].push_back(v);
            for (int e : g.sinkOf[v]) cntAdd(sinkCnt[e], f, 1);
        }
        for (int e = 0; e < (int)g.edges.size(); ++e) applyEdge(e, assign[g.edges[e].src], +1);
    }

    // 容量超出量（修復只會搬到有空間的地方，所以起點必須已經符合容量）
    long long capOverflow() const {
        long long c = 0;
        for (int f = 0; f < topo.K; ++f)
            for (int t = 0; t < 2; ++t) c += std::max(0LL, used[f][t] - topo.fpga[f].cap[t]);
        return c;
    }

    long long over(int f, long long io) const { return std::max(0LL, io - topo.fpga[f].io); }
    long long violation() const { return linkW + ioOver; }

    void setBad(int e, int b) {
        bad[e] = b;
        if (b > 0 && badPos[e] < 0) { badPos[e] = (int)badEdges.size(); badEdges.push_back(e); }
        else if (b == 0 && badPos[e] >= 0) {
            int last = badEdges.back();
            badEdges[badPos[e]] = last; badPos[last] = badPos[e];
            badEdges.pop_back(); badPos[e] = -1;
        }
    }

    void changeIo(int f, long long d) {
        ioOver -= over(f, ioUsed[f]);
        ioUsed[f] += d;
        ioOver += over(f, ioUsed[f]);
    }

    // 把超邊 e（source 在 srcF）目前的貢獻以 sign 加入 / 移出總量
    void applyEdge(int e, int srcF, int sign) {
        const long long w = g.edges[e].w;
        int b = 0;
        bool any = false;
        for (const auto& p : sinkCnt[e]) {
            int f = p.first;
            if (f == srcF) continue;
            any = true;
            changeIo(f, sign * w);
            if (topo.reachable(srcF, f)) tlc += sign * w * topo.cost[srcF][f];
            else { linkW += sign * w * p.second; ++b; }   // 以 sink 數計，修復時才有梯度
        }
        if (any) changeIo(srcF, sign * w);
        setBad(e, sign > 0 ? b : 0);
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
        if (ioDelta[f] == 0) {   // 剛好抵銷：仍留在 touched 裡，結算時無影響
        }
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
        // members
        int p = posInFpga[v], last = members[a].back();
        members[a][p] = last; posInFpga[last] = p; members[a].pop_back();
        posInFpga[v] = (int)members[b].size(); members[b].push_back(v);
        assign[v] = b;

        for (int e : g.srcOf[v]) applyEdge(e, b, +1);
        for (int e : g.sinkOf[v]) applyEdge(e, assign[g.edges[e].src], +1);
        lastMoved[v] = (int)iter;
    }

    bool canMove(int v, int b) const {
        auto u = used[b];
        return u[0] + g.nodeRes[v][0] <= topo.fpga[b].cap[0] &&
               u[1] + g.nodeRes[v][1] <= topo.fpga[b].cap[1];
    }

    // 交換 u、v 的容量是否可行
    bool canSwap(int u, int v) const {
        int a = assign[u], b = assign[v];
        for (int t = 0; t < 2; ++t) {
            if (used[a][t] - g.nodeRes[u][t] + g.nodeRes[v][t] > topo.fpga[a].cap[t]) return false;
            if (used[b][t] - g.nodeRes[v][t] + g.nodeRes[u][t] > topo.fpga[b].cap[t]) return false;
        }
        return true;
    }

    // 挑一個需要處理的節點（和違規有關）
    int pickNode(std::mt19937& rng) {
        bool useLink = !badEdges.empty() && (ioOver == 0 || (rng() & 1));
        if (useLink) {
            int e = badEdges[rng() % badEdges.size()];
            const Hyperedge& he = g.edges[e];
            int s = assign[he.src];
            // source 或某個落在缺 link FPGA 上的 sink
            if (rng() % 3 == 0) return he.src;
            int tries = 0;
            while (tries++ < 20) {
                int t = he.sinks[rng() % he.sinks.size()];
                if (assign[t] != s && !topo.reachable(s, assign[t])) return t;
            }
            return he.src;
        }
        // 爆 I/O 的 FPGA 裡挑一個有對外連線的節點
        std::vector<int> overF;
        for (int f = 0; f < topo.K; ++f) if (ioUsed[f] > topo.fpga[f].io) overF.push_back(f);
        if (overF.empty()) return -1;
        int f = overF[rng() % overF.size()];
        if (members[f].empty()) return -1;
        for (int tries = 0; tries < 20; ++tries) {
            int v = members[f][rng() % members[f].size()];
            bool external = false;
            for (int e : g.srcOf[v]) if (!sinkCnt[e].empty() && (sinkCnt[e].size() > 1 || sinkCnt[e][0].first != f)) { external = true; break; }
            if (!external)
                for (int e : g.sinkOf[v]) if (assign[g.edges[e].src] != f) { external = true; break; }
            if (external) return v;
        }
        return members[f][rng() % members[f].size()];
    }

    // 候選目的地：K 小就全部；K 大就鄰居所在 FPGA 與其 link 鄰居
    void targets(int v, std::vector<int>& out, std::vector<std::int64_t>& mark, std::int64_t& stamp) {
        out.clear();
        if (topo.K <= FULL_SCAN_K) {
            for (int f = 0; f < topo.K; ++f) if (f != assign[v]) out.push_back(f);
            return;
        }
        ++stamp;
        auto add = [&](int f) { if (f != assign[v] && mark[f] != stamp) { mark[f] = stamp; out.push_back(f); } };
        auto addWithAdj = [&](int f) { add(f); for (int h : topo.adj[f]) add(h); };
        for (int e : g.srcOf[v]) for (const auto& p : sinkCnt[e]) addWithAdj(p.first);
        for (int e : g.sinkOf[v]) addWithAdj(assign[g.edges[e].src]);
        addWithAdj(assign[v]);
    }

    // 鄰居所在的 FPGA（不含自己所在的）。在少切的目標下，只有搬到這些 FPGA 才可能變好；
    // 完全沒有對外連線的內部節點會得到空集合，直接跳過。
    void neighborTargets(int v, std::vector<int>& out, std::vector<std::int64_t>& mark, std::int64_t& stamp) {
        out.clear();
        ++stamp;
        const int a = assign[v];
        auto add = [&](int f) { if (f != a && mark[f] != stamp) { mark[f] = stamp; out.push_back(f); } };
        for (int e : g.srcOf[v]) for (const auto& p : sinkCnt[e]) add(p.first);
        for (int e : g.sinkOf[v]) {
            add(assign[g.edges[e].src]);
            for (const auto& p : sinkCnt[e]) add(p.first);
        }
    }

    // 下降：只接受 ΔV <= 0 且 ΔTLC < 0 的搬移，逐輪掃過所有節點，直到沒有改進。
    // 用在階段 A 的虛擬拓樸上（全連接、成本 1）時，就是在最小化「切開的 FPGA 數 × w」。
    void descend(std::mt19937& rng, Clock::time_point deadline, int maxPasses) {
        std::vector<int> order(g.n), cand;
        std::iota(order.begin(), order.end(), 0);
        std::vector<std::int64_t> mark(topo.K, -1);
        std::int64_t stamp = 0;
        for (int pass = 0; pass < maxPasses; ++pass) {
            std::shuffle(order.begin(), order.end(), rng);
            long long gained = 0;
            int cnt = 0;
            for (int v : order) {
                if ((++cnt & 1023) == 0 && Clock::now() > deadline) return;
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

    // 主迴圈：違規歸零回傳 true
    bool run(std::mt19937& rng, Clock::time_point deadline) {
        std::vector<int> cand;
        std::vector<std::int64_t> mark(topo.K, -1);
        std::int64_t stamp = 0;
        const int TABU = 7;

        long long bestV = violation(), lastImprove = 0;
        const long long stallLimit = std::max<long long>(200000, 100LL * g.n);
        for (iter = 0; violation() > 0; ++iter) {
            if ((iter & 255) == 0 && Clock::now() > deadline) return false;
            if (violation() < bestV) { bestV = violation(); lastImprove = iter; }
            else if (iter - lastImprove > stallLimit) return false;   // 卡住了：放棄這個起點

            // 取幾個和違規有關的節點，找最好的搬移
            int bestV = -1, bestB = -1, bestU = -1;
            long long bestDV = 0, bestDT = 0;
            bool have = false;
            for (int k = 0; k < 4; ++k) {
                int v = pickNode(rng);
                if (v < 0) continue;
                bool tabu = iter - lastMoved[v] < TABU;
                targets(v, cand, mark, stamp);
                for (int b : cand) {
                    long long dV, dT;
                    if (canMove(v, b)) {
                        moveDelta(v, b, dV, dT);
                        if (tabu && dV >= 0) continue;
                        if (!have || dV < bestDV || (dV == bestDV && dT < bestDT)) {
                            have = true; bestV = v; bestB = b; bestU = -1; bestDV = dV; bestDT = dT;
                        }
                    } else if (!members[b].empty()) {
                        // b 滿了：和 b 裡的隨機節點交換（先試幾個）
                        for (int s = 0; s < 3; ++s) {
                            int u = members[b][rng() % members[b].size()];
                            if (!canSwap(v, u)) continue;
                            int a = assign[v];
                            long long dV1, dT1, dV2, dT2;
                            moveDelta(v, b, dV1, dT1);
                            move(v, b);
                            moveDelta(u, a, dV2, dT2);
                            move(v, a);                     // 還原
                            dV = dV1 + dV2; dT = dT1 + dT2;
                            if (tabu && dV >= 0) continue;
                            if (!have || dV < bestDV || (dV == bestDV && dT < bestDT)) {
                                have = true; bestV = v; bestB = b; bestU = u; bestDV = dV; bestDT = dT;
                            }
                        }
                    }
                }
            }
            if (!have) continue;

            // 接受規則：改善一定接受；持平大多接受；變差偶爾接受（跳出局部最小）
            bool accept = bestDV < 0 || (bestDV == 0 && (rng() % 4 != 0)) || (rng() % 50 == 0);
            if (!accept) continue;
            int a = assign[bestV];
            move(bestV, bestB);
            if (bestU >= 0) move(bestU, a);
        }
        return true;
    }
};

// =============================================================================
// 把「part → FPGA」做成一個排列，讓通訊多的 part 放在有 link、成本低的 FPGA 對上。
//   T[p][q] = Σ w，超邊 source 在 part p、且有 sink 在 part q（q ≠ p，每條邊每個 q 算一次）
//   這個排列的代價 = 缺 link 的 T 總和 × 大權重 + 容量 / I/O 超出 × 大權重 + Σ T × cost
// 用成對交換的局部搜尋，多次隨機重啟取最好的。
// =============================================================================
std::vector<int> mapParts(const Hypergraph& g, const Topology& topo,
                          const std::vector<int>& part, std::mt19937& rng,
                          Clock::time_point deadline) {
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
    // part p 放在 FPGA f 本身的代價（容量、I/O）
    auto selfCost = [&](int p, int f) -> long long {
        long long c = 0;
        for (int t = 0; t < 2; ++t) c += std::max(0LL, use[p][t] - topo.fpga[f].cap[t]) * HUGE_PEN;
        c += std::max(0LL, io[p] - topo.fpga[f].io) * BIG;
        return c;
    };
    auto pairCost = [&](int f, int h, long long w) -> long long {   // 流量 w 從 FPGA f 到 h
        if (w == 0 || f == h) return 0;
        return topo.reachable(f, h) ? w * topo.cost[f][h] : w * BIG;
    };
    // pi[p] = FPGA
    auto total = [&](const std::vector<int>& pi) {
        long long c = 0;
        for (int p = 0; p < K; ++p) {
            c += selfCost(p, pi[p]);
            for (int q = 0; q < K; ++q) c += pairCost(pi[p], pi[q], T[p][q]);
        }
        return c;
    };
    // 和 p 或 q 有關的代價（交換前後只有這些會變）
    auto local = [&](const std::vector<int>& pi, int p, int q) {
        long long c = selfCost(p, pi[p]) + selfCost(q, pi[q]);
        for (int r = 0; r < K; ++r) {
            c += pairCost(pi[p], pi[r], T[p][r]) + pairCost(pi[r], pi[p], T[r][p]);
            if (r != p) c += pairCost(pi[q], pi[r], T[q][r]) + pairCost(pi[r], pi[q], T[r][q]);
        }
        c -= pairCost(pi[p], pi[q], T[p][q]) + pairCost(pi[q], pi[p], T[q][p]);   // 上面重複算了 p<->q
        return c;
    };

    std::vector<int> best(K);
    std::iota(best.begin(), best.end(), 0);
    long long bestCost = total(best);
    int restarts = K <= 2 ? 1 : 30;
    for (int rs = 0; rs < restarts && Clock::now() < deadline; ++rs) {
        std::vector<int> pi(K);
        std::iota(pi.begin(), pi.end(), 0);
        if (rs > 0) std::shuffle(pi.begin(), pi.end(), rng);
        bool improved = true;
        while (improved && Clock::now() < deadline) {
            improved = false;
            for (int p = 0; p < K; ++p)
                for (int q = p + 1; q < K; ++q) {
                    long long before = local(pi, p, q);
                    std::swap(pi[p], pi[q]);
                    long long after = local(pi, p, q);
                    if (after < before) improved = true;
                    else std::swap(pi[p], pi[q]);
                }
        }
        long long c = total(pi);
        if (c < bestCost) { bestCost = c; best = pi; }
    }
    return best;
}

// =============================================================================
// 多層分割（給虛擬拓樸用：只求少切）
//   打包 → 最粗層多試幾次區域成長 + 下降，取最好 → 逐層拆包 + 下降
// =============================================================================
bool multilevelPartition(const Hypergraph& g, const Topology& virt, std::mt19937& rng,
                         Clock::time_point deadline, std::vector<int>& out) {
#ifdef INIT_DEBUG
    auto T0 = Clock::now();
    auto el = [&]() { return std::chrono::duration<double>(Clock::now() - T0).count(); };
#endif
    std::vector<Level> levels = coarsen(g, virt, /*capRatio=*/ML_CAP_RATIO,
                                        /*targetNodes=*/std::max(30 * virt.K, 200), rng);
    int lv = (int)levels.size() - 1;
#ifdef INIT_DEBUG
    std::fprintf(stderr, "[ml] coarsen %.2fs levels=%zu coarsest n=%d\n", el(), levels.size(), levels.back().g.n);
#endif
    std::vector<int> a;
    for (; lv >= 0; --lv) {                       // 包裹太大塞不下就退一層
        Builder b(levels[lv].g, virt);
        long long bestCut = -1;
        const int TRIES = lv > 0 ? 8 : 1;
        for (int t = 0; t < TRIES; ++t) {
#ifdef INIT_DEBUG
            double tb = el();
#endif
            if (!b.build(rng)) continue;
#ifdef INIT_DEBUG
            double tbuild = el() - tb;
#endif
            Repair r(levels[lv].g, virt, b.assign);
            r.descend(rng, deadline, 10);
#ifdef INIT_DEBUG
            if (t == 0) std::fprintf(stderr, "[ml]   coarsest try: build %.2fs, descend %.2fs, cut=%lld\n", tbuild, el() - tb - tbuild, r.tlc);
#endif
            if (bestCut < 0 || r.tlc < bestCut) { bestCut = r.tlc; a = r.assign; }
        }
        if (bestCut >= 0) break;
    }
    if (lv < 0) return false;
#ifdef INIT_DEBUG
    std::fprintf(stderr, "[ml] coarsest done at lv=%d %.2fs\n", lv, el());
#endif
    while (lv > 0) {
        a = project(a, levels[lv - 1].toCoarse);
        --lv;
        Repair r(levels[lv].g, virt, a);
        r.descend(rng, deadline, 10);
        a = r.assign;
#ifdef INIT_DEBUG
        std::fprintf(stderr, "[ml]   level %d n=%d cut=%lld %.2fs\n", lv, levels[lv].g.n, r.tlc, el());
#endif
    }
    out = std::move(a);
    return true;
}

}  // namespace

// =============================================================================
// 主流程：建構 → 修復；失敗就換亂數重來，直到 maxTries 或時間用完
// =============================================================================
bool multilevelInitial(const Hypergraph& g, const Topology& topo,
                   std::mt19937& rng, int maxTries, std::vector<int>& out,
                   double timeBudgetSec) {
    auto after = [&](double sec) {
        return Clock::now() + std::chrono::duration_cast<Clock::duration>(
                                  std::chrono::duration<double>(std::max(0.0, sec)));
    };
    const auto deadline = after(timeBudgetSec);
    auto remaining = [&]() { return std::chrono::duration<double>(deadline - Clock::now()).count(); };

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
    Builder bldReal(g, topo);

    for (int attempt = 0; attempt < maxTries && remaining() > 0; ++attempt) {
        std::vector<int> start;
        bool viaMapping = (attempt % 3 != 2);     // 大多用「分割再對應」，偶爾直接在真拓樸上長區域
        if (viaMapping) {
            // 產生幾個「多層分割 + 對應」的候選起點，只修違規最少的那個
            const int POOL = 4;
            long long bestViol = -1;
            for (int c = 0; c < POOL && remaining() > 0; ++c) {
                std::vector<int> a;
                if (!multilevelPartition(g, virt, rng, after(remaining() * 0.08), a)) break;
                std::vector<int> pi = mapParts(g, topo, a, rng, after(remaining() * 0.03));
                std::vector<int> cand(g.n);
                for (int v = 0; v < g.n; ++v) cand[v] = pi[a[v]];
                Repair probe(g, topo, cand);
#ifdef INIT_DEBUG
                std::fprintf(stderr, "[init]   candidate %d: linkW=%lld ioOver=%lld tlc=%lld\n",
                             c, probe.linkW, probe.ioOver, probe.tlc);
#endif
                if (probe.capOverflow() > 0) continue;             // 容量不合：丟掉
                if (bestViol < 0 || probe.violation() < bestViol) { bestViol = probe.violation(); start = cand; }
                if (bestViol == 0) break;
            }
            if (start.empty()) continue;
        } else {
            if (!bldReal.build(rng)) continue;
            start = bldReal.assign;
        }

        Repair rep(g, topo, start);
#ifdef INIT_DEBUG
        std::fprintf(stderr, "[init] attempt %d (%s) start: linkW=%lld ioOver=%lld badEdges=%zu tlc=%lld\n",
                     attempt, viaMapping ? "map" : "grow", rep.linkW, rep.ioOver, rep.badEdges.size(), rep.tlc);
#endif
        bool ok = rep.violation() == 0 || rep.run(rng, after(remaining() * 0.5));
#ifdef INIT_DEBUG
        std::fprintf(stderr, "[init] attempt %d repair: ok=%d iters=%lld linkW=%lld ioOver=%lld tlc=%lld  %.2fs\n",
                     attempt, (int)ok, rep.iter, rep.linkW, rep.ioOver, rep.tlc,
                     timeBudgetSec - remaining());
#endif
        if (ok && rep.capOverflow() == 0) { out = rep.assign; return true; }
    }
    return false;
}
