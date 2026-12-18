// greedy.cpp — 原始貪婪法（保證放滿）
//
// 「部分解」的計算規則（只看已經放好的節點）：
//   - 一條超邊的 source 還沒放 → 這條邊暫時不算成本、不用腳位、不檢查 link。
//   - source 已放 → R(e) = 已放好的 sink 所在、且不是 src 所在的 FPGA（去重）。
// 這些量在放置過程中只會增加，所以每一步只要檢查部分解。
#include "greedy.h"

#include <algorithm>
#include <array>
#include <numeric>
#include <queue>
#include <utility>
#include <vector>

namespace {

constexpr int FANOUT_SKIP = 200;   // BFS 展開鄰居時跳過 sink 太多的超邊

struct State {
    const Hypergraph& g;
    const Topology& topo;

    std::vector<int> assign;                       // -1 = 還沒放
    std::vector<std::array<long long, 2>> used;
    std::vector<long long> ioUsed;
    std::vector<std::vector<std::pair<int, int>>> sinkCnt;   // 已放好的 sink 在各 FPGA 的數量
    std::vector<long long> ioDelta;
    std::vector<int> touched;
    bool allLegal = true;                          // 是否每一步都放在合法的位置

    State(const Hypergraph& g_, const Topology& t_) : g(g_), topo(t_) {
        assign.assign(g.n, -1);
        used.assign(topo.K, {0, 0});
        ioUsed.assign(topo.K, 0);
        sinkCnt.assign(g.edges.size(), {});
        ioDelta.assign(topo.K, 0);
    }

    int cnt(int e, int f) const {
        for (const auto& p : sinkCnt[e]) if (p.first == f) return p.second;
        return 0;
    }
    bool recvEmpty(int e, int s) const {
        const auto& lst = sinkCnt[e];
        return lst.empty() || (lst.size() == 1 && lst[0].first == s);
    }
    void addIo(int f, long long w) {
        if (ioDelta[f] == 0) touched.push_back(f);
        ioDelta[f] += w;
    }
    void clearIo() {
        for (int f : touched) ioDelta[f] = 0;
        touched.clear();
    }
};

bool fitsCapacity(const State& st, int v, int f) {
    const auto& cap = st.topo.fpga[f].cap;
    const auto& r = st.g.nodeRes[v];
    return st.used[f][0] + r[0] <= cap[0] && st.used[f][1] + r[1] <= cap[1];
}

// 走過 v 相連的超邊：累加腳位增量、成本增量、親近度，並檢查 link。
// stopAtLinkFail = true 時遇到缺 link 就回傳 false（評估用）；
// false 時會走完全部（實際放置時用，腳位才算得完整）。
bool evalEdges(State& st, int v, int f, long long& dCost, long long& affinity, bool stopAtLinkFail) {
    const Hypergraph& g = st.g;
    const Topology& topo = st.topo;
    dCost = 0;
    affinity = 0;
    bool linkOk = true;

    // v 是 source：放之後 R(e) = 已有 sink 的 FPGA − {f}
    for (int e : g.srcOf[v]) {
        const long long w = g.edges[e].w;
        bool anyRecv = false;
        for (const auto& p : st.sinkCnt[e]) {
            int h = p.first;
            if (h == f) { affinity += w; continue; }
            if (!topo.reachable(f, h)) { linkOk = false; if (stopAtLinkFail) return false; }
            else dCost += w * topo.cost[f][h];
            st.addIo(h, w);
            anyRecv = true;
        }
        if (anyRecv) st.addIo(f, w);
    }
    // v 是 sink：只有 source 已放、且 f 是這條邊的「新」FPGA 時才有變化
    for (int e : g.sinkOf[v]) {
        const long long w = g.edges[e].w;
        int s = st.assign[g.edges[e].src];
        if (s < 0) { if (st.cnt(e, f) > 0) affinity += w; continue; }
        if (s == f || st.cnt(e, f) > 0) { affinity += w; continue; }
        if (!topo.reachable(s, f)) { linkOk = false; if (stopAtLinkFail) return false; }
        else dCost += w * topo.cost[s][f];
        st.addIo(f, w);
        if (st.recvEmpty(e, s)) st.addIo(s, w);   // 這條邊從「沒切開」變成「切開」
    }
    return linkOk;
}

// 容量 + link + I/O 都合法才回傳 true
bool evaluatePlacement(State& st, int v, int f, long long& dCost, long long& affinity) {
    if (!fitsCapacity(st, v, f)) return false;
    bool ok = evalEdges(st, v, f, dCost, affinity, true);
    if (ok)
        for (int h : st.touched)
            if (st.ioUsed[h] + st.ioDelta[h] > st.topo.fpga[h].io) { ok = false; break; }
    st.clearIo();
    return ok;
}

void place(State& st, int v, int f) {
    long long dc, af;
    evalEdges(st, v, f, dc, af, false);           // 走完全部，腳位才完整
    for (int h : st.touched) st.ioUsed[h] += st.ioDelta[h];
    st.clearIo();
    st.used[f][0] += st.g.nodeRes[v][0];
    st.used[f][1] += st.g.nodeRes[v][1];
    st.assign[v] = f;
    for (int e : st.g.sinkOf[v]) {
        auto& lst = st.sinkCnt[e];
        bool found = false;
        for (auto& p : lst) if (p.first == f) { ++p.second; found = true; break; }
        if (!found) lst.push_back({f, 1});
    }
}

// BFS 放置順序：起點挑度數高的（加一點隨機）
std::vector<int> buildOrder(const Hypergraph& g, std::mt19937& rng) {
    const int n = g.n;
    std::uniform_real_distribution<double> noise(0.85, 1.15);
    std::vector<double> key(n);
    for (int v = 0; v < n; ++v)
        key[v] = ((double)g.srcOf[v].size() + g.sinkOf[v].size()) * noise(rng);
    std::vector<int> seeds(n);
    std::iota(seeds.begin(), seeds.end(), 0);
    std::sort(seeds.begin(), seeds.end(), [&](int a, int b) { return key[a] > key[b]; });

    std::vector<int> order;
    order.reserve(n);
    std::vector<char> visited(n, 0);
    std::queue<int> q;
    std::vector<int> nbr;
    for (int s : seeds) {
        if (visited[s]) continue;
        visited[s] = 1;
        q.push(s);
        while (!q.empty()) {
            int v = q.front(); q.pop();
            order.push_back(v);
            nbr.clear();
            for (int e : g.srcOf[v]) {
                const auto& sinks = g.edges[e].sinks;
                if ((int)sinks.size() > FANOUT_SKIP) continue;
                for (int t : sinks) nbr.push_back(t);
            }
            for (int e : g.sinkOf[v]) {
                const Hyperedge& he = g.edges[e];
                nbr.push_back(he.src);
                if ((int)he.sinks.size() > FANOUT_SKIP) continue;
                for (int t : he.sinks) nbr.push_back(t);
            }
            std::shuffle(nbr.begin(), nbr.end(), rng);
            for (int u : nbr) if (!visited[u]) { visited[u] = 1; q.push(u); }
        }
    }
    return order;
}

// 合法的 FPGA 中：成本增量最小 → 親近度最高 → 剩餘容量比例最高 → 隨機
// 都不合法：容量放得下的 FPGA 中，親近度最高 → 剩餘容量比例最高 → 隨機
int chooseFpga(State& st, int v, std::mt19937& rng, bool& wasLegal) {
    int best = -1, fallback = -1;
    long long bestCost = 0, bestAff = 0, fbAff = 0;
    double bestRoom = 0, fbRoom = 0;
    unsigned bestR = 0, fbR = 0;

    for (int f = 0; f < st.topo.K; ++f) {
        if (!fitsCapacity(st, v, f)) continue;
        const auto& cap = st.topo.fpga[f].cap;
        double room = 0;
        for (int t = 0; t < 2; ++t)
            if (cap[t] > 0) room += (double)(cap[t] - st.used[f][t]) / cap[t];
        unsigned r = rng();

        long long dCost, aff;
        if (evaluatePlacement(st, v, f, dCost, aff)) {
            bool better;
            if (best < 0) better = true;
            else if (dCost != bestCost) better = dCost < bestCost;
            else if (aff != bestAff) better = aff > bestAff;
            else if (room != bestRoom) better = room > bestRoom;
            else better = r > bestR;
            if (better) { best = f; bestCost = dCost; bestAff = aff; bestRoom = room; bestR = r; }
        } else if (best < 0) {
            long long dc;
            evalEdges(st, v, f, dc, aff, false);   // 只為了算親近度
            st.clearIo();
            bool better;
            if (fallback < 0) better = true;
            else if (aff != fbAff) better = aff > fbAff;
            else if (room != fbRoom) better = room > fbRoom;
            else better = r > fbR;
            if (better) { fallback = f; fbAff = aff; fbRoom = room; fbR = r; }
        }
    }
    wasLegal = best >= 0;
    return best >= 0 ? best : fallback;
}

}  // namespace

bool simpleGreedy(const Hypergraph& g, const Topology& topo, std::mt19937& rng,
                  std::vector<int>& out, bool* legalOut) {
    State st(g, topo);
    for (int v : buildOrder(g, rng)) {
        bool wasLegal;
        int f = chooseFpga(st, v, rng, wasLegal);
        if (f < 0) return false;                  // 總容量真的不夠
        if (!wasLegal) st.allLegal = false;
        place(st, v, f);
    }
    out = st.assign;
    if (legalOut) *legalOut = st.allLegal;
    return true;
}
