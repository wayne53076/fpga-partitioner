// partition.cpp
#include "partition.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include "checker.h"

Partition::Partition(const Hypergraph& g, const Topology& topo, const std::vector<int>& init)
    : g_(g), topo_(topo), assign_(init) {
    const int K = topo.K;
    used_.assign(K, {0, 0});
    ioUsed_.assign(K, 0);
    sinkCnt_.assign(g.edges.size(), {});
    members_.assign(K, {});
    posInFpga_.assign(g.n, -1);
    ioDelta_.assign(K, 0);
    mark_.assign(K, -1);
    if ((long long)g.edges.size() * K <= DENSE_LIMIT)
        dense_.assign(g.edges.size() * (size_t)K, 0);

    for (int v = 0; v < g.n; ++v) {
        int f = assign_[v];
        used_[f][0] += g.nodeRes[v][0];
        used_[f][1] += g.nodeRes[v][1];
        posInFpga_[v] = (int)members_[f].size();
        members_[f].push_back(v);
        for (int e : g.sinkOf[v]) cntAddE(e, f, 1);
    }
    for (int e = 0; e < (int)g.edges.size(); ++e) applyEdge(e, assign_[g.edges[e].src], +1);
}

// ---------------------------------------------------------------------------
// 小工具
// ---------------------------------------------------------------------------
void Partition::cntAdd(CntList& lst, int f, int d) {
    for (size_t i = 0; i < lst.size(); ++i) {
        if (lst[i].first == f) {
            lst[i].second += d;
            if (lst[i].second == 0) { lst[i] = lst.back(); lst.pop_back(); }
            return;
        }
    }
    if (d > 0) lst.push_back({f, d});
}

int Partition::cnt(int e, int f) const {
    if (!dense_.empty()) return dense_[(size_t)e * topo_.K + f];
    for (const auto& p : sinkCnt_[e]) if (p.first == f) return p.second;
    return 0;
}

void Partition::cntAddE(int e, int f, int d) {
    cntAdd(sinkCnt_[e], f, d);
    if (!dense_.empty()) dense_[(size_t)e * topo_.K + f] += d;
}

long long Partition::over(int f, long long io) const {
    return std::max(0LL, io - topo_.fpga[f].io);
}

void Partition::changeIo(int f, long long d) {
    ioOver_ -= over(f, ioUsed_[f]);
    ioUsed_[f] += d;
    ioOver_ += over(f, ioUsed_[f]);
}

void Partition::addIoDelta(int f, long long d) {
    if (ioDelta_[f] == 0 && d != 0) touched_.push_back(f);
    ioDelta_[f] += d;
}

long long Partition::capOverflow() const {
    long long c = 0;
    for (int f = 0; f < topo_.K; ++f)
        for (int t = 0; t < 2; ++t) c += std::max(0LL, used_[f][t] - topo_.fpga[f].cap[t]);
    return c;
}

// 把超邊 e（source 在 srcF）目前的貢獻以 sign 加入 / 移出總量
void Partition::applyEdge(int e, int srcF, int sign) {
    const long long w = g_.edges[e].w;
    bool any = false;
    for (const auto& p : sinkCnt_[e]) {
        int f = p.first;
        if (f == srcF) continue;
        any = true;
        changeIo(f, sign * w);
        if (topo_.reachable(srcF, f)) tlc_ += sign * w * topo_.cost[srcF][f];
        else linkW_ += sign * w * p.second;
    }
    if (any) changeIo(srcF, sign * w);
}

// 評估用：超邊 e 在「src 在 srcF、sink 計數做 decF −1 / incF +1 調整」下的貢獻，乘上 sign 累加到 d
void Partition::edgeContrib(int e, int srcF, int decF, int incF, int sign, Delta& d) {
    const long long w = g_.edges[e].w;
    bool any = false, incSeen = false;
    for (const auto& p : sinkCnt_[e]) {
        int f = p.first, c = p.second;
        if (f == decF) --c;
        if (f == incF) { ++c; incSeen = true; }
        if (c <= 0 || f == srcF) continue;
        any = true;
        addIoDelta(f, sign * w);
        if (topo_.reachable(srcF, f)) d.tlc += sign * w * topo_.cost[srcF][f];
        else d.link += sign * w * c;
    }
    if (incF >= 0 && !incSeen && incF != srcF) {
        any = true;
        addIoDelta(incF, sign * w);
        if (topo_.reachable(srcF, incF)) d.tlc += sign * w * topo_.cost[srcF][incF];
        else d.link += sign * w;
    }
    if (any) addIoDelta(srcF, sign * w);
}

// ---------------------------------------------------------------------------
// 搬移
// ---------------------------------------------------------------------------
bool Partition::canMove(int v, int b) const {
    return used_[b][0] + g_.nodeRes[v][0] <= topo_.fpga[b].cap[0] &&
           used_[b][1] + g_.nodeRes[v][1] <= topo_.fpga[b].cap[1];
}

Partition::Delta Partition::moveDelta(int v, int b) {
    Delta d;
    const int a = assign_[v];
    if (a == b) return d;
    for (int e : g_.srcOf[v]) {
        edgeContrib(e, a, -1, -1, -1, d);
        edgeContrib(e, b, -1, -1, +1, d);
    }
    for (int e : g_.sinkOf[v]) {
        int s = assign_[g_.edges[e].src];
        edgeContrib(e, s, -1, -1, -1, d);
        edgeContrib(e, s, a, b, +1, d);
    }
    for (int f : touched_) {
        if (ioDelta_[f] != 0) d.io += over(f, ioUsed_[f] + ioDelta_[f]) - over(f, ioUsed_[f]);
        ioDelta_[f] = 0;
    }
    touched_.clear();
    return d;
}

void Partition::move(int v, int b) {
    const int a = assign_[v];
    if (a == b) return;
    for (int e : g_.srcOf[v]) applyEdge(e, a, -1);
    for (int e : g_.sinkOf[v]) applyEdge(e, assign_[g_.edges[e].src], -1);

    for (int e : g_.sinkOf[v]) { cntAddE(e, a, -1); cntAddE(e, b, +1); }
    used_[a][0] -= g_.nodeRes[v][0]; used_[a][1] -= g_.nodeRes[v][1];
    used_[b][0] += g_.nodeRes[v][0]; used_[b][1] += g_.nodeRes[v][1];
    int p = posInFpga_[v], last = members_[a].back();
    members_[a][p] = last; posInFpga_[last] = p; members_[a].pop_back();
    posInFpga_[v] = (int)members_[b].size(); members_[b].push_back(v);
    assign_[v] = b;

    for (int e : g_.srcOf[v]) applyEdge(e, b, +1);
    for (int e : g_.sinkOf[v]) applyEdge(e, assign_[g_.edges[e].src], +1);
}

// ---------------------------------------------------------------------------
// 交換
// ---------------------------------------------------------------------------
bool Partition::canSwap(int u, int v) const {
    int a = assign_[u], b = assign_[v];
    if (a == b) return false;
    for (int t = 0; t < 2; ++t) {
        if (used_[a][t] - g_.nodeRes[u][t] + g_.nodeRes[v][t] > topo_.fpga[a].cap[t]) return false;
        if (used_[b][t] - g_.nodeRes[v][t] + g_.nodeRes[u][t] > topo_.fpga[b].cap[t]) return false;
    }
    return true;
}

Partition::Delta Partition::swapDelta(int u, int v) {
    const int a = assign_[u], b = assign_[v];
    Delta d1 = moveDelta(u, b);
    move(u, b);                    // 暫時超出容量也沒關係，馬上還原
    Delta d2 = moveDelta(v, a);
    move(u, a);
    Delta d;
    d.tlc = d1.tlc + d2.tlc; d.link = d1.link + d2.link; d.io = d1.io + d2.io;
    return d;
}

void Partition::swap(int u, int v) {
    const int a = assign_[u], b = assign_[v];
    move(u, b);
    move(v, a);
}

void Partition::neighborTargets(int v, std::vector<int>& out) {
    out.clear();
    ++stamp_;
    const int a = assign_[v];
    auto add = [&](int f) { if (f != a && mark_[f] != stamp_) { mark_[f] = stamp_; out.push_back(f); } };
    for (int e : g_.srcOf[v]) for (const auto& p : sinkCnt_[e]) add(p.first);
    for (int e : g_.sinkOf[v]) {
        add(assign_[g_.edges[e].src]);
        for (const auto& p : sinkCnt_[e]) add(p.first);
    }
}

void Partition::fastGains(int v, const std::vector<int>& targets, double lambda,
                          std::vector<double>& out) {
    const int T = (int)targets.size();
    out.assign(T, 0.0);
    const int a = assign_[v];

    // (1) v 是 sink：O(1) 查詢
    //   a 這邊：v 的 pin 離開 a；若 a 不可達，linkViol −w；若 v 是 a 上最後一個 sink，a 從 R(e) 移除（TLC −w·cost）
    //   b 這邊：v 的 pin 進入 b；若 b 不可達，linkViol +w；若 b 上原本沒有 sink，b 加入 R(e)（TLC +w·cost）
    //   （s 自己所在的 FPGA 不在 R(e) 裡，進出都不算）
    for (int e : g_.sinkOf[v]) {
        const double w = g_.edges[e].w;
        const int s = assign_[g_.edges[e].src];
        double common = 0;
        if (a != s) {
            if (!topo_.reachable(s, a)) common -= lambda * w;
            else if (cnt(e, a) == 1) common -= w * topo_.cost[s][a];
        }
        for (int i = 0; i < T; ++i) {
            const int b = targets[i];
            double c = common;
            if (b != s) {
                if (!topo_.reachable(s, b)) c += lambda * w;
                else if (cnt(e, b) == 0) c += w * topo_.cost[s][b];
            }
            out[i] += c;
        }
    }

    // (2) v 是 source：整條邊的 R(e) 以新的 src 重算，要走過這條邊的 FPGA 列表
    //   貢獻(x) = Σ_{f ∈ 列表, f ≠ x} (可達 ? w·cost(x,f) : λ·w·cnt(f))
    for (int e : g_.srcOf[v]) {
        const double w = g_.edges[e].w;
        const CntList& lst = sinkCnt_[e];
        if (lst.empty()) continue;
        auto contrib = [&](int x) {
            double c = 0;
            for (const auto& p : lst) {
                if (p.first == x) continue;
                if (topo_.reachable(x, p.first)) c += w * topo_.cost[x][p.first];
                else c += lambda * w * p.second;
            }
            return c;
        };
        const double before = contrib(a);
        for (int i = 0; i < T; ++i) out[i] += contrib(targets[i]) - before;
    }
}

void Partition::selfCheck() const {
    CheckResult r = evaluate(g_, topo_, assign_);
    bool legalInc = violation() == 0 && capOverflow() == 0;
    if (r.tlc != tlc_ || r.legal != legalInc) {
        std::fprintf(stderr, "[Partition::selfCheck] mismatch: evaluate tlc=%lld legal=%d, "
                     "incremental tlc=%lld link=%lld io=%lld cap=%lld\n",
                     r.tlc, (int)r.legal, tlc_, linkW_, ioOver_, capOverflow());
        std::abort();
    }
}
