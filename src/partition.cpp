// partition.cpp — 增量維護的分配狀態（FM / SA 共用，用在實體拓樸）
//   記錄 TLC、link 違規量 linkViol、IO 超出量 ioOver，並增量計算搬移 / 交換一個節點後的變化。
#include "partition.h"

#include <algorithm>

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
// 稀疏計數表：(fpga, count)，只存 count > 0 的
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

// 超邊 e 在 FPGA f 上的 sink 數：有稠密表就直接查，沒有就掃稀疏表
int Partition::cnt(int e, int f) const {
    if (!dense_.empty()) return dense_[(size_t)e * topo_.K + f];
    for (const auto& p : sinkCnt_[e]) if (p.first == f) return p.second;
    return 0;
}

// 超邊 e 在 FPGA f 上的 sink 數加 d：稀疏表和稠密表一起更新
void Partition::cntAddE(int e, int f, int d) {
    cntAdd(sinkCnt_[e], f, d);
    if (!dense_.empty()) dense_[(size_t)e * topo_.K + f] += d;
}

// FPGA f 的 IO 用量是 io 時，超出上限多少（沒超過就是 0）
long long Partition::over(int f, long long io) const {
    return std::max(0LL, io - topo_.fpga[f].io);
}

// FPGA f 的 IO 用量加 d，同時更新 ioOver_（所有 FPGA 的 IO 超出量加總）
void Partition::changeIo(int f, long long d) {
    ioOver_ -= over(f, ioUsed_[f]);   // 先扣掉 f 原本的超出量
    ioUsed_[f] += d;                  // 更新 f 的 IO 用量
    ioOver_ += over(f, ioUsed_[f]);   // 再加回 f 新的超出量
}

// 評估用：累計 f 的用量變化，記在 ioDelta_[f]（不改變狀態），touched_ 記錄改過哪些 FPGA，所有超邊處理完之後，才一次換算 ioOver
void Partition::addIoDelta(int f, long long d) {
    if (ioDelta_[f] == 0 && d != 0) touched_.push_back(f);
    ioDelta_[f] += d;
}

// 所有 FPGA 的容量超出量加總（每次重算）
long long Partition::capOverflow() const {
    long long c = 0;
    for (int f = 0; f < topo_.K; ++f)
        for (int t = 0; t < 2; ++t) c += std::max(0LL, used_[f][t] - topo_.fpga[f].cap[t]);
    return c;
}

// 把一條超邊造成的貢獻加入（sign = +1）或扣除（sign = −1）。
// 對每個「有 e 的 sink、且不是 srcF」的 FPGA f：
//   ioUsed_[f] += sign × w                       （ioOver_ 隨之更新）
//   有 link：tlc_   += sign × w × cost[srcF][f]
//   無 link：linkViol += sign × w × （f 上的 sink 數）
// 只要有任何這樣的 f：ioUsed_[srcF] += sign × w
void Partition::applyEdge(int e, int srcF, int sign) {
    const long long w = g_.edges[e].w;
    bool any = false;
    for (const auto& p : sinkCnt_[e]) {
        int f = p.first;
        if (f == srcF) continue;              // sink 和 source 在同一顆 FPGA
        any = true;
        changeIo(f, sign * w);                // FPGA f 要用 w 個腳位接收
        if (topo_.reachable(srcF, f)) tlc_ += sign * w * topo_.cost[srcF][f];   // 兩個 FPGA 有 link，更新 tlc
        else linkViol_ += sign * w * p.second;   // 兩個 FPGA 沒有 link，更新 linkViol
    }
    if (any) changeIo(srcF, sign * w);        // source 那顆要用 w 個腳位送出
}

// ---------------------------------------------------------------------------
// 搬移
// ---------------------------------------------------------------------------
// v 搬到 toF 之後容量放得下嗎（只檢查容量）
bool Partition::canMove(int v, int toF) const {
    return used_[toF][0] + g_.nodeRes[v][0] <= topo_.fpga[toF].cap[0] &&
           used_[toF][1] + g_.nodeRes[v][1] <= topo_.fpga[toF].cap[1];
}

// 把 v 從 fromF（目前所在）搬到 toF 的 (ΔTLC, ΔlinkViol, ΔioOver)（搬之後 − 搬之前），不改變狀態。
Partition::Delta Partition::moveDelta(int v, int toF) {
    Delta d;
    const int fromF = assign_[v];
    if (fromF == toF) return d;

    // v 是 source：sink 不動，source 從 fromF 換到 toF
    //   每個有 sink 的 FPGA f：搬之前以 fromF 為 source 扣掉，搬之後以 toF 為 source 加上
    for (int e : g_.srcOf[v]) {
        const long long w = g_.edges[e].w;
        bool anyBefore = false, anyAfter = false;
        for (const auto& p : sinkCnt_[e]) {
            const int f = p.first, c = p.second;                // f 上有 c 個 sink
            if (f != fromF) {                                   // 搬之前：f 要接收
                anyBefore = true;
                addIoDelta(f, -w);
                if (topo_.reachable(fromF, f)) d.tlc -= w * topo_.cost[fromF][f];
                else d.link -= w * c;
            }
            if (f != toF) {                                     // 搬之後：f 要接收
                anyAfter = true;
                addIoDelta(f, +w);
                if (topo_.reachable(toF, f)) d.tlc += w * topo_.cost[toF][f];
                else d.link += w * c;
            }
        }
        // 算 e 的 source 的 IO 變化
        if (anyBefore) addIoDelta(fromF, -w);
        if (anyAfter)  addIoDelta(toF,   +w);
    }

    // v 是 sink：source 不動，一個 sink 從 fromF 移動到 toF，只有這兩顆會變
    for (int e : g_.sinkOf[v]) {
        const long long w = g_.edges[e].w;
        const int s = assign_[g_.edges[e].src];
        int cFrom = 0, cTo = 0, nR = 0;                         
        for (const auto& p : sinkCnt_[e]) {
            if (p.first == fromF) cFrom = p.second;             // cFrom：fromF 上原本有幾個 sink（包含 v，所以至少 1）
            if (p.first == toF)   cTo   = p.second;             // cTo：toF 上原本有幾個 sink
            if (p.first != s) ++nR;                             // nR：這條超邊要送到幾顆 FPGA (不含 source 的那顆)
        }
        int nRAfter = nR;
        if (fromF != s) {                                       // v 離開 fromF
            if (!topo_.reachable(s, fromF)) d.link -= w;        // 如果原本違規就少一個違規的 sink
            if (cFrom == 1) {                                   // v 是 fromF 上最後一個 sink：fromF 不用再接收（IO、TLC 都扣掉）
                --nRAfter;
                addIoDelta(fromF, -w);
                if (topo_.reachable(s, fromF)) d.tlc -= w * topo_.cost[s][fromF];
            }
        }
        if (toF != s) {                                         // v 進入 toF
            if (!topo_.reachable(s, toF)) d.link += w;          // 如果沒有 link 就多一個違規的 sink
            if (cTo == 0) {                                     // v 是 toF 上第一個 sink：toF 開始接收（IO、TLC 都加上）
                ++nRAfter;
                addIoDelta(toF, +w);
                if (topo_.reachable(s, toF)) d.tlc += w * topo_.cost[s][toF];
            }
        }
        if (nR == 0 && nRAfter > 0) addIoDelta(s, +w);          // source 原本沒被切開，現在被切開
        if (nR > 0 && nRAfter == 0) addIoDelta(s, -w);          // source 原本被切開，現在沒有了
    }

    // ioOver 是非線性的：先累計每顆 FPGA 用量的變化，最後才換算成超出量的變化
    for (int f : touched_) {
        // FPGA f 的 IO 超出量在 v 移動後的變化量
        if (ioDelta_[f] != 0) d.io += over(f, ioUsed_[f] + ioDelta_[f]) - over(f, ioUsed_[f]);
        ioDelta_[f] = 0;
    }
    touched_.clear();
    return d;
}

// 把 v 從 fromF 搬到 toF，不檢查任何限制。
// 更新 TLC、linkViol、ioOver、成員清單、sink 計數、每顆 FPGA 的 IO 用量和容量
void Partition::move(int v, int toF) {
    const int fromF = assign_[v];
    if (fromF == toF) return;
    for (int e : g_.srcOf[v]) applyEdge(e, fromF, -1);
    for (int e : g_.sinkOf[v]) applyEdge(e, assign_[g_.edges[e].src], -1);

    for (int e : g_.sinkOf[v]) { cntAddE(e, fromF, -1); cntAddE(e, toF, +1); }
    used_[fromF][0] -= g_.nodeRes[v][0]; used_[fromF][1] -= g_.nodeRes[v][1];
    used_[toF][0] += g_.nodeRes[v][0]; used_[toF][1] += g_.nodeRes[v][1];
    int p = posInFpga_[v], last = members_[fromF].back();
    members_[fromF][p] = last; posInFpga_[last] = p; members_[fromF].pop_back();
    posInFpga_[v] = (int)members_[toF].size(); members_[toF].push_back(v);
    assign_[v] = toF;

    for (int e : g_.srcOf[v]) applyEdge(e, toF, +1);
    for (int e : g_.sinkOf[v]) applyEdge(e, assign_[g_.edges[e].src], +1);
}

// ---------------------------------------------------------------------------
// 交換
// ---------------------------------------------------------------------------
// 檢查交換 u、v（uF、vF 分別是 u、v 目前所在的 FPGA）之後，兩顆的容量都放得下嗎（只檢查容量）
bool Partition::canSwap(int u, int v) const {
    int uF = assign_[u], vF = assign_[v];
    if (uF == vF) return false;
    for (int t = 0; t < 2; ++t) {
        if (used_[uF][t] - g_.nodeRes[u][t] + g_.nodeRes[v][t] > topo_.fpga[uF].cap[t]) return false;
        if (used_[vF][t] - g_.nodeRes[v][t] + g_.nodeRes[u][t] > topo_.fpga[vF].cap[t]) return false;
    }
    return true;
}

// 計算交換 u、v 的 (ΔTLC, ΔlinkViol, ΔioOver)：u 原本在 uF、v 在 vF，算 u 搬到 vf、v 搬到 uf 的變化量。不改變狀態。
Partition::Delta Partition::swapDelta(int u, int v) {
    const int uF = assign_[u], vF = assign_[v];
    Delta d1 = moveDelta(u, vF);    // 算 u 搬去 vF 的變化
    move(u, vF);                    // 真的把 u 搬去 vF
    Delta d2 = moveDelta(v, uF);    // 在 u 已經搬去 vF 的狀態下，算 v 搬到 uF 的變化
    move(u, uF);                    // 把 u 搬回 uF，恢復原狀
    Delta d;
    d.tlc = d1.tlc + d2.tlc; d.link = d1.link + d2.link; d.io = d1.io + d2.io;
    return d;
}

// 交換 u、v：u 搬到 vF，v 搬到 uF
void Partition::swap(int u, int v) {
    const int uF = assign_[u], vF = assign_[v];
    move(u, vF);
    move(v, uF);
}

// 列出節點 v 的鄰居所在、但 v 自己不在的那些 FPGA（不重複），放在 out。
// 完全沒有對外連線的內部節點會得到空集合，直接跳過。
// 加入 f 的條件：f 不是 v 現在所在的 fromF，而且這次還沒加過（mark_[f] != stamp_）
void Partition::neighborTargets(int v, std::vector<int>& out) {
    out.clear();
    ++stamp_;
    const int fromF = assign_[v];
    auto add = [&](int f) { if (f != fromF && mark_[f] != stamp_) { mark_[f] = stamp_; out.push_back(f); } };
    // v 是 source 的超邊：sink 所在的 FPGA
    for (int e : g_.srcOf[v]) for (const auto& p : sinkCnt_[e]) add(p.first);
    // v 是 sink 的超邊：source 所在的 FPGA，以及其他 sink 所在的 FPGA
    for (int e : g_.sinkOf[v]) {
        add(assign_[g_.edges[e].src]);
        for (const auto& p : sinkCnt_[e]) add(p.first);
    }
}

// 一次算出把 v 搬到每個候選 FPGA 的 delta 估計值(不算 ioOver 變化)
void Partition::fastDeltas(int v, const std::vector<int>& targets, double lambda,
                          std::vector<double>& out) {
    const int T = (int)targets.size();
    out.assign(T, 0.0);
    const int fromF = assign_[v];

    // (1) v 是 sink：O(1) 查詢
    for (int e : g_.sinkOf[v]) {
        const double w = g_.edges[e].w;
        const int s = assign_[g_.edges[e].src];
        double common = 0;
        if (fromF != s) {
            if (!topo_.reachable(s, fromF)) common -= lambda * w; // s 和 fromF 沒有 link：少一個違規的 sink: −λw
            else if (cnt(e, fromF) == 1) common -= w * topo_.cost[s][fromF]; // 有 link，而且 v 是 fromF 上最後一個 sink: −w × cost
        }
        for (int i = 0; i < T; ++i) {
            const int toF = targets[i];
            double c = common;
            if (toF != s) {
                if (!topo_.reachable(s, toF)) c += lambda * w; // s 和 toF 沒有 link：多一個違規的 sink: +λw
                else if (cnt(e, toF) == 0) c += w * topo_.cost[s][toF]; // 有 link，而且 toF 上原本沒有 sink: +w × cost
            }
            out[i] += c;
        }
    }

    // (2) v 是 source
    for (int e : g_.srcOf[v]) {
        const double w = g_.edges[e].w;
        const CntList& lst = sinkCnt_[e];
        if (lst.empty()) continue;
        auto contrib = [&](int x) { // contrib(x): 如果 source 在 FPGA x，這條超邊的 TLC + λ × linkViol 是多少
            double c = 0;
            for (const auto& p : lst) {
                if (p.first == x) continue;
                if (topo_.reachable(x, p.first)) c += w * topo_.cost[x][p.first];
                else c += lambda * w * p.second;
            }
            return c;
        };
        // 算出 e 的 source 從 fromF 搬到 targets[i] 時，這條超邊的 delta = contrib(搬去的 FPGA) − contrib(原本的 FPGA)
        const double before = contrib(fromF);
        for (int i = 0; i < T; ++i) out[i] += contrib(targets[i]) - before;
    }
}
