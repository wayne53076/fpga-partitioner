// checker.cpp — 從頭完整計算 TLC 與合法性
#include "checker.h"

#include <array>
#include <string>
#include <vector>

CheckResult evaluate(const Hypergraph& g, const Topology& topo,
                     const std::vector<int>& assign) {
    CheckResult res;
    const int K = topo.K;

    // 只記第一個違規原因，但會繼續把 TLC 算完
    auto fail = [&](const std::string& msg) {
        if (res.reason.empty()) res.reason = msg;
    };

    // ---- 1. 分配：長度與範圍 ----
    if ((int)assign.size() != g.n) {
        res.legal = false;
        res.reason = "assignment has " + std::to_string(assign.size()) +
                     " entries, expected N = " + std::to_string(g.n);
        return res;   // 長度不對，後面無法計算
    }
    for (int v = 0; v < g.n; ++v) {
        if (assign[v] < 0 || assign[v] >= K) {
            res.legal = false;
            res.reason = "node " + std::to_string(v) + " assigned to FPGA " +
                         std::to_string(assign[v]) + ", out of range [0, " +
                         std::to_string(K - 1) + "]";
            return res;   // 編號超出範圍，後面無法計算
        }
    }

    // ---- 2. 資源容量（兩種類型分開）----
    std::vector<std::array<long long, 2>> used(K, {0, 0});
    for (int v = 0; v < g.n; ++v) {
        used[assign[v]][0] += g.nodeRes[v][0];
        used[assign[v]][1] += g.nodeRes[v][1];
    }
    for (int f = 0; f < K; ++f) {
        for (int t = 0; t < 2; ++t) {
            if (used[f][t] > topo.fpga[f].cap[t])
                fail("type " + std::to_string(t + 1) + " node overflow on FPGA " +
                     std::to_string(f) + ": " + std::to_string(used[f][t]) +
                     " > " + std::to_string(topo.fpga[f].cap[t]));
        }
    }

    // ---- 3 & 4. 逐條超邊：TLC、link、I/O ----
    std::vector<long long> ioUsed(K, 0);
    // mark[f] == i 表示 FPGA f 已經被超邊 i 算過（時間戳去重，不用每條邊清空）
    std::vector<int> mark(K, -1);
    std::vector<int> recv;          // R(e)：放了 sink 且不是 src 的 FPGA
    long long tlc = 0;

    for (int i = 0; i < (int)g.edges.size(); ++i) {
        const Hyperedge& e = g.edges[i];
        const int s = assign[e.src];

        recv.clear();
        mark[s] = i;                // src 所在的 FPGA 不算進 R(e)
        for (int t : e.sinks) {
            int f = assign[t];
            if (mark[f] != i) { mark[f] = i; recv.push_back(f); }
        }
        if (recv.empty()) continue; // 沒被切開：成本 0、不用腳位

        ioUsed[s] += e.w;
        for (int f : recv) {
            ioUsed[f] += e.w;
            if (!topo.reachable(s, f)) {
                fail("hyperedge " + std::to_string(i) + " is sent from FPGA " +
                     std::to_string(s) + " to FPGA " + std::to_string(f) +
                     ", but they have no link");
                continue;           // 沒有 link 的成本無定義，不計入（與官方 checker 一致）
            }
            tlc += (long long)e.w * topo.cost[s][f];
        }
    }

    for (int f = 0; f < K; ++f) {
        if (ioUsed[f] > topo.fpga[f].io)
            fail("I/O overflow on FPGA " + std::to_string(f) + ": " +
                 std::to_string(ioUsed[f]) + " > " + std::to_string(topo.fpga[f].io));
    }

    res.tlc = tlc;
    res.legal = res.reason.empty();
    return res;
}
