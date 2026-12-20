// multilevel.cpp — 打包（coarsening）與拆包（projection）
#include "multilevel.h"

#include <algorithm>
#include <numeric>

namespace {
// 計算連結強度時，sink 數超過這個值的超邊跳過（當這個邊 fanout 數太高時，沒有辦法提供好的資訊還會浪費時間）
constexpr int MATCH_FANOUT_SKIP = 64;
}  // namespace

std::vector<int> computeMatching(const Hypergraph& g, const Topology& topo,
                                 double capRatio, std::mt19937& rng, int& numCoarse) {
    const int n = g.n;

    // 合併後的上限：各類型 = capRatio × 「容量 > 0 的 FPGA」的平均容量
    std::array<long long, 2> limit{0, 0};
    for (int t = 0; t < 2; ++t) {
        long long sum = 0; int cnt = 0;
        for (const FPGA& f : topo.fpga) if (f.cap[t] > 0) { sum += f.cap[t]; ++cnt; }
        limit[t] = cnt ? (long long)(capRatio * (double)sum / cnt) : 0;
        if (limit[t] < 1) limit[t] = 1;
    }

    std::vector<int> match(n, -1);
    std::vector<double> rating(n, 0.0);
    std::vector<int> touched;
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::shuffle(order.begin(), order.end(), rng);

    numCoarse = 0;
    for (int v : order) { // 一輪最多 merge 兩個點
        if (match[v] >= 0) continue;

        // 用來評估 u 和 v 在合併前後改進的幅度，一個 hyper edge 如果連到的 node 數越多，合併其中兩個點的效益會越小
        auto rate = [&](const Hyperedge& he, int u) {
            if (u == v || match[u] >= 0) return;
            if (rating[u] == 0.0) touched.push_back(u);
            rating[u] += (double)he.w / (int)he.sinks.size();
        };
        for (int e : g.srcOf[v]) {
            const Hyperedge& he = g.edges[e];
            if ((int)he.sinks.size() > MATCH_FANOUT_SKIP) continue;
            for (int t : he.sinks) rate(he, t);
        }
        for (int e : g.sinkOf[v]) {
            const Hyperedge& he = g.edges[e];
            if ((int)he.sinks.size() > MATCH_FANOUT_SKIP) continue;
            rate(he, he.src);
            for (int t : he.sinks) rate(he, t);
        }

        int best = -1;
        double bestScore = 0.0;
        for (int u : touched) {
            if (g.nodeRes[v][0] + g.nodeRes[u][0] <= limit[0] &&
                g.nodeRes[v][1] + g.nodeRes[u][1] <= limit[1]) {
                // 包裹越大通常分數也會越高，為了盡量讓小包裹 merge，讓分數除以包裹大小
                double size = g.nodeRes[u][0] + g.nodeRes[u][1];
                double score = rating[u] / size; // 平均每個原始節點，和 v 的連結有多強
                if (score > bestScore) { bestScore = score; best = u; }
            }
        }
        for (int u : touched) rating[u] = 0.0;
        touched.clear();

        match[v] = numCoarse;
        if (best >= 0) match[best] = numCoarse;
        ++numCoarse;
    }
    return match;
}

Hypergraph contract(const Hypergraph& g, const std::vector<int>& match, int numCoarse) {
    Hypergraph c;
    c.n = numCoarse;
    c.nodeRes.assign(numCoarse, {0, 0});
    // 建立新 node，舊 node 資源相加
    for (int v = 0; v < g.n; ++v) {
        c.nodeRes[match[v]][0] += g.nodeRes[v][0];
        c.nodeRes[match[v]][1] += g.nodeRes[v][1];
    }

    std::vector<int> seen(numCoarse, -1);
    c.edges.reserve(g.edges.size());
    for (int i = 0; i < (int)g.edges.size(); ++i) {
        const Hyperedge& he = g.edges[i];
        Hyperedge ne;
        ne.w = he.w;                    // 權重不變
        ne.src = match[he.src];         // source 換成新編號
        seen[ne.src] = i;               // 去掉和 src 同包的 sink
        for (int t : he.sinks) {
            int u = match[t];
            if (seen[u] != i) { // 這個 sink 還沒被加進去，打包只會使 sink 越來越少
                seen[u] = i; 
                ne.sinks.push_back(u); 
            }
        }
        // 如果所有 sink 都和 source 在同一個包裹，這條 hyper edge 就消失了
        if (!ne.sinks.empty()) c.edges.push_back(std::move(ne));
    }
    c.buildIncidence();
    return c;
}

std::vector<Level> coarsen(const Hypergraph& g, const Topology& topo,
                           double capRatio, int targetNodes, std::mt19937& rng) {
    std::vector<Level> levels;
    levels.push_back({g, {}});
    while (levels.back().g.n > targetNodes) { // 打包直到 node 數夠少
        const Hypergraph& cur = levels.back().g;
        int nc = 0;
        std::vector<int> match = computeMatching(cur, topo, capRatio, rng, nc);
        if (nc > 0.95 * cur.n) break; // 打包一次後幾乎 node 沒有什麼變，代表縮不動了
        Hypergraph next = contract(cur, match, nc);
        levels.back().toCoarse = std::move(match);
        levels.push_back({std::move(next), {}});
    }
    return levels;
}

std::vector<int> project(const std::vector<int>& coarseAssign,
                         const std::vector<int>& toCoarse) {
    std::vector<int> fine(toCoarse.size());
    for (size_t v = 0; v < toCoarse.size(); ++v) fine[v] = coarseAssign[toCoarse[v]];
    return fine;
}
