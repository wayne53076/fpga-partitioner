// types.cpp
#include "types.h"

void Hypergraph::buildIncidence() {
    srcOf.assign(n, {});
    sinkOf.assign(n, {});

    // 先數每個節點要放幾條，一次 reserve，避免大圖反覆重新配置
    std::vector<int> srcDeg(n, 0), sinkDeg(n, 0);
    for (const Hyperedge& e : edges) {
        ++srcDeg[e.src];
        for (int t : e.sinks) ++sinkDeg[t];
    }
    for (int v = 0; v < n; ++v) {
        srcOf[v].reserve(srcDeg[v]);
        sinkOf[v].reserve(sinkDeg[v]);
    }

    for (int i = 0; i < (int)edges.size(); ++i) {
        srcOf[edges[i].src].push_back(i);
        for (int t : edges[i].sinks) sinkOf[t].push_back(i);
    }
}
