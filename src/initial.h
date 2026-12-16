// initial.h — 合法初始解（原始圖或粗圖都能用）
#pragma once
#include <random>
#include <vector>
#include "types.h"

// 依 BFS 順序（從連線最多的節點開始）把節點放進 FPGA；
// 只選容量、I/O、link 都合法的 FPGA，其中挑增加 TLC 最少的。
// 卡死就打亂順序重試，最多 maxTries 次。成功回傳 true，結果寫入 out。
bool greedyInitial(const Hypergraph& g, const Topology& topo,
                   std::mt19937& rng, int maxTries, std::vector<int>& out);
