// initial.h — 備案：多層分割＋對應＋修復 產生合法初始解
// （主流程是 greedy.h 的 simpleGreedy + SA；SA 一直找不到合法解時才用這個）
#pragma once
#include <random>
#include <vector>
#include "types.h"

// 兩階段：
//   A. 區域成長：沿拓樸 BFS 順序逐顆填 FPGA，把連得緊的節點放一起
//   B. 修復：min-conflicts 局部搜尋，把剩下的 link / I/O 違規修到 0
// 失敗就換亂數重來，最多 maxTries 次或用完 timeBudgetSec 秒。
// 成功回傳 true，結果寫入 out（保證合法）。
bool multilevelInitial(const Hypergraph& g, const Topology& topo,
                   std::mt19937& rng, int maxTries, std::vector<int>& out,
                   double timeBudgetSec = 60.0);
