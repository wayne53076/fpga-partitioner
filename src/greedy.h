// greedy.h — 原始貪婪法（保證放滿）
#pragma once
#include <random>
#include <vector>
#include "types.h"

// 依 BFS 順序一個一個放節點：在「目前合法」的 FPGA 裡挑成本增加最少的。
// 沒有任何合法的 FPGA 時，不放棄，改放進「容量還夠、和鄰居最親近」的 FPGA
// （可能違反 link / I/O，留給 SA 修）。
// 回傳 true 表示所有節點都放進去了（容量一定符合）；只有總容量真的不夠才會回傳 false。
// legalOut（可省略）回報這個解是否已經完全合法。
bool simpleGreedy(const Hypergraph& g, const Topology& topo, std::mt19937& rng,
                  std::vector<int>& out, bool* legalOut = nullptr);
