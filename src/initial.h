// initial.h — 在某一層的圖上產生初始分配（pipeline 的 S2 用）
#pragma once
#include <random>
#include <vector>
#include "types.h"

// 重複「分割 → 對應」產生候選：
//   分割：先不管拓樸（假設全連接、I/O 無上限），在容量限制下切成 K 份，讓切割量越少越好
//   對應：決定每一份放到哪顆真正的 FPGA，讓通訊多的兩份落在有 link、成本低的 FPGA 上
// 找到合法的候選就直接停；
// 否則最多產生 8 個候選初始解，回傳違規最少的那個。
// 
// 回傳 true：out 是一個符合容量的分配；legal 表示它是否也滿足 link 和 I/O。
// 回傳 false：容量放不下（例如包裹太大），沒有任何候選。
bool initialPartition(const Hypergraph& g, const Topology& topo, std::mt19937& rng, std::vector<int>& out, bool& legal);
