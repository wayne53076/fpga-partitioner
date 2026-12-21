// initial.h — 在某一層的圖上產生初始分配（pipeline 的 Stage 2 用）
#pragma once
#include <random>
#include <vector>
#include "types.h"

// 重複「partition → mapping」產生候選：
//   partition：在虛擬拓樸（全連接、成本 1、I/O 無上限）上，只在容量限制下把節點分到 K 個 block，讓 C 越小越好
//   mapping：決定每個 block 放到哪顆 FPGA，讓通訊多的兩個 block 落在有 link、成本低的 FPGA 上
//   （名詞定義見 initial.cpp 檔頭）
// 找到合法的候選就直接停；
// 否則最多產生 8 個候選初始解，回傳違規量 V 最小的那個。
// 
// 回傳 true：out 是一個符合容量的分配；legal 表示它是否也滿足 link 和 I/O。
// 回傳 false：容量放不下（例如節點太大），沒有任何候選。
bool initialPartition(const Hypergraph& g, const Topology& topo, std::mt19937& rng, std::vector<int>& out, bool& legal);
