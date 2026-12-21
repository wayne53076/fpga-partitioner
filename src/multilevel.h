// multilevel.h — 打包（coarsening）與投影（projection）
#pragma once
#include <random>
#include <vector>
#include "types.h"

struct Level {
    Hypergraph g;                  // 這一層的圖（level 0 = 原始圖）
    std::vector<int> toCoarse;     // 這一層節點 -> 更小一層的節點；最小的一層為空
};

// 一輪配對：用 w(e)/(|e|-1) 累加連結強度，跳過大超邊；
// 合併後 type1、type2 各自不能超過 capRatio * (容量有大於 0 的 FPGA 的平均)。
// 回傳 match[v] = 新節點編號，numCoarse 為新節點數。
std::vector<int> computeMatching(const Hypergraph& g, const Topology& topo,
                                 double capRatio, std::mt19937& rng, int& numCoarse);

// 依 match 合併出粗圖：資源相加；超邊的端點換成新編號，
// 去掉和 source 在同一個新節點裡的 sink、去重；沒有 sink 的超邊直接丟掉。
Hypergraph contract(const Hypergraph& g, const std::vector<int>& match, int numCoarse);

// 重複打包到節點數 <= targetNodes 或縮不動為止。levels[0] 是原始圖。
std::vector<Level> coarsen(const Hypergraph& g, const Topology& topo,
                           double capRatio, int targetNodes, std::mt19937& rng);

// 投影：把較小一層的分配還原到下一層（較大的圖）。fineAssign[v] = coarseAssign[toCoarse[v]]
std::vector<int> project(const std::vector<int>& coarseAssign,
                         const std::vector<int>& toCoarse);
