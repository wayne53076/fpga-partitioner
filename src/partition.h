// partition.h — 增量維護的分配狀態（第 3、4 步共用的核心）
#pragma once
#include <array>
#include <utility>
#include <vector>
#include "types.h"

class Partition {
public:
    // init 必須是合法解（或至少完整的分配）；建構時把所有統計量算好。
    Partition(const Hypergraph& g, const Topology& topo, const std::vector<int>& init);

    // ---- 查詢 ----
    int  part(int v) const { return assign_[v]; }
    long long tlc() const  { return tlc_; }
    const std::vector<int>& assignment() const { return assign_; }

    // ---- 移動 ----
    // 把 v 移到 to 是否合法：容量、I/O、link 可達性（v 當 src 和當 sink 兩種情況都要查）
    bool isLegalMove(int v, int to) const;
    // 移動後 TLC 的變化量（負數 = 變好）。不修改狀態。
    long long moveDelta(int v, int to) const;
    // 真的執行移動，更新所有統計量。呼叫前應先確認合法。
    void move(int v, int to);

    // ---- 交換（容量滿時用）----
    bool isLegalSwap(int u, int v) const;
    long long swapDelta(int u, int v) const;   // 小心 u、v 共用同一條超邊
    void swap(int u, int v);

    // v 值得考慮的目標 FPGA：鄰居所在的 FPGA（去重、不含目前所在）
    void candidateTargets(int v, std::vector<int>& out) const;

    // debug 用：拿 evaluate() 從頭算的結果對照增量值，不一致就 abort
    void selfCheck() const;

private:
    const Hypergraph& g_;
    const Topology& topo_;

    std::vector<int> assign_;                       // assign_[v]
    // 每條超邊：各 FPGA 上有幾個 sink。K 小用 vector<int>，K 大改成稀疏結構。
    std::vector<std::vector<std::pair<int,int>>> sinkCnt_;  // (fpga, count)
    std::vector<std::array<long long, 2>> used_;    // used_[f][t] 資源用量
    std::vector<long long> ioUsed_;                 // ioUsed_[f]
    long long tlc_ = 0;

    // 小工具
    int  sinkCount(int e, int f) const;             // 超邊 e 在 FPGA f 上的 sink 數
    long long edgeCost(int e) const;                // 目前超邊 e 的成本
    long long edgeCostIfSrcAt(int e, int f) const;  // 若 src 在 f 時超邊 e 的成本
};
