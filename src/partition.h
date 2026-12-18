// partition.h — 增量維護的分配狀態（SA / FM 共用的核心）
//
// 除了 TLC，也維護兩種違規量，讓 SA 可以從不合法的解出發，把違規放進懲罰：
//   linkViol = Σ w × (落在「和 source 沒有 link 的 FPGA」上的 sink 數)
//              （以 sink 數計：大超邊的 sink 一個一個搬走時，違規量才會逐步下降）
//   ioOver   = Σ_f max(0, 腳位用量 − 上限)
// 容量是硬限制：canMove / canSwap 不允許超出（起點必須已經符合容量）。
// 合法 ⇔ linkViol == 0 且 ioOver == 0 且容量沒超出。
#pragma once
#include <array>
#include <cstdint>
#include <random>
#include <utility>
#include <vector>
#include "types.h"

class Partition {
public:
    Partition(const Hypergraph& g, const Topology& topo, const std::vector<int>& init);

    struct Delta {
        long long tlc = 0, link = 0, io = 0;
        long long viol() const { return link + io; }
    };

    // ---- 查詢 ----
    int part(int v) const { return assign_[v]; }
    long long tlc() const { return tlc_; }
    long long linkViol() const { return linkW_; }
    long long ioOver() const { return ioOver_; }
    long long violation() const { return linkW_ + ioOver_; }
    long long capOverflow() const;
    bool legal() const { return violation() == 0 && capOverflow() == 0; }
    const std::vector<int>& assignment() const { return assign_; }
    const std::vector<int>& members(int f) const { return members_[f]; }
    int numNodes() const { return g_.n; }
    const Topology& topology() const { return topo_; }
    const Hypergraph& graph() const { return g_; }

    // ---- 搬移 ----
    bool canMove(int v, int to) const;          // 只檢查容量
    Delta moveDelta(int v, int to);             // 不改變狀態
    void move(int v, int to);                   // 不檢查任何限制

    // ---- 交換（容量滿時用）----
    bool canSwap(int u, int v) const;           // 只檢查容量
    Delta swapDelta(int u, int v);              // 先搬再算再還原，不改變狀態
    void swap(int u, int v);

    // v 的鄰居所在的 FPGA（去重、不含 v 目前所在）
    void neighborTargets(int v, std::vector<int>& out);

    // 快速評估：一次走過 v 的所有超邊，算出搬到 targets 裡每一顆 FPGA 的
    //   out[i] = ΔTLC + lambda × ΔlinkViol   （精確值，但「不含 I/O 超出」）
    // sink 的部分用稠密計數表 O(1) 查詢；I/O 超出是非線性的，留給 moveDelta 確認。
    // 若目前沒有任何 I/O 超出，搬移只可能增加 I/O 超出，所以 moveDelta 的成本 >= 這裡的值。
    void fastGains(int v, const std::vector<int>& targets, double lambda, std::vector<double>& out);

    // debug 用：拿 evaluate() 從頭算的結果對照增量值，不一致就 abort
    void selfCheck() const;

private:
    using CntList = std::vector<std::pair<int, int>>;   // (fpga, sink 數)，只存 > 0 的

    // 稠密計數表：dense_[e * K + f] = 超邊 e 在 FPGA f 上的 sink 數。
    // M × K 太大（超過 DENSE_LIMIT 個整數）時不建立，cnt() 退回列表查找。
#ifndef PARTITION_DENSE_LIMIT
#define PARTITION_DENSE_LIMIT 300000000LL                     // 約 1.2 GB
#endif
    static constexpr long long DENSE_LIMIT = PARTITION_DENSE_LIMIT;
    std::vector<int> dense_;
    int cnt(int e, int f) const;
    void cntAddE(int e, int f, int d);

    const Hypergraph& g_;
    const Topology& topo_;

    std::vector<int> assign_;
    std::vector<std::array<long long, 2>> used_;
    std::vector<long long> ioUsed_;
    std::vector<CntList> sinkCnt_;                // 每條超邊：各 FPGA 上的 sink 數
    std::vector<std::vector<int>> members_;       // 每顆 FPGA 的節點
    std::vector<int> posInFpga_;
    long long tlc_ = 0, linkW_ = 0, ioOver_ = 0;

    // 評估用暫存
    std::vector<long long> ioDelta_;
    std::vector<int> touched_;
    std::vector<std::int64_t> mark_;
    std::int64_t stamp_ = 0;

    long long over(int f, long long io) const;
    void changeIo(int f, long long d);
    void addIoDelta(int f, long long d);
    void applyEdge(int e, int srcF, int sign);
    void edgeContrib(int e, int srcF, int decF, int incF, int sign, Delta& d);
    static void cntAdd(CntList& lst, int f, int d);
};
