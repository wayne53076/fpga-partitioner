// partition.h — 維護 partition 狀態（FM / SA 共用的核心）
//
// 除了 TLC，也維護兩種違規量，讓 FM / SA 可以從不合法的解出發，把違規量放進懲罰：
//   linkViol = Σ（每個 sink）w，只算「所在 FPGA 和 source 所在 FPGA 沒有 link」的 sink
//              （以 sink 數計：超邊的 sink 一個一個搬走時，違規量才會逐步下降）
//   ioOver   = Σ（每顆 FPGA）max(0, IO 用量 − IO 上限)
// 容量是硬限制：canMove / canSwap 不允許超出（起點必須已經符合容量）。
// 合法代表 linkViol == 0 且 ioOver == 0 且容量沒超出。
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

    struct Delta { // 各個數值在一次搬移或交換後所造成變化量
        long long tlc = 0, link = 0, io = 0;
        long long viol() const { return link + io; } // 違規量 V 的變化
    };

    // ---- 查詢 ----

    // 節點 v 在哪顆 FPGA
    int part(int v) const { return assign_[v]; }
    long long tlc() const { return tlc_; }
    long long linkViol() const { return linkViol_; }
    long long ioOver() const { return ioOver_; }
    long long violation() const { return linkViol_ + ioOver_; }
    // 容量超出量加總
    long long capOverflow() const;
    bool legal() const { return violation() == 0 && capOverflow() == 0; }
    const std::vector<int>& assignment() const { return assign_; }
    // FPGA f 上的所有節點
    const std::vector<int>& members(int f) const { return members_[f]; }
    int numNodes() const { return g_.n; }
    const Topology& topology() const { return topo_; }
    const Hypergraph& graph() const { return g_; }

    // ---- 搬移 ----
    bool canMove(int v, int toF) const;         // 只檢查容量
    Delta moveDelta(int v, int toF);            // 不改變狀態
    void move(int v, int toF);                  // 不檢查任何限制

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
    void fastDeltas(int v, const std::vector<int>& targets, double lambda, std::vector<double>& out);


private:
    using CntList = std::vector<std::pair<int, int>>;   // (fpga, sink 數)，只存 > 0 的

    // 稠密計數表(acess O(1))：dense_[e * K + f] 紀錄超邊 e 在 FPGA f 上的 sink 數。
    // M × K 太大（超過 DENSE_LIMIT 個整數）時不建立，cnt() 退回列表查找。
    static constexpr long long DENSE_LIMIT = 300000000LL;   // 約 1.2 GB
    std::vector<int> dense_;
    int cnt(int e, int f) const;
    void cntAddE(int e, int f, int d);

    const Hypergraph& g_;
    const Topology& topo_;

    std::vector<int> assign_;
    std::vector<std::array<long long, 2>> used_;
    std::vector<long long> ioUsed_;
    std::vector<CntList> sinkCnt_;                // 每條超邊 e 在各 FPGA 上的 sink 數，稀疏版資料結構但 acess 比較慢 O(n)
    std::vector<std::vector<int>> members_;       // 每顆 FPGA 的節點
    std::vector<int> posInFpga_;
    long long tlc_ = 0, linkViol_ = 0, ioOver_ = 0;

    // 評估用暫存
    std::vector<long long> ioDelta_;
    std::vector<int> touched_;
    std::vector<std::int64_t> mark_;
    std::int64_t stamp_ = 0;

    long long over(int f, long long io) const;
    void changeIo(int f, long long d);
    void addIoDelta(int f, long long d);
    void applyEdge(int e, int srcF, int sign);
    static void cntAdd(CntList& lst, int f, int d);
};
