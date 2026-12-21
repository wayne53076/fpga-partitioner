// fm.h — K-way FM 局部優化（只透過 Partition 的介面操作）
//
// cost function f = TLC + λ × V（程式裡的 delta 就是報告的 Δf）。
// 候選：鄰居所在、容量放得下的 FPGA
// delta(v) = 把 v 搬到最好的候選 FPGA 後，成本 TLC + λ × V 的變化（負 = 變好）
//            （FM 論文裡的 gain 就是 −delta）
// 一輪 FM：
//   1. 把邊界節點（有候選 FPGA 的節點）依 delta 放進 min heap（delta 最小的在最上面）。
//   2. 重複：取出 delta 最小的節點 → 重新算一次 delta（變大就放回去重排）→ 搬過去（變差也搬）
//      → 鎖住該節點，這一輪不再動 → 記錄目前成本 → 更新鄰居的 delta。
//      連續 M 次都沒有比這一輪的最佳時刻好，就提早結束。
//   3. 倒帶回這一輪成本最低的時間點。
// 多輪：某一輪降的成本 < minImprove × 這一輪開始前的成本、已跑 maxPasses 輪、時間到，其中一個成立就停止。
#pragma once
#include <random>
#include <vector>
#include "partition.h"
#include "timer.h"

struct FMParams {
    double lambda = 0.0;          // 預設值 100 × 最大 link 成本，讓違規比 TLC 重很多
    int maxPasses = 10;           // FM 在每層最多跑幾輪
    double minImprove = 0.001;    // 一輪改進小於成本的 0.1% 就停
    int earlyExitMin = 50;        // M = max(earlyExitMin, earlyExitFrac × 邊界節點數)
    double earlyExitFrac = 0.01;
};

struct FMStats {
    int passes = 0;
    long long moves = 0;          // 倒帶後實際保留的移動數
    bool timedOut = false;
};

// 跑多輪 FM，直到某一輪改進 < minImprove、跑滿 maxPasses 輪，或 timer.elapsed() >= deadline。結束時 p 處於最後一輪的最佳狀態。
FMStats fmRefine(Partition& p, const Timer& timer, double deadline,
                 std::mt19937& rng, const FMParams& prm);

