// fm.h — K-way FM 局部優化（只透過 Partition 的介面操作）
//
// 一輪（pass）：
//   1. 候選 = 邊界節點（有鄰居在別顆 FPGA 的節點）
//   2. 每個候選的 gain = 在容量允許的鄰居 FPGA 中，搬過去讓成本下降最多的值
//      成本 = TLC + λ × (linkViol + ioOver)
//   3. 最大優先佇列：取出 → 重新確認 gain → 搬 → 鎖住 → 更新鄰居的 gain
//   4. 允許 gain 為負的移動；連續 M 步沒刷新這輪最佳就提早結束
//   5. 結束後倒帶回這輪成本最低的時刻
// 多輪：某一輪的改進 < minImprove × 成本，或已跑 maxPasses 輪，或時間到，就停。
#pragma once
#include <random>
#include <vector>
#include "partition.h"
#include "timer.h"

struct FMParams {
    double lambda = 0.0;          // 0 = 自動（100 × 最大 link 成本，幾乎不會走進不合法）
    int maxPasses = 10;
    double minImprove = 0.001;    // 一輪改進小於成本的 0.1% 就停
    int earlyExitMin = 50;        // M = max(earlyExitMin, earlyExitFrac × 邊界節點數)
    double earlyExitFrac = 0.01;
};

struct FMStats {
    int passes = 0;
    long long moves = 0;          // 倒帶後實際保留的移動數
    bool timedOut = false;
};

// 跑多輪 FM，直到收斂或 timer.elapsed() >= deadline。結束時 p 處於最後一輪的最佳狀態。
FMStats fmRefine(Partition& p, const Timer& timer, double deadline,
                 std::mt19937& rng, const FMParams& prm);

// 擾動：隨機挑 frac 比例的邊界節點，搬到容量允許的隨機鄰居 FPGA。回傳實際搬了幾個。
int perturb(Partition& p, double frac, std::mt19937& rng);
