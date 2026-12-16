// refine.h — 局部搜尋：FM 與模擬退火（都只透過 Partition 的介面操作）
#pragma once
#include <random>
#include <vector>
#include "partition.h"
#include "timer.h"

// K-way FM：每次挑合法且 delta 最小的移動，鎖住該節點；
// 一輪結束倒帶回最低 TLC 的時刻。沒有改進或超時就停。
void fmRefine(Partition& p, const Timer& timer, double timeLimit, int maxPasses);

struct SAParams {
    double T0 = 0.0;          // 0 表示由初始 delta 分布自動決定
    double cooling = 0.995;
    double swapProb = 0.2;    // 嘗試 swap 而非 move 的機率
};

// 模擬退火：一直跑到 timeLimit，期間把最佳解存到 best / bestTlc。
void simulatedAnnealing(Partition& p, const Timer& timer, double timeLimit,
                        std::mt19937& rng, const SAParams& params,
                        std::vector<int>& best, long long& bestTlc);
