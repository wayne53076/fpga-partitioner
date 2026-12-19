// refine.h — 模擬退火（只透過 Partition 的介面操作）
#pragma once
#include <random>
#include <vector>
#include "partition.h"
#include "timer.h"

struct SAParams {
    double startAccept = 0.3;   // 一開始希望「變差移動」被接受的機率（用來決定 T0）
    // 決定 T0 時以哪個「變差量」為基準：0 = 平均值；0 < q < 1 = 第 q 分位數。
    // 從好的起點出發時，隨機移動大多很糟，平均值會讓溫度過高；
    // 用低分位數只讓「小幅變差」有 startAccept 的機率被接受。
    double t0Quantile = 0.0;
    double Tend_ratio = 1e-4;   // 結束溫度 = T0 × Tend_ratio
    double swapProb = 0.3;      // 目標 FPGA 放不下時，改試交換的機率
    double nbrProb = 0.9;       // 目標 FPGA 從「鄰居所在的 FPGA」挑的機率（其餘隨機）
    // 違規懲罰：cost = TLC + λ × (linkViol + ioOver)
    double lambdaUp = 1.1;      // 不合法時每個檢查點放大
    double lambdaDown = 0.98;   // 合法時每個檢查點縮小（不低於初始值 2 × 最大 link 成本）
};

struct SAResult {
    bool foundLegal = false;
    long long bestTlc = -1;
    std::vector<int> best;      // 最佳合法解
    long long iters = 0;
};

// 從 p 目前的狀態開始退火，直到 timer.elapsed() >= timeLimit。過程中記錄最佳的合法解。
SAResult simulatedAnnealing(Partition& p, const Timer& timer, double timeLimit,
                            std::mt19937& rng, const SAParams& params);
