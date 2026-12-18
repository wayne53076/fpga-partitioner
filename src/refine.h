// refine.h — 模擬退火（只透過 Partition 的介面操作）
#pragma once
#include <random>
#include <vector>
#include "partition.h"
#include "timer.h"

struct SAParams {
    double T0 = 0.0;            // 初始溫度；0 = 依取樣的 delta 自動決定
    double Tend_ratio = 1e-4;   // 結束溫度 = T0 × Tend_ratio
    double startAccept = 0.3;   // 自動決定 T0 時，希望一開始接受「變差移動」的機率
    // 自動決定 T0 時用哪個「變差量」當基準：0 = 平均值；0 < q < 1 = 第 q 分位數。
    // 從好的起點出發時，隨機移動大多很糟，平均值會讓溫度過高；用低分位數（例如 0.1）
    // 只讓「小幅變差」有 startAccept 的機率被接受。
    double t0Quantile = 0.0;
    double swapProb = 0.3;      // 目標 FPGA 放不下時，改試交換的機率
    double nbrProb = 0.9;       // 目標 FPGA 從「鄰居所在的 FPGA」挑的機率（其餘隨機）
    // 違規懲罰：cost = TLC + lambda × (linkViol + ioOver)
    double lambda0 = 0.0;       // 0 = 自動（2 × 最大 link 成本）
    double lambdaUp = 1.1;      // 不合法時每個檢查點放大
    double lambdaDown = 0.98;   // 合法時每個檢查點縮小（不低於初始值）
    // 超過這個時間點還沒出現過合法解，就提早結束（交給備案）；<= 0 表示不提早結束
    double giveUpTime = 0.0;
    bool verbose = false;
};

struct SAResult {
    bool foundLegal = false;
    long long bestTlc = -1;
    std::vector<int> best;      // 最佳合法解
    long long iters = 0;
};

// 從 p 目前的狀態開始退火，直到 timeLimit（timer 秒數）。
// 過程中記錄最佳的合法解。
SAResult simulatedAnnealing(Partition& p, const Timer& timer, double timeLimit,
                            std::mt19937& rng, const SAParams& params);
