// refine.h — 模擬退火（只透過 Partition 的介面操作）
//
// 四個要素：
//   1. 解空間：所有「符合容量」的分配。容量是硬限制（超過容量的搬移不會被提出）；
//      link、IO 是軟限制，允許暫時違反，用 cost 裡的懲罰處理，所以解空間包含不合法的解。
//   2. 移動（move）：每一步隨機挑節點 v，再從「v 的鄰居所在的 FPGA」隨機挑一顆當目標 b，把 v 搬到 b。
//      v 沒有鄰居 FPGA（所有鄰居節點都和它在同一顆），或 b 放不下 v，就跳過這一步。
//   3. cost function：f = TLC + λ × V，V = linkViol + ioOver。
//      λ 初始 = 2 × 最大 link 成本；
//      不合法 × lambdaUp（逼它修違規），合法 × lambdaDown（不低於初始值，讓它有空間降 TLC）。
//   4. 退火排程：
//      接受規則：Δf ≤ 0 一定接受；Δf > 0 以 exp(−Δf / T) 的機率接受。
//      T0：隨機取樣最多 500 個「會變差」的動作，取變差量的第 t0Quantile 分位數當基準 ref，
//          讓 ref 大小的變差一開始以 startAccept 的機率被接受：exp(−ref / T0) = startAccept。
//      降溫：依經過的時間比例指數下降，T = T0 × (Tend / T0)^progress，Tend = T0 × Tend_ratio，
//            progress = 經過的時間 / 總時間；每 1024 次迭代更新一次。
//            不管測資大小或機器快慢，都剛好在時間用完時降到最低溫。
//      結果：過程中看到更好的合法解就存起來，回傳看過的最佳合法解（不是結束時的狀態）。
#pragma once
#include <random>
#include <vector>
#include "partition.h"
#include "timer.h"

struct SAParams {
    // ---- 起始溫度 T0 ----
    // 取樣一些「會變差」的搬移，取變差量的第 t0Quantile 分位數當基準 ref，
    // 讓 ref 大小的變差一開始以 startAccept 的機率被接受：exp(−ref / T0) = startAccept。
    double startAccept = 0.05;  // 起點已經是 FM 的結果，溫度要低，避免把好的解破壞掉
    double t0Quantile = 0.1;    // 用小的變差量當基準：隨機搬移大多很糟，用平均值會讓溫度過高
    // ---- 結束溫度 ----
    double Tend_ratio = 1e-3;   // Tend = T0 × Tend_ratio：結束時幾乎只接受變好的搬移
    // ---- 違規懲罰：cost = TLC + λ × (linkViol + ioOver)，λ 初始 = 2 × 最大 link 成本 ----
    double lambdaUp = 1.1;      // 不合法時，每個檢查點 × 1.1：較快地逼它修違規
    double lambdaDown = 0.98;   // 合法時，每個檢查點 × 0.98（不低於初始值）：慢慢放鬆，讓它有空間降 TLC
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
