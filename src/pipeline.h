// pipeline.h — 一次 runPipeline：Stage 1 打包 → Stage 2 初始解 → Stage 3 逐層 FM（投影到原始的圖）→ Stage 4 SA
//
// 時間表（tEnd = 總時限）：
//   Stage 1 打包        不限時間
//   Stage 2 初始解      不限時間，產生符合容量的分配，可能還有 link / I/O 違規
//                      （只有容量放不下時才退到下一層，較大的圖，再試）
//   Stage 3 逐層 FM     從 Stage 2 那一層到第 0 層（原始的圖），每層跑 FM 到改進 < 0.1%（最多 10 輪），
//                      如果時間結束，回傳目前最好的狀態
//   Stage 4 SA          在原始的圖上做低溫 SA，最多 saSeconds 秒
//   FM 和 SA 的成本都是 TLC + λ × 違規，所以 Stage 2 不合法時，會在 Stage 3、Stage 4 一邊修一邊降 TLC。
#pragma once
#include <random>
#include <vector>
#include "timer.h"
#include "types.h"

// 跑一次完整流程。tEnd：整體截止時間（FM、SA 到這個時間一定停）；saSeconds：Stage 4 的 SA 最多跑幾秒。
// 找到合法解回傳 true，out 是最好的合法解；
// 找不到回傳 false，out 是違規最少的分配（仍然輸出，但這筆不合法）。
bool runPipeline(const Hypergraph& g, const Topology& topo,
                 const Timer& timer, double tEnd, double saSeconds, std::mt19937& rng,
                 std::vector<int>& out, bool verbose);
