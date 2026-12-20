// pipeline.h — 多層流程：打包 → 最粗層初始解 → 逐層拆包 + FM → 最細層 FM + SA
//
// 時間表（tEnd = 總時限）：
//   S1 打包            不限時間
//   S2 最粗層初始分配   不限時間，產生符合容量的分配，可能還有 link / I/O 違規
//                      （只有容量放不下時才退到細一層再試）
//   S3 逐層拆包         S2 結束後剩餘時間的 S3_FRAC；每層預算正比於該層節點數，
//                      每層跑 FM 到改進 < 0.1%（最多 10 輪），提早做完的時間順延到下一層
//   S4 最細層           FM 跑到改進 < 0.1%（最多 10 輪），再跑低溫 SA 最多 saSeconds 秒
//   FM 和 SA 的成本都是 TLC + λ × 違規，所以 S2 不合法時，會在 S3 / S4 一邊修一邊降 TLC。
#pragma once
#include <random>
#include <vector>
#include "timer.h"
#include "types.h"

constexpr double S3_FRAC = 0.30;
// 跑一次完整流程。tEnd：整體截止時間（S3 依它分配時間）；saSeconds：S4 的 SA 最多跑幾秒。
// 找到合法解回傳 true，out 是最好的合法解；
// 找不到回傳 false，out 是違規最少的分配（仍然輸出，但這筆不合法）。
bool runPipeline(const Hypergraph& g, const Topology& topo,
                 const Timer& timer, double tEnd, double saSeconds, std::mt19937& rng,
                 std::vector<int>& out, bool verbose);
