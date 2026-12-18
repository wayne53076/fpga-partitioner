// pipeline.h — 多層流程：打包 → 最粗層初始解 → 逐層拆包微調 → 最細層用剩下的時間
//
// 時間表（tEnd = 總時限，所有組別相同）：
//   S1 打包            實際需要多少就多少
//   S2 最粗層初始解     最多 S2_FRAC × tEnd；找到合法解就進下一階段（失敗就退到細一層再試）
//   S3 逐層拆包         S2 結束後剩餘時間的 S3_FRAC；每層預算 ∝ 該層節點數，提早做完的順延到下一層
//   S4 最細層           S3 結束到 tEnd
//
// 組別（只差在「拿時間做什麼」）：
//   A    S3 每層 FM            S4 FM + 擾動，重複到時間用完
//   B    S3 每層 SA（低溫）     S4 SA
//   C    S3 每層 FM（同 A）     S4 FM 收斂後接 SA
//   D    S3 只在最粗層 FM       S4 同 C
//   Base 不做任何 TLC 優化（S2 的結果直接投影到第 0 層）
#pragma once
#include <random>
#include <string>
#include <vector>
#include "timer.h"
#include "types.h"

enum class Variant { A_FM, B_SA, C_FMSA, D_ENDS, BASE };

bool parseVariant(const std::string& s, Variant& v);
const char* variantName(Variant v);

constexpr double S2_FRAC = 0.20;
constexpr double S3_FRAC = 0.30;
constexpr double SA_START_ACCEPT = 0.05;   // 起點已經不錯，起始溫度要低
constexpr double SA_TEND_RATIO = 1e-3;
constexpr double SA_T0_QUANTILE = 0.1;     // T0 以「變差量」的第 10 百分位為基準
constexpr double PERTURB_FRAC = 0.01;

// 成功（找到合法解）回傳 true，結果寫入 out（第 0 層的分配）。
// verbose 時把每一層的記錄印到 stderr。
bool runPipeline(const Hypergraph& g, const Topology& topo, Variant var,
                 const Timer& timer, double tEnd, std::mt19937& rng,
                 std::vector<int>& out, bool verbose);
