// checker.h — 從頭完整計算 TLC 與合法性（慢但可靠，用來對答案）
#pragma once
#include <string>
#include <vector>
#include "types.h"

struct CheckResult {
    bool legal = false;
    long long tlc = 0;
    std::string reason;   // 不合法時說明原因（哪個 FPGA 爆容量、哪條邊沒 link……）
};

// 檢查：1) 每個節點都在 0..K-1  2) 兩種容量  3) I/O  4) source 到每個 sink FPGA 都有 link
CheckResult evaluate(const Hypergraph& g, const Topology& topo,
                     const std::vector<int>& assign);
