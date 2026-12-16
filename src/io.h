// io.h — 讀檔與輸出
#pragma once
#include <string>
#include <vector>
#include "types.h"

// 讀入測資，建好 g（含 buildIncidence）與 topo（含 cost 矩陣、adj）。
// 注意：sinks 要去重、移除等於 src 的 sink；大檔請用 fread 自寫 parser。
Problem readInput(const std::string& path);

// 輸出 N 行，第 v 行是節點 v 的 FPGA 編號。
void writeOutput(const std::string& path, const std::vector<int>& assign);
