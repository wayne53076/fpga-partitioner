// types.h — 基本資料結構（原始圖和打包後的粗圖共用同一套）
#pragma once
#include <array>
#include <vector>

struct Hyperedge {
    int w;                   // 權重（訊號數）
    int src;                 // source 節點
    std::vector<int> sinks;  // sink 節點（已去重，且不含 src）
};

// 打包後一個節點可以代表多個原始節點，所以存的是它包含的各類型數量
struct Hypergraph {
    int n = 0; // node 數
    // 原始節點：type 1 -> {1,0}，type 2 -> {0,1}
    // nodeRes[v][0] = node v 含幾個 type 1，nodeRes[v][1] = node v 含幾個 type 2
    std::vector<std::array<int, 2>> nodeRes;    
    std::vector<Hyperedge> edges;
    std::vector<std::vector<int>> srcOf;        // srcOf[v]  = v 當 source 的超邊
    std::vector<std::vector<int>> sinkOf;       // sinkOf[v] = sink 含有 v 的超邊

    void buildIncidence();                      // 由 edges 建出 srcOf / sinkOf
};

struct FPGA {
    long long io;                // I/O 上限
    std::array<int, 2> cap;      // type 1 / type 2 容量
};

struct Topology {
    int K = 0;                            // FPGA數
    std::vector<FPGA> fpga;
    std::vector<std::vector<int>> cost;   // cost[a][b]，沒有 link 為 -1，cost[a][a] = 0
    std::vector<std::vector<int>> adj;    // adj[a] = 和 a 有 link 的 FPGA（不含 a）

    bool reachable(int a, int b) const { return cost[a][b] >= 0; }  // a==b 也算可達
};

struct Problem {
    Hypergraph g;
    Topology topo;
};
