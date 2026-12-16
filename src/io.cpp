// io.cpp — 讀檔與輸出
#include "io.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <string>

namespace {

[[noreturn]] void die(const std::string& msg) {
    std::fprintf(stderr, "[readInput] %s\n", msg.c_str());
    std::exit(1);
}

// 把整個檔案一次讀進記憶體，再自己解析整數（比 cin / fscanf 快很多）
class Scanner {
public:
    explicit Scanner(const std::string& path) {
        FILE* fp = std::fopen(path.c_str(), "rb");
        if (!fp) die("cannot open " + path);
        std::fseek(fp, 0, SEEK_END);
        long size = std::ftell(fp);
        std::fseek(fp, 0, SEEK_SET);
        buf_.resize(size > 0 ? size : 0);
        if (size > 0 && std::fread(&buf_[0], 1, size, fp) != (size_t)size)
            die("read error on " + path);
        std::fclose(fp);
        pos_ = 0;
    }

    // 讀下一個整數，可以跨行。用在行數固定的部分（header、節點、FPGA、link）。
    long long nextInt() {
        skipSpaces(/*stopAtNewline=*/false);
        return parseInt();
    }

    // 目前這一行還有沒有整數。用在長度不固定的超邊行。
    bool hasIntOnLine() {
        skipSpaces(/*stopAtNewline=*/true);
        return pos_ < buf_.size() && buf_[pos_] != '\n';
    }

    // 讀目前這一行剩下的整數（呼叫前應先確認 hasIntOnLine）
    long long nextIntOnLine() { return parseInt(); }

private:
    std::string buf_;
    size_t pos_;

    void skipSpaces(bool stopAtNewline) {
        while (pos_ < buf_.size()) {
            char c = buf_[pos_];
            if (c == '\n' && stopAtNewline) return;
            if (c == ' ' || c == '\t' || c == '\r' || c == '\n') ++pos_;
            else return;
        }
    }

    long long parseInt() {
        if (pos_ >= buf_.size()) die("unexpected end of file");
        bool neg = false;
        if (buf_[pos_] == '-') { neg = true; ++pos_; }
        if (pos_ >= buf_.size() || buf_[pos_] < '0' || buf_[pos_] > '9')
            die("expected integer at byte " + std::to_string(pos_));
        long long x = 0;
        while (pos_ < buf_.size() && buf_[pos_] >= '0' && buf_[pos_] <= '9')
            x = x * 10 + (buf_[pos_++] - '0');
        return neg ? -x : x;
    }
};

}  // namespace

Problem readInput(const std::string& path) {
    Scanner sc(path);
    Problem prob;
    Hypergraph& g = prob.g;
    Topology& topo = prob.topo;

    // ---- header ----
    int N = (int)sc.nextInt();
    int K = (int)sc.nextInt();
    int M = (int)sc.nextInt();
    int L = (int)sc.nextInt();
    if (N < 0 || K <= 0 || M < 0 || L < 0) die("bad header");

    // ---- 節點 ----
    g.n = N;
    g.nodeRes.assign(N, {0, 0});
    for (int v = 0; v < N; ++v) {
        int t = (int)sc.nextInt();
        if (t != 1 && t != 2) die("node " + std::to_string(v) + " has bad type");
        g.nodeRes[v][t - 1] = 1;
    }

    // ---- FPGA ----
    topo.K = K;
    topo.fpga.resize(K);
    for (int f = 0; f < K; ++f) {
        topo.fpga[f].io     = sc.nextInt();
        topo.fpga[f].cap[0] = (int)sc.nextInt();
        topo.fpga[f].cap[1] = (int)sc.nextInt();
    }

    // ---- 超邊（每行長度不固定，要以行為單位讀）----
    g.edges.resize(M);
    for (int i = 0; i < M; ++i) {
        Hyperedge& e = g.edges[i];
        e.w   = (int)sc.nextInt();          // 會先跳過前一行的換行
        e.src = (int)sc.nextInt();
        if (e.src < 0 || e.src >= N) die("hyperedge " + std::to_string(i) + ": bad source");
        while (sc.hasIntOnLine()) {
            int t = (int)sc.nextIntOnLine();
            if (t < 0 || t >= N) die("hyperedge " + std::to_string(i) + ": bad sink");
            if (t != e.src) e.sinks.push_back(t);      // 移除等於 src 的 sink
        }
        std::sort(e.sinks.begin(), e.sinks.end());     // 去重
        e.sinks.erase(std::unique(e.sinks.begin(), e.sinks.end()), e.sinks.end());
        // 注意：sinks 可能變成空的。保留這條邊（成本永遠是 0），
        // 讓超邊編號和輸入檔一致，方便跟官方 checker 對照。
    }

    // ---- link ----
    topo.cost.assign(K, std::vector<int>(K, -1));
    topo.adj.assign(K, {});
    for (int f = 0; f < K; ++f) topo.cost[f][f] = 0;
    for (int i = 0; i < L; ++i) {
        int a = (int)sc.nextInt();
        int b = (int)sc.nextInt();
        int c = (int)sc.nextInt();
        if (a < 0 || a >= K || b < 0 || b >= K || a == b) die("bad link " + std::to_string(i));
        if (topo.cost[a][b] >= 0) die("duplicate link " + std::to_string(i));
        topo.cost[a][b] = topo.cost[b][a] = c;
        topo.adj[a].push_back(b);
        topo.adj[b].push_back(a);
    }

    g.buildIncidence();
    return prob;
}

void writeOutput(const std::string& path, const std::vector<int>& assign) {
    FILE* fp = std::fopen(path.c_str(), "w");
    if (!fp) { std::fprintf(stderr, "[writeOutput] cannot open %s\n", path.c_str()); std::exit(1); }

    // 先組成一個大字串再一次寫出，比逐行 fprintf 快
    std::string out;
    out.reserve(assign.size() * 4);
    char tmp[16];
    for (int f : assign) {
        int len = std::snprintf(tmp, sizeof(tmp), "%d\n", f);
        out.append(tmp, len);
    }
    std::fwrite(out.data(), 1, out.size(), fp);
    std::fclose(fp);
}
