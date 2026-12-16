// initial.cpp — 貪婪法產生合法初始解
//
// 整體想法：依序一個一個放節點，每次只在「目前合法」的 FPGA 裡挑成本增加最少的。
// 放了就不回頭；卡住（某個節點沒有任何合法的 FPGA）就整個重來，換一個順序。
//
// 「部分解」的計算規則（只看已經放好的節點）：
//   - 一條超邊的 source 還沒放 → 這條邊暫時不算成本、不用腳位、不檢查 link。
//   - source 已放 → R(e) = 已放好的 sink 所在、且不是 src 所在的 FPGA（去重）。
//       成本 = w × Σ cost(src, f)，f ∈ R(e)
//       腳位 = R(e) 非空時，src 所在 FPGA 和 R(e) 每顆各用 w。
// 這些量在放置過程中只會增加、不會減少，所以「部分解合法」是「最後合法」的必要條件，
// 每一步只要檢查部分解就不會提早犯錯。

#include "initial.h"

#include <algorithm>
#include <array>
#include <vector>

namespace {

// 放置過程中的所有狀態
struct State {
    const Hypergraph& g;
    const Topology& topo;

    std::vector<int> assign;                     // assign[v]，-1 表示還沒放
    std::vector<std::array<long long, 2>> used;  // used[f][t]：已用容量
    std::vector<long long> ioUsed;               // ioUsed[f]：已用腳位（依上面的規則）

    std::vector<int> mark;                       // 長度 K，時間戳去重用
    int stamp = 0;                               // 每次需要新的去重時 ++stamp

    State(const Hypergraph& g_, const Topology& t_) : g(g_), topo(t_) { reset(); }

    void reset() {
        assign.assign(g.n, -1);
        used.assign(topo.K, {0, 0});
        ioUsed.assign(topo.K, 0);
        mark.assign(topo.K, -1);
        stamp = 0;
    }
};

// -----------------------------------------------------------------------------
// 共用小工具：算出一條超邊在部分解中的狀態
//
// 假設「節點 extraNode 放在 extraF」（extraNode = -1 表示不做假設，只看目前狀態），
// 回傳：
//   srcF  = source 所在的 FPGA；source 還沒放就是 -1
//   recv  = R(e)：已放好的 sink 所在、且 != srcF 的 FPGA（去重）；srcF == -1 時為空
//
// 有了它，連結、腳位、成本都可以用「放之前」和「放之後」兩次呼叫的差來算。
// 提示：用 st.mark / ++st.stamp 去重；某節點的位置 =
//       (u == extraNode ? extraF : st.assign[u])，-1 表示還沒放，跳過。
// -----------------------------------------------------------------------------
void edgeState(State& st, int e, int extraNode, int extraF,
               int& srcF, std::vector<int>& recv) {
    // TODO
    (void)st; (void)e; (void)extraNode; (void)extraF;
    srcF = -1;
    recv.clear();
}

// -----------------------------------------------------------------------------
// 檢查 1：容量
// 把 v 放進 f 之後，type 1 和 type 2 都不能超過 f 的容量。
// 提示：st.used[f][t] + g.nodeRes[v][t] <= topo.fpga[f].cap[t]
// -----------------------------------------------------------------------------
bool fitsCapacity(const State& st, int v, int f) {
    // TODO
    (void)st; (void)v; (void)f;
    return false;
}

// -----------------------------------------------------------------------------
// 檢查 2：link
// 對 v 相連的每條超邊（g.srcOf[v] 和 g.sinkOf[v]），
// 用 edgeState(..., v, f, ...) 算出「放之後」的 srcF 和 recv，
// 若 srcF != -1，recv 裡每顆 FPGA 都必須和 srcF 有 link（topo.reachable）。
// -----------------------------------------------------------------------------
bool linkOK(State& st, int v, int f) {
    // TODO
    (void)st; (void)v; (void)f;
    return false;
}

// -----------------------------------------------------------------------------
// 檢查 3：I/O
// 對 v 相連的每條超邊，算出「放之前」和「放之後」每顆 FPGA 的腳位用量差，
// 累加到一個暫存的 delta 陣列（或 map），最後確認
//   st.ioUsed[x] + delta[x] <= topo.fpga[x].io   對所有被影響的 x
// 注意：被影響的不只是 f，source 或其他 sink 所在的 FPGA 也可能多用腳位。
// -----------------------------------------------------------------------------
bool ioOK(State& st, int v, int f) {
    // TODO
    (void)st; (void)v; (void)f;
    return false;
}

// -----------------------------------------------------------------------------
// 成本：把 v 放進 f，部分解的 TLC 增加多少
// 對 v 相連的每條超邊：放之後的成本 − 放之前的成本，全部加總。
// -----------------------------------------------------------------------------
long long costDelta(State& st, int v, int f) {
    // TODO
    (void)st; (void)v; (void)f;
    return 0;
}

// -----------------------------------------------------------------------------
// 真的把 v 放進 f，更新 assign、used、ioUsed。
// 提示：ioUsed 的更新方式和 ioOK 裡算 delta 一樣——
//       先對相連超邊扣掉「放之前」的腳位，設定 assign[v] = f，再加上「放之後」的腳位。
// -----------------------------------------------------------------------------
void place(State& st, int v, int f) {
    // TODO
    (void)st; (void)v; (void)f;
}

// -----------------------------------------------------------------------------
// 放置順序：BFS
//   1. 從還沒排進順序、度數最高的節點開始（度數 = srcOf[v].size() + sinkOf[v].size()）
//   2. 沿著超邊把鄰居放進佇列（v 是 src 就加 sinks，v 是 sink 就加 src 和其他 sinks）
//   3. 佇列空了就再挑剩下度數最高的，直到所有節點都排進去
// 用 rng 打亂：例如在度數相近的節點裡隨機挑起點，或打亂鄰居加入佇列的順序，
// 讓每次重試的順序不一樣。
// 在粗圖上用時，可以考慮讓大包裹（nodeRes 總和大）優先。
// 注意：高扇出的超邊（sink 很多）展開鄰居會很慢，可以跳過 sink 數太多的邊。
// -----------------------------------------------------------------------------
std::vector<int> buildOrder(const Hypergraph& g, std::mt19937& rng) {
    // TODO（暫時先回傳 0..n-1，讓程式能跑）
    (void)rng;
    std::vector<int> order(g.n);
    for (int v = 0; v < g.n; ++v) order[v] = v;
    return order;
}

// -----------------------------------------------------------------------------
// 為 v 挑 FPGA：在所有合法的 f 裡，挑 costDelta 最小的。
// 平手時建議選剩餘容量較多（或 link 較多）的，避免一直往同一顆塞到滿。
// 都不合法就回傳 -1。
// 檢查順序建議：fitsCapacity（最便宜）→ linkOK → ioOK → costDelta。
// K 很大時，可以只試「鄰居已在的 FPGA 和它們的 topo.adj」加上「還沒用過的 FPGA」。
// -----------------------------------------------------------------------------
int chooseFpga(State& st, int v, std::mt19937& rng) {
    // TODO
    (void)st; (void)v; (void)rng;
    return -1;
}

}  // namespace

// =============================================================================
// 主流程（已寫好）：重試 maxTries 次，每次換一個順序
// =============================================================================
bool greedyInitial(const Hypergraph& g, const Topology& topo,
                   std::mt19937& rng, int maxTries, std::vector<int>& out) {
    State st(g, topo);

    for (int attempt = 0; attempt < maxTries; ++attempt) {
        st.reset();
        std::vector<int> order = buildOrder(g, rng);

        bool ok = true;
        for (int v : order) {
            int f = chooseFpga(st, v, rng);
            if (f < 0) { ok = false; break; }   // 卡住：這次失敗
            place(st, v, f);
        }

        if (ok) {
            out = st.assign;
            return true;
        }
    }
    return false;
}
