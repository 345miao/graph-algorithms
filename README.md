
# 图论与算法实验项目

按程龚《图论与算法》（清华大学出版社）第 1–10 章组织，实现正文的 **33 段编号算法**。项目还包含花算法、连通度到最大流的归约、负权最短路、哈密尔顿判定，以及第 10.2 节的对偶建图和五色面染色。下表页码为书页。本 PDF 的第 1 书页对应 PDF 第 20 页。

## 快速运行

算法和命令行用 **C++17**。运行脚本和裁剪程序在 **Python 3.12.10** 下验证，使用标准库（裁剪脚本需要 Python 3.10+），默认调用 PATH 中的 **g++**。可设置环境变量 **CXX** 指向兼容 GNU 编译参数的 C++17 编译器。NetworkX 只用于可选对拍。编译产物写入 **build/**，裁剪后的独立 OJ 源码写入 **oj_submissions/**。验证编译器为 MSYS2 g++ 16.1.0（C++17）。

在本目录打开 PowerShell。

~~~powershell
.\run.ps1 build
.\run.ps1
.\run.ps1 test
~~~

下面运行 Dijkstra。最后一行是源点 0。点 4 不可达，点 3 可走 0→2→1→3，距离为 4。

~~~powershell
@"
5 5
0 1 5
0 2 1
2 1 2
1 3 1
2 3 8
0
"@ | .\run.ps1 run dijkstra --directed
~~~

~~~text
0 3 1 4 INF
-1 2 0 1 -1
-1 2 1 3 -1
~~~

Linux 或 macOS 可用 **sh run.sh build**、**sh run.sh test** 和 **sh run.sh run bfs < input.txt**。也可执行 **python lab.py** 或 **python3 lab.py**，子命令相同。Windows 下用 **Get-Content -LiteralPath input.txt | .\run.ps1 run bfs** 读文件。

## 输入与输出

- 第一行是 **n m**。接下来 m 行输入 **u v** 或 **u v w**。顶点编号为 0 到 n−1，边编号为 0 到 m−1，按输入顺序确定。支持重边的算法按边号区分平行边。颜色从 1 起编号。
- 默认无向。用 **--directed** 启用有向输入。**scc**、**condensation** 和三种最大流默认有向。表中标「权」的命令自动读第三列，其他命令可用 **--weighted** 读取边权。
- **dfs**、**bfs**、单源最短路、最近邻点和 Christofides 在边表后读一个源点或起点。三种最大流在边表后依次读源点和汇点，二者必须不同。
- 「集合」格式是先输出数量，再输出元素一行。「分组」格式是首行组数，每组一行 **数量 元素…**。空列表占一行。输出图时首行是 **n m**，每条边一行 **u v w**。
- **INF** 表示不可达。**-INF** 表示可经负环使距离任意小。前驱为 **−1** 表示无前驱。沿前驱反向走到源点即可还原路径。
- 边权和容量使用 **int64_t**。有限值及中间和的绝对值须小于 **INT64_MAX / 4**。Floyd 还要求单边权的绝对值小于该值除以 **max(1,n)**。加权花算法的正权上限为 **(INT64_MAX / 4) / (16(n+1))**，给对偶变量留出运算空间。无效输入报错并以状态码 2 退出。

## 对象与模块设计

以 `gta::Graph` 为核心图对象，保存边表及邻接表；每条弧通过边号关联原边，支持有向图、无向图以及重边、自环（具体算法有约束）。构造函数与 `insert` 检查数据范围。`Graph` 的结构成员采用公开访问，便于课程算法按邻接表直接遍历；这是一份教学用途的单机算法库，不采用复杂的继承体系。算法以 `const Graph&` 接收输入并按职责组织到独立头文件，返回有明确语义的结果结构体。

| 文件 | 责任 |
|---|---|
| `graph.hpp` | 图对象、边/弧、并查集 `DisjointSets`、DFS/BFS、连通分量、割点桥、欧拉迹 |
| `directed.hpp` | Tarjan 强连通、缩点、强连通定向、网络流及连通度 |
| `matching.hpp` | 无权二分图与一般图匹配 |
| `weighted_matching.hpp` | `WeightedBlossom` 带权花算法对象，封装对偶变量、缩花和增广状态 |
| `weighted.hpp` | 最短路、生成树、Hamilton、邮递员、TSP |
| `sets_color.hpp` | 独立集、覆盖集、支配集、边与点染色 |
| `planar.hpp`、`face_color.hpp` | DMP 平面嵌入、对偶图和面染色 |
| `io.hpp`、`main.cpp` | 统一输入输出与命令行分派 |
| `oj/submit.cpp` | OJ 输入输出适配，P1003 的 `GraphAlgorithms` 类组合一个 Graph 对象 |

`Traversal`、`Lowlink`、`Matching`、`Paths`、`SpanningForest`、`Trail`、`Route`、`FlowResult` 等结果结构保存算法输出和可校验的证书/前驱信息。

## 教材编号与命令

| 算法 · 书页 | 命令 | 输出和适用条件 |
| --- | --- | --- |
| 2.1 · 15 · DFS | **dfs** | 访问序、前驱、DFS 树深度各一行 |
| 2.2 · 19 · DFSCV | **cuts** | 割点列表、割边边号列表各一行 |
| 2.3 · 25 · BFS | **bfs** | 访问序、前驱、无权距离各一行。未访问距离为 −1 |
| 3.1 · 36 · DFSBpt | **bipartite** | **YES** 后跟两部编号 0/1，或 **NO** |
| 3.2 · 40 · Fleury | **fleury** | 欧拉迹格式，限无向 |
| 3.3 · 42 · Hierholzer | **hierholzer** | **YES** 后跟顶点序和边号序各一行，或 **NO**。支持有向、无向、自环和重边 |
| 4.1 · 49 · DFSBlk | **blocks** | 首行块数。每块输出「顶点数 边数」、顶点列表、边号列表三行。桥本身成块，无非环边的点单列，自环从块的边表中略去 |
| 5.1、5.2 · 60–61 · 匈牙利与 DFSAP | **hungarian** | 最大匹配的边号集合，限二分图 |
| 5.3–5.5 · 63–64 · Hopcroft–Karp、HKInit、HKBFS | **hopcroft-karp** | 最大匹配的边号集合，限二分图 |
| 6.1 · 74 · Dijkstra | **dijkstra**（权） | 距离、前驱、前驱边号各一行，要求非负权 |
| 6.2、6.3 · 78、80 · Prim、Kruskal | **prim**、**kruskal**（权） | **总权 树数**，下一行是森林边号。允许图不连通和负边权 |
| 6.4 · 84 · Edmonds–Johnson | **postman**（权） | 最优邮递回路总权、顶点序、边号序。原图须非空、无向、连通且权非负，重复走过的边保留原边号 |
| 6.5 · 87 · 最近邻点 | **nearest-neighbor**（权） | 总权和巡回顶点序。输入为非负权无向完全简单图 |
| 6.6 · 89 · Christofides–Serdyukov | **christofides**（权） | 总权和巡回顶点序。相同输入条件，满足三角不等式时有 3/2 近似界 |
| 7.1 · 99 · DFS 强连通定向 | **orientation** | **YES** 后按边号输出弧起止点，或 **NO**。成功条件为非空连通无向图且无桥 |
| 7.2、7.3 · 100–101 · Tarjan、DFSSCC | **scc** | 按缩点图拓扑序输出强连通分组 |
| 7.4 · 110 · Ford–Fulkerson | **ford-fulkerson**（权） | 最大流值、按边号排列的流量、最小割源侧顶点，各一行。容量为非负整数 |
| 8.1 · 118 · 最小边覆盖 | **edge-cover** | 最小边覆盖边号集合。有孤立点时输出 **NO**。自环可覆盖自身 |
| 8.2 · 120 · 极大边独立集 | **maximal-matching** | 按输入边序贪心，输出匹配边号集合，跳过自环 |
| 8.3 · 126 · 动态最小度贪心 | **independent-set** | 极大点独立集，输出顶点集合，限无向简单图 |
| 8.4 · 129 · 极大匹配端点 | **vertex-cover** | 点覆盖顶点集合，限无向简单图，保证大小至多是最优的 2 倍 |
| 8.5 · 130 · 动态最大度贪心 | **dominating-set** | 点支配顶点集合，限无向简单图。每步删除已选点及其剩余邻点 |
| 9.1 · 136 · DCEC | **bipartite-edge-color** | 先输出颜色数，再按边号输出颜色。二分图恰用最大度 Δ 种颜色，支持重边 |
| 9.2 · 137 · MDMatching | **max-degree-matching** | 饱和所有最大度顶点的匹配边号集合，限二分图。空边集输出空匹配 |
| 9.3 · 138 · EulerPartition | **euler-partition** | 首行迹数。每条迹输出顶点序和边号序两行，限无向 |
| 9.4 · 140 · Misra–Gries | **edge-color** | 颜色数、各边颜色各一行。无向简单图保证至多 Δ+1 种 |
| 9.5 · 147 · 度降序贪心 | **vertex-color** | 颜色数、各点颜色各一行。无向简单图保证至多 Δ+1 种 |
| 10.1 · 155 · DMP | **planar** | **YES** 或 **NO**。成功时接着输出非平凡块数，每块以分组格式输出其面边界顶点序。对重边、自环先取底层简单图 |

### 补充命令与技术选择

| 位置 | 命令 | 使用说明 |
| --- | --- | --- |
| 1.2–1.4 · 图表示和图运算 | **matrix**、**adjacency**、**delete-edges**、**delete-vertices**、**vertex-induced**、**edge-induced** | 矩阵条目为邻接重数，无向自环在对角线计 2。邻接表每点一行 **邻点:边号**。删除和导出命令在边表后读 **k id₁ … idₖ**。点集合变化后按旧点号依序重新编号 |
| 1.4 · 集合运算 | **complement**、**intersection**、**union**、**disjoint-union**、**join**、**difference**、**xor** | 补只读一张图。其余再读第二张图的 **n m** 与边表。交、并、差和异或按相同点号识别公共顶点，允许两个图的阶不同，生成的边权为 1。不交并和联给第二张图的点号加上第一张图的阶。联只接受无向简单图 |
| 2.1、7.3 · 连通与缩点 | **components**、**condensation** | 输出无向连通或有向弱连通分组。缩点命令先输出各点所属组号，再输出无重弧的缩点图 |
| 3.1.2、3.4.2 · 树、森林和哈密尔顿 | **tree**、**forest**、**hamilton-path**、**hamilton-cycle** | 树和森林输出 **YES/NO**。哈密尔顿实现为精确子集 DP，上限 22 点，存在时 **YES** 后输出点序。圈重复首点，单点自环和两点之间两条不同的边也可组成圈 |
| 4.2.2 · 连通度归约 | **edge-blocks**、**vertex-connectivity**、**edge-connectivity** | 删去全部桥得到边双分组。点连通度拆点建网，边连通度用单位容量最大流。非连通或阶小于 2 时连通度为 0。完全图的点连通度为 n−1 |
| 5.1.2、5.2 · 一般图匹配 | **blossom**、**perfect-matching** | Edmonds 花算法给出最大匹配边号集合。完美匹配先输出 **YES/NO**，成功时继续输出边号集合 |
| 6.1.2 · 负权和全源距离 | **bellman-ford**、**floyd-warshall**、**johnson**（权） | Bellman–Ford 格式同 Dijkstra，标记受负环影响的点。后两者输出距离矩阵。Johnson 面向稀疏图，要求整张图无负环 |
| 6.3.2、6.4.2 · 加权完美匹配子问题 | **weighted-matching**（权） | 原始–对偶加权带花树，输出 **总权 边数** 与边号列表。允许无向重边，自环和非正权边可略去。邮递员和 Christofides 将偶数点完全图的边权转换后求最小权完美匹配 |
| 7.5.2 · 最大流变体 | **edmonds-karp**、**dinic**（权） | 同 Ford–Fulkerson 的输入输出，分别使用最短增广路和分层阻塞流 |
| 10.2 · 对偶图与面染色 | **planar-dual**、**face-color** | 输入无向简单图。不可平面时输出 **NO**。对偶图每条边与同号原边对应，外部面编号 0，桥对应自环。面染色命令先输出颜色数，再按面号输出颜色，最多 5 色 |

5.2、5.4、5.5 和 7.3 作为主算法的子过程运行。项目覆盖正文给出步骤、伪代码或直接归约的算法。课外阅读仅列论文的其他实现，例如线性平面判定和四色构造，属于各自论文的范围。

几个运行规模要点：

- 遍历、割点桥、双连通块、Tarjan SCC、Hierholzer 和欧拉划分以邻接表线性扫描。Fleury 每步重算剩余图的桥，适合小图观察选边。堆版 Dijkstra 和 Prim 维护候选边或距离，Kruskal 对边排序后使用并查集。
- Hopcroft–Karp 按最短增广路分层。一般花算法和加权花算法的最坏时间上界分别为 **O(n³+nm)** 和 **O(n³)**。加权花的稠密表用 **O(n²)** 空间。邮递员和 Christofides 的匹配阶段以奇点数为 n。
- Floyd 用 **O(n³)** 时间和 **O(n²)** 空间。Johnson 做一次 Bellman–Ford 和 n 次堆版 Dijkstra，并保存距离矩阵。DFS 版 Ford–Fulkerson 的轮数受最大流值影响。
- DMP 每嵌入一条耳路径就重建片段与候选面集合。重复扫描的耗时取决于块大小和面结构。遇到大块时可把运行时间纳入 OJ 检查。

## 验证正确性

### 1. 跑自动检查

~~~powershell
.\run.ps1 test
.\run.ps1 test --networkx
~~~

第二条需要本地可导入 NetworkX，可用 **python -m pip install networkx** 安装。随机测试使用固定种子。

| 测试 | 检查内容 |
| --- | --- |
| 33,867 张 1–6 点无向简单图 | 删点和删边验证割点、桥。穷举验证二分性及最大匹配。检查边染色、最小边覆盖、平面嵌入和对偶证书。对至多 5 点的图另穷举欧拉迹、哈密尔顿性和连通度 |
| 400 张随机网络 | 枚举源汇割验证最大流，核对容量、流守恒和割容量。最短路互相对拍，利用可达性检查 SCC 与缩点拓扑序 |
| 300 张随机二分多重图和 300 个度量 TSP 实例 | 逐边检查欧拉划分与 Δ 边染色。穷举最优 TSP 检查 3/2 近似界。小规模邮递员实例用 **(当前位置, 已走边集合)** 状态图求精确最优作对照 |
| 4,000 组加权匹配 | 覆盖同权、负权、重边和奇数阶，对照枚举配对的最优权。另用 32 个奇点的星形图验证邮递员回路 |
| 全部命令行入口 | 冒烟用例检查参数、读写格式和无效输入 |
| 1,753 张 DMP 对拍图 | 用 NetworkX 独立判定，包括 Graph Atlas、随机图和随机三角剖分，打乱点编号和边序 |

### 2. 手动检查输出证书

- **欧拉迹**。每个边号恰好使用一次，边号应连接相邻输出顶点。有向时还要核对方向。
- **最短路**。沿前驱边回到源点并累加权值，应等于输出距离。所有可达点发出的弧都应满足 **d[v] ≤ d[u] + w**。含负环时检查哪些点能从负环到达。
- **最小生成树**。分量内部无圈且保持连通。对任一未选边，用它替换树上连接其两端路径中的最重边，权值不能下降。可以用 Prim 与 Kruskal 对拍总权。
- **最大流**。输出最小割的源侧必须含源、排除汇。从源侧指向另一侧的原弧容量之和应等于流值，再逐顶点核对流量守恒。
- **平面嵌入与面染色**。非平凡块的每条边应在面边界出现两次且方向相反，满足 **V−E+F=2**。对偶图中相邻的不同面颜色必须不同。
- 多解题比较合法性与目标值。相同最优值可能对应不同的生成树、匹配、欧拉迹或染色。

### 3. 生成 OJ 提交代码

`oj_all.cpp` 是 OJ 适配器及其依赖模块的合并版，顶部的 OJ 和 PROBLEM 宏选择题目。完整教材算法（包括暂未适配 OJ 的面染色等）保留在 src/ 中。若修改头文件，可先运行 `python lab.py oj-universal` 重新合并。推荐使用裁剪版，避免整份代码超出 OJ 长度限制。

~~~shell
python trim_oj.py --list
python trim_oj.py LUOGU P3376 --verify
python trim_oj.py LIBRARY_CHECKER scc --verify
python trim_oj.py HYDRO P1005
python trim_oj.py UVA 10296
python trim_oj.py
python trim_oj.py --verify
~~~

不带 OJ 与题号时生成全部 26 份独立 C++17 文件；加 --verify 会编译并检查本地题目样例。裁剪程序读取当前 oj_all.cpp，选择题目条件编译分支，提取命名空间声明，根据标识符递归求依赖闭包，保留被引用的函数、类型、常量和完整类。输出以 OJ_题号.cpp 命名，存入 oj_submissions/；无需额外包含本地头文件。裁剪器针对本项目声明格式设计，不是通用 C++ 解析器；可能保留少量保守依赖。Python 标准库即可运行，验证时需可用 g++。

Hydro P1003 应选择 C++17 类接口，其余题按各站题面选择普通 C++17。OJ 通过只是针对该题输入的经验验证，不等于所有函数、分支都已验证。提交目录内已重新执行完整测试和全部 26 份裁剪版的编译/接口检查，均通过。所有裁剪文件与原先评测所用对应文件逐字节一致。

## 目录

| 位置 | 作用 |
| --- | --- |
| [src/](src/) | C++ 图结构、算法头文件及命令行入口 |
| [oj/submit.cpp](oj/submit.cpp) | 各题的读写适配器，调用同一套 C++ 实现 |
| [tests/](tests/) | C++ 穷举、命令行测试和可选 NetworkX 对拍 |
| [lab.py](lab.py) · [run.ps1](run.ps1) · [run.sh](run.sh) | 编译、运行、验证和合并 |
| [trim_oj.py](trim_oj.py) | 从合并源码生成独立裁剪文件 |
| [oj_all.cpp](oj_all.cpp) · [oj_submissions/](oj_submissions/) | 原始合并 OJ 源码和 26 份依赖裁剪版 |

加权匹配采用 Edmonds 的原始–对偶和奇圈收缩方法。可参照原论文和后续复杂度分析。 [Edmonds 1965](https://doi.org/10.6028/jres.069B.013) · [Galil、Micali 与 Gabow 1986](https://web.eecs.umich.edu/~pettie/matching/Galil-Micali-Gabow-EVlogV-Matching.pdf)


## 在线评测记录（截至 2026-12-26）

26 个裁剪目标中，22 个已有当前源码的在线通过证据：Library Checker 9、洛谷 8、Hydro 5。另 3 道 Hydro 题历史记录已隐藏、不能核验当前源码，UVa 尚未在线提交。

| 文件 | 状态 | 评测记录 | 耗时 | 内存 |
|---|---|---|---|---|
| [HYDRO_P1003.cpp](oj_submissions/HYDRO_P1003.cpp) | 历史 AC，详情隐藏 | [记录](https://hydro.ac/d/NJU_GA_2026/record/6aa2536399d445516b3bc3b3) | — | — |
| [HYDRO_P1005.cpp](oj_submissions/HYDRO_P1005.cpp) | AC（当前裁剪版） | [记录](https://hydro.ac/d/NJU_GA_2026/record/6b2e927df8ee53309a11a892) | 4478ms | 148.4 MiB |
| [HYDRO_P1006.cpp](oj_submissions/HYDRO_P1006.cpp) | AC（当前裁剪版） | [记录](https://hydro.ac/d/NJU_GA_2026/record/6b2e9299ddfad7d12ae10463) | 1197ms | 44.6 MiB |
| [HYDRO_P1007.cpp](oj_submissions/HYDRO_P1007.cpp) | 历史 AC，详情隐藏 | [记录](https://hydro.ac/d/NJU_GA_2026/record/6ad0752f4bb6ff603abe378a) | — | — |
| [HYDRO_P1008.cpp](oj_submissions/HYDRO_P1008.cpp) | 历史 AC，详情隐藏 | [记录](https://hydro.ac/d/NJU_GA_2026/record/6ad0786843f33e03bcb1be1b) | — | — |
| [HYDRO_P1010.cpp](oj_submissions/HYDRO_P1010.cpp) | AC（当前裁剪版） | [记录](https://hydro.ac/d/NJU_GA_2026/record/6b2e92ba60ff234d0de3b1c1) | 1173ms | 19.5 MiB |
| [HYDRO_P1013.cpp](oj_submissions/HYDRO_P1013.cpp) | AC（当前裁剪版） | [记录](https://hydro.ac/d/NJU_GA_2026/record/6b2e92e260ff234d0de3b208) | 287ms | 1.1 MiB |
| [HYDRO_P1015.cpp](oj_submissions/HYDRO_P1015.cpp) | AC（当前裁剪版） | [记录](https://hydro.ac/d/NJU_GA_2026/record/6b2e930160ff234d0de3b23a) | 1763ms | 2.5 MiB |
| [LIBRARY_CHECKER_biconnected_components.cpp](oj_submissions/LIBRARY_CHECKER_biconnected_components.cpp) | AC（当前裁剪版） | [记录](https://judge.yosupo.jp/submission/427105) | 406 ms | 131.57 Mib |
| [LIBRARY_CHECKER_bipartite_edge_coloring.cpp](oj_submissions/LIBRARY_CHECKER_bipartite_edge_coloring.cpp) | AC（当前裁剪版） | [记录](https://judge.yosupo.jp/submission/427104) | 488 ms | 135.25 Mib |
| [LIBRARY_CHECKER_eulerian_trail_directed.cpp](oj_submissions/LIBRARY_CHECKER_eulerian_trail_directed.cpp) | AC（当前裁剪版） | [记录](https://judge.yosupo.jp/submission/427103) | 64 ms | 18.09 Mib |
| [LIBRARY_CHECKER_eulerian_trail_undirected.cpp](oj_submissions/LIBRARY_CHECKER_eulerian_trail_undirected.cpp) | AC（当前裁剪版） | [记录](https://judge.yosupo.jp/submission/427102) | 77 ms | 19.48 Mib |
| [LIBRARY_CHECKER_general_matching.cpp](oj_submissions/LIBRARY_CHECKER_general_matching.cpp) | AC（当前裁剪版） | [记录](https://judge.yosupo.jp/submission/427100) | 7 ms | 3.38 Mib |
| [LIBRARY_CHECKER_general_weighted_matching.cpp](oj_submissions/LIBRARY_CHECKER_general_weighted_matching.cpp) | AC（当前裁剪版） | [记录](https://judge.yosupo.jp/submission/427101) | 313 ms | 22.05 Mib |
| [LIBRARY_CHECKER_minimum_spanning_tree.cpp](oj_submissions/LIBRARY_CHECKER_minimum_spanning_tree.cpp) | AC（当前裁剪版） | [记录](https://judge.yosupo.jp/submission/427107) | 239 ms | 48.61 Mib |
| [LIBRARY_CHECKER_scc.cpp](oj_submissions/LIBRARY_CHECKER_scc.cpp) | AC（当前裁剪版） | [记录](https://judge.yosupo.jp/submission/427098) | 233 ms | 63.11 Mib |
| [LIBRARY_CHECKER_two_edge_connected_components.cpp](oj_submissions/LIBRARY_CHECKER_two_edge_connected_components.cpp) | AC（当前裁剪版） | [记录](https://judge.yosupo.jp/submission/427106) | 93 ms | 25.93 Mib |
| [LUOGU_P3366.cpp](oj_submissions/LUOGU_P3366.cpp) | AC（当前裁剪版） | [记录](https://www.luogu.com.cn/record/317177781) | 221ms | 9.96MB |
| [LUOGU_P3376.cpp](oj_submissions/LUOGU_P3376.cpp) | AC（当前裁剪版） | [记录](https://www.luogu.com.cn/record/317177892) | 69ms | 1.25MB |
| [LUOGU_P3386.cpp](oj_submissions/LUOGU_P3386.cpp) | AC（当前裁剪版） | [记录](https://www.luogu.com.cn/record/317178346) | 65ms | 2.80MB |
| [LUOGU_P3388.cpp](oj_submissions/LUOGU_P3388.cpp) | AC（当前裁剪版） | [记录](https://www.luogu.com.cn/record/317178124) | 170ms | 5.93MB |
| [LUOGU_P4779.cpp](oj_submissions/LUOGU_P4779.cpp) | AC（当前裁剪版） | [记录](https://www.luogu.com.cn/record/317178134) | 484ms | 14.24MB |
| [LUOGU_P5905.cpp](oj_submissions/LUOGU_P5905.cpp) | AC（当前裁剪版） | [记录](https://www.luogu.com.cn/record/317178302) | 3.21s | 70.21MB |
| [LUOGU_P8435.cpp](oj_submissions/LUOGU_P8435.cpp) | AC（当前裁剪版） | [记录](https://www.luogu.com.cn/record/317178254) | 4.36s | 148.30MB |
| [LUOGU_P8436.cpp](oj_submissions/LUOGU_P8436.cpp) | AC（当前裁剪版） | [记录](https://www.luogu.com.cn/record/317178256) | 4.51s | 128.46MB |
| [UVA_10296.cpp](oj_submissions/UVA_10296.cpp) | 待在线验证 | — | — | — |
