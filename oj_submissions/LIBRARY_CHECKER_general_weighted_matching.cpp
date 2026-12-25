#define GTA_OJ 2009
#include <algorithm>
#include <cstdint>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <queue>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace gta {
using Weight = std::int64_t;

constexpr Weight inf = std::numeric_limits<Weight>::max() / 4;

inline void require(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}

inline Weight add(Weight a, Weight b) {
    if (a == inf || b == inf) return inf;
    if (a <= -inf || b <= -inf || a + b >= inf || a + b <= -inf)
        throw std::overflow_error("weight calculation exceeds supported range");
    return a + b;
}

struct Edge { int u, v; Weight w; };

struct Arc { int to, id; };

struct Graph {
    int n;
    bool directed;
    std::vector<Edge> edges;
    std::vector<std::vector<Arc>> adj;

    explicit Graph(int vertices, bool is_directed = false)
        : n(vertices), directed(is_directed) {
        require(n >= 0, "negative vertex count");
        adj.resize(n);
    }

    void vertex(int u) const { require(0 <= u && u < n, "vertex out of range"); }
    int size() const { return static_cast<int>(edges.size()); }

    void insert(int u, int v, Weight w = 1) {
        vertex(u);
        vertex(v);
        require(-inf < w && w < inf, "weight out of range");
        require(edges.size() < static_cast<std::size_t>(std::numeric_limits<int>::max()),
                "too many edges");
        int id = size();
        edges.push_back({u, v, w});
        adj[u].push_back({v, id});
        if (!directed) adj[v].push_back({u, id});
    }

    void undirected() const { require(!directed, "requires an undirected graph"); }
    void simple() const {
        std::set<std::pair<int, int>> seen;
        for (auto [u, v, w] : edges) {
            if (!directed && u > v) std::swap(u, v);
            require(u != v && seen.emplace(u, v).second, "requires a simple graph");
        }
    }

    Graph underlying() const {
        Graph result(n);
        for (auto [u, v, w] : edges) result.insert(u, v, w);
        return result;
    }
};

inline Graph read_graph(std::istream& input, int n, int m, bool directed,
                        bool weighted = false, int base = 0) {
    require(m >= 0, "negative edge count");
    Graph g(n, directed);
    g.edges.reserve(m);
    for (int i = 0; i < m; ++i) {
        int u, v;
        Weight w = 1;
        require(static_cast<bool>(input >> u >> v), "missing edge endpoints");
        if (weighted) require(static_cast<bool>(input >> w), "missing edge weight or capacity");
        require(u >= base && v >= base, "vertex out of range");
        g.insert(u - base, v - base, w);
    }
    return g;
}

class WeightedBlossom {
    struct Link { int source = 0, target = 0; Weight weight = 0; };
    enum Label { unseen = -1, outer, inner };

    int n, last;
    std::vector<std::vector<Link>> link;
    std::vector<std::vector<int>> ring, member;
    std::vector<Weight> dual;
    std::vector<int> top, mate, parent, best, mark;
    std::vector<Label> label;
    std::queue<int> queue;
    int timestamp = 0;

    Weight slack(const Link& e) const {
        return dual[e.source] + dual[e.target] - 2 * e.weight;
    }

    void offer(int vertex, int node) {
        if (best[node] == 0 || slack(link[vertex][node]) < slack(link[best[node]][node]))
            best[node] = vertex;
    }

    void refresh(int node) {
        best[node] = 0;
        for (int v = 1; v <= n; ++v)
            if (link[v][node].weight && top[v] != node && label[top[v]] == outer)
                offer(v, node);
    }

    void enqueue(int node) {
        if (node <= n) queue.push(node);
        else for (int child : ring[node]) enqueue(child);
    }

    void set_top(int node, int ancestor) {
        top[node] = ancestor;
        if (node > n) for (int child : ring[node]) set_top(child, ancestor);
    }

    int even_position(int node, int child) {
        auto& cycle = ring[node];
        int index = static_cast<int>(std::find(cycle.begin(), cycle.end(), child) - cycle.begin());
        if (!(index % 2)) return index;
        std::reverse(cycle.begin() + 1, cycle.end());
        return static_cast<int>(cycle.size()) - index;
    }

    // Set the match across the specified edge, exposing its endpoint inside odd cycles.
    void assign_mate(int node, int destination) {
        const auto e = link[node][destination];
        mate[node] = e.target;
        if (node <= n) return;
        int child = member[node][e.source];
        int position = even_position(node, child);
        auto& cycle = ring[node];
        for (int i = 0; i < position; ++i)
            assign_mate(cycle[i], cycle[i ^ 1]);
        assign_mate(child, destination);
        std::rotate(cycle.begin(), cycle.begin() + position, cycle.end());
    }

    void flip_toward_root(int u, int v) {
        while (true) {
            int former = top[mate[u]];
            assign_mate(u, v);
            if (!former) return;
            int above = top[parent[former]];
            assign_mate(former, above);
            u = above;
            v = former;
        }
    }

    int shared_base(int u, int v) {
        ++timestamp;
        while (u || v) {
            if (u) {
                if (mark[u] == timestamp) return u;
                mark[u] = timestamp;
                u = top[mate[u]];
                if (u) u = top[parent[u]];
            }
            std::swap(u, v);
        }
        return 0;
    }

    void contract(int u, int base, int v) {
        int b = n + 1;
        while (b <= last && top[b]) ++b;
        last = std::max(last, b);
        dual[b] = 0;
        label[b] = outer;
        mate[b] = mate[base];
        ring[b] = {base};
        auto append_branch = [&](int node) {
            while (node != base) {
                int paired = top[mate[node]];
                ring[b].push_back(node);
                ring[b].push_back(paired);
                enqueue(paired);
                node = top[parent[paired]];
            }
        };
        append_branch(u);
        std::reverse(ring[b].begin() + 1, ring[b].end());
        append_branch(v);
        set_top(b, b);

        for (int x = 1; x <= last; ++x) link[b][x] = link[x][b] = {};
        std::fill(member[b].begin(), member[b].end(), 0);
        for (int child : ring[b]) {
            for (int x = 1; x <= last; ++x) {
                auto e = link[child][x];
                if (!e.weight || (link[b][x].weight && slack(link[b][x]) <= slack(e))) continue;
                link[b][x] = e;
                link[x][b] = link[x][child];
            }
            for (int x = 1; x <= n; ++x)
                if (member[child][x]) member[b][x] = child;
        }
        refresh(b);
    }

    void expand(int b) {
        auto& cycle = ring[b];
        for (int child : cycle) set_top(child, child);
        int entry = member[b][link[b][parent[b]].source];
        int position = even_position(b, entry);
        for (int i = 0; i < position; i += 2) {
            int odd = cycle[i], even = cycle[i + 1];
            parent[odd] = link[even][odd].source;
            label[odd] = inner;
            label[even] = outer;
            best[odd] = 0;
            refresh(even);
            enqueue(even);
        }
        label[entry] = inner;
        parent[entry] = parent[b];
        for (int i = position + 1; i < static_cast<int>(cycle.size()); ++i) {
            label[cycle[i]] = unseen;
            refresh(cycle[i]);
        }
        top[b] = 0;
    }

    bool handle_tight(const Link& e) {
        int u = top[e.source], v = top[e.target];
        if (label[v] == unseen) {
            parent[v] = e.source;
            label[v] = inner;
            int paired = top[mate[v]];
            best[v] = best[paired] = 0;
            label[paired] = outer;
            enqueue(paired);
        } else if (label[v] == outer) {
            int base = shared_base(u, v);
            if (base) contract(u, base, v);
            else {
                flip_toward_root(u, v);
                flip_toward_root(v, u);
                return true;
            }
        }
        return false;
    }

    bool augment_once() {
        std::fill(label.begin(), label.end(), unseen);
        std::fill(best.begin(), best.end(), 0);
        queue = {};
        for (int u = 1; u <= last; ++u) {
            if (top[u] != u || mate[u]) continue;
            parent[u] = 0;
            label[u] = outer;
            enqueue(u);
        }
        if (queue.empty()) return false;

        while (true) {
            while (!queue.empty()) {
                int u = queue.front();
                queue.pop();
                if (label[top[u]] != outer) continue;
                for (int v = 1; v <= n; ++v) {
                    const auto e = link[u][v];
                    if (!e.weight || top[u] == top[v]) continue;
                    if (slack(e) == 0) {
                        if (handle_tight(e)) return true;
                    } else offer(u, top[v]);
                }
            }

            // A dual step makes an edge tight, expands an inner blossom, or
            // gives a free leaf a zero dual, which certifies optimal weight.
            Weight change = inf;
            for (int b = n + 1; b <= last; ++b)
                if (top[b] == b && label[b] == inner) change = std::min(change, dual[b] / 2);
            for (int x = 1; x <= last; ++x) {
                if (top[x] != x || !best[x]) continue;
                Weight gap = slack(link[best[x]][x]);
                if (label[x] == unseen) change = std::min(change, gap);
                if (label[x] == outer) change = std::min(change, gap / 2);
            }
            for (int u = 1; u <= n; ++u) {
                if (label[top[u]] == outer) {
                    if (dual[u] <= change) return false;
                    dual[u] -= change;
                } else if (label[top[u]] == inner) dual[u] += change;
            }
            for (int b = n + 1; b <= last; ++b) {
                if (top[b] != b) continue;
                if (label[b] == outer) dual[b] += 2 * change;
                if (label[b] == inner) dual[b] -= 2 * change;
            }

            for (int x = 1; x <= last; ++x)
                if (top[x] == x && best[x] && top[best[x]] != x &&
                    slack(link[best[x]][x]) == 0 && handle_tight(link[best[x]][x]))
                    return true;
            for (int b = n + 1; b <= last; ++b)
                if (top[b] == b && label[b] == inner && dual[b] == 0) expand(b);
        }
    }

    static int table_size(const Graph& g) {
        g.undirected();
        require(g.n < std::numeric_limits<int>::max() / 2, "too many weighted matching vertices");
        Weight limit = inf / (16 * (static_cast<Weight>(g.n) + 1));
        for (auto e : g.edges)
            require(e.w <= limit, "edge weight exceeds weighted blossom numeric range");
        return 2 * g.n + 1;
    }

public:
    explicit WeightedBlossom(const Graph& g)
        : n(g.n), last(n), link(table_size(g), std::vector<Link>(2LL * n + 1)),
          ring(link.size()), member(link.size(), std::vector<int>(n + 1)),
          dual(link.size()), top(link.size()), mate(link.size()), parent(link.size()),
          best(link.size()), mark(link.size()), label(link.size(), unseen) {
        Weight maximum = 0;
        for (auto [u, v, w] : g.edges) {
            if (u == v || w <= link[u+1][v+1].weight) continue;
            ++u;
            ++v;
            link[u][v] = {u, v, w};
            link[v][u] = {v, u, w};
            maximum = std::max(maximum, w);
        }
        for (int u = 1; u <= n; ++u) {
            dual[u] = maximum;
            top[u] = member[u][u] = u;
        }
    }

    std::vector<int> solve() {
        while (augment_once()) {}
        std::vector<int> result(n);
        for (int u = 1; u <= n; ++u) result[u - 1] = mate[u] - 1;
        return result;
    }
};

struct WeightedMatching {
    Weight weight = 0;
    std::vector<int> edges;
};

inline WeightedMatching weighted_blossom(const Graph& g) {
    auto mate = WeightedBlossom(g).solve();
    std::vector<int> chosen(g.n, -1);
    for (int id = 0; id < g.size(); ++id) {
        auto [u, v, w] = g.edges[id];
        if (mate[u] == v && (chosen[u] == -1 || w > g.edges[chosen[u]].w))
            chosen[u] = chosen[v] = id;
    }
    WeightedMatching result;
    for (int u = 0; u < g.n; ++u) {
        if (mate[u] <= u) continue;
        int id = chosen[u];
        result.edges.push_back(id);
        result.weight = add(result.weight, g.edges[id].w);
    }
    return result;
}
} // namespace gta

using namespace gta;
using std::cin;
using std::cout;

Graph graph_case(bool directed = false, bool weighted = false, int base = 1) {
    int n, m;
    cin >> n >> m;
    return read_graph(cin, n, m, directed, weighted, base);
}



int main() {
    std::ios::sync_with_stdio(false);
    cin.tie(nullptr);

    auto g = graph_case(false, true, 0);
    auto m = weighted_blossom(g);
    cout << m.edges.size() << ' ' << m.weight << '\n';
    for (int id : m.edges) cout << g.edges[id].u << ' ' << g.edges[id].v << '\n';
}
