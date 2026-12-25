#define GTA_OJ 10296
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

inline std::vector<std::vector<int>> components(const Graph& g,
                                                const std::vector<bool>& skip = {}) {
    g.undirected();
    std::vector<std::vector<int>> groups;
    std::vector<bool> seen(g.n);
    for (int root = 0; root < g.n; ++root) {
        if (seen[root]) continue;
        auto& group = groups.emplace_back(1, root);
        seen[root] = true;
        for (std::size_t i = 0; i < group.size(); ++i) {
            for (auto [v, id] : g.adj[group[i]]) {
                if (seen[v] || (!skip.empty() && skip[id])) continue;
                seen[v] = true;
                group.push_back(v);
            }
        }
    }
    return groups;
}

struct Trail { std::vector<int> vertices, edges; };

inline std::optional<int> euler_start(const Graph& g, int preferred) {
    if (preferred != -1) g.vertex(preferred);
    std::vector<int> balance(g.n);
    if (g.directed) for (auto [u, v, w] : g.edges) { ++balance[u]; --balance[v]; }
    int positive = -1, negative = -1, fallback = -1;
    for (int u = 0; u < g.n; ++u) {
        if (!g.adj[u].empty() && fallback == -1) fallback = u;
        int d = g.directed ? balance[u] : static_cast<int>(g.adj[u].size() % 2);
        if (!d) continue;
        if (!g.directed) {
            if (positive == -1) positive = u;
            else if (negative == -1) negative = u;
            else return std::nullopt;
        } else if (d == 1 && positive == -1) positive = u;
        else if (d == -1 && negative == -1) negative = u;
        else return std::nullopt;
    }
    if ((positive == -1) != (negative == -1)) return std::nullopt;
    if (!g.size()) return preferred != -1 ? preferred : (g.n ? 0 : -1);
    if (preferred == -1) return positive != -1 ? positive : fallback;
    if (positive != -1 && preferred != positive && (g.directed || preferred != negative))
        return std::nullopt;
    if (g.adj[preferred].empty()) return std::nullopt;
    return preferred;
}

inline std::optional<Trail> hierholzer(const Graph& g, int preferred = -1) {
    auto start = euler_start(g, preferred);
    if (!start) return std::nullopt;
    Trail result;
    if (*start == -1) return result;
    std::vector<bool> used(g.size());
    std::vector<std::size_t> next(g.n);
    std::vector<std::pair<int, int>> stack{{*start, -1}};
    while (!stack.empty()) {
        auto [u, incoming] = stack.back();
        auto& i = next[u];
        if (i == g.adj[u].size()) {
            result.vertices.push_back(u);
            if (incoming >= 0) result.edges.push_back(incoming);
            stack.pop_back();
            continue;
        }
        auto [v, id] = g.adj[u][i++];
        if (used[id]) continue;
        used[id] = true;
        stack.emplace_back(v, id);
    }
    if (static_cast<int>(result.edges.size()) != g.size()) return std::nullopt;
    std::reverse(result.vertices.begin(), result.vertices.end());
    std::reverse(result.edges.begin(), result.edges.end());
    return result;
}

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

inline std::vector<int> indices(const std::vector<bool>& flags) {
    std::vector<int> result;
    for (int i = 0; i < static_cast<int>(flags.size()); ++i)
        if (flags[i]) result.push_back(i);
    return result;
}

inline void groups(const std::vector<std::vector<int>>& values, int base = 0) {
    std::cout << values.size() << '\n';
    for (const auto& group : values) {
        std::cout << group.size();
        for (int u : group) std::cout << ' ' << (u + base);
        std::cout << '\n';
    }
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

struct Paths {
    std::vector<Weight> distance;
    std::vector<int> parent, parent_edge;
    std::vector<bool> unbounded;
};

inline Paths dijkstra(const Graph& g, int source, bool check = true) {
    g.vertex(source);
    if (check) for (auto e : g.edges) require(e.w >= 0, "Dijkstra requires nonnegative weights");
    Paths r{std::vector<Weight>(g.n, inf), std::vector<int>(g.n, -1),
            std::vector<int>(g.n, -1), std::vector<bool>(g.n)};
    using Item = std::pair<Weight, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> q;
    q.emplace(0, source);
    r.distance[source] = 0;
    while (!q.empty()) {
        auto [d, u] = q.top();
        q.pop();
        if (d != r.distance[u]) continue;
        for (auto [v, id] : g.adj[u]) {
            Weight candidate = add(d, g.edges[id].w);
            if (candidate >= r.distance[v]) continue;
            r.distance[v] = candidate;
            r.parent[v] = u;
            r.parent_edge[v] = id;
            q.emplace(candidate, v);
        }
    }
    return r;
}

// source == -1 models a new source with one zero-length arc to each vertex.

inline std::vector<std::pair<int, int>> minimum_pairing(
    const std::vector<int>& vertices, const std::vector<std::vector<Weight>>& distance) {
    int n = static_cast<int>(vertices.size());
    require(n % 2 == 0, "minimum pairing requires an even count");
    Graph complete(n);
    Weight maximum = 0;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            Weight w = distance[vertices[i]][vertices[j]];
            require(w >= 0 && w < inf, "minimum pairing requires finite nonnegative weights");
            maximum = std::max(maximum, w);
        }
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            complete.insert(i, j, maximum - distance[vertices[i]][vertices[j]] + 1);
    auto match = weighted_blossom(complete);
    if (2 * match.edges.size() != vertices.size())
        throw std::logic_error("transformed complete graph has no perfect matching");
    std::vector<std::pair<int, int>> result;
    for (int id : match.edges) {
        auto [u, v, w] = complete.edges[id];
        result.emplace_back(vertices[u], vertices[v]);
    }
    return result;
}

struct Route {
    Weight cost = 0;
    Trail trail;
};

inline Route postman(const Graph& g) {
    g.undirected();
    require(g.n > 0 && components(g).size() == 1, "postman requires a nonempty connected graph");
    for (auto e : g.edges) require(e.w >= 0, "postman requires nonnegative weights");
    std::vector<int> odd;
    for (int u = 0; u < g.n; ++u)
        if (g.adj[u].size() % 2) odd.push_back(u);
    Graph augmented = g;
    std::vector<int> original(g.size());
    std::iota(original.begin(), original.end(), 0);
    std::vector<Paths> paths;
    std::vector<std::vector<Weight>> distance(odd.size());
    std::vector<int> indices(odd.size());
    std::iota(indices.begin(), indices.end(), 0);
    for (int i : indices) {
        paths.push_back(dijkstra(g, odd[i], false));
        for (int v : odd) distance[i].push_back(paths[i].distance[v]);
    }
    for (auto [i, j] : minimum_pairing(indices, distance)) {
        for (int v = odd[j]; v != odd[i]; v = paths[i].parent[v]) {
            int id = paths[i].parent_edge[v];
            auto [a, b, w] = g.edges[id];
            augmented.insert(a, b, w);
            original.push_back(id);
        }
    }
    Route result{0, hierholzer(augmented).value()};
    for (int& id : result.trail.edges) {
        id = original[id];
        result.cost = add(result.cost, g.edges[id].w);
    }
    return result;
}
} // namespace gta

using namespace gta;
using std::cin;
using std::cout;





int main() {
    std::ios::sync_with_stdio(false);
    cin.tie(nullptr);

    int n, m;
    while (cin >> n && n != 0) {
        cin >> m;
        auto g = read_graph(cin, n, m, false, true, 1);
        cout << postman(g).cost << '\n';
    }
}
