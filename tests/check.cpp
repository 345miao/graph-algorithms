
#include "../src/directed.hpp"
#include "../src/io.hpp"
#include "../src/face_color.hpp"
#include "../src/sets_color.hpp"
#include "../src/weighted.hpp"
#include <random>

using namespace gta;

void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

int component_count(const Graph& g, int removed_vertex = -1, int removed_edge = -1) {
    DisjointSets sets(g.n);
    int count = g.n - (removed_vertex >= 0);
    for (int id = 0; id < g.size(); ++id) {
        auto [u, v, w] = g.edges[id];
        if (id != removed_edge && u != removed_vertex && v != removed_vertex && sets.join(u, v))
            --count;
    }
    return count;
}

std::pair<Weight, Weight> brute_connectivity(const Graph& g) {
    if (g.n <= 1 || component_count(g) != 1) return {0, 0};
    int vertices = g.n - 1, edges = g.size();
    unsigned full = (1u << g.n) - 1;
    for (unsigned mask = 1; mask < full; ++mask) {
        int remaining = 0, crossing = 0;
        DisjointSets sets(g.n);
        for (int u = 0; u < g.n; ++u) remaining += (mask >> u) & 1u;
        int connected = remaining;
        for (auto [u, v, w] : g.edges) {
            bool keep_u = (mask >> u) & 1u, keep_v = (mask >> v) & 1u;
            if (keep_u != keep_v) ++crossing;
            if (keep_u && keep_v && sets.join(u, v)) --connected;
        }
        if (connected > 1) vertices = std::min(vertices, g.n - remaining);
        edges = std::min(edges, crossing);
    }
    return {vertices, edges};
}

int brute_matching(const Graph& g, unsigned alive) {
    if (!alive) return 0;
    int u = 0;
    while (!(alive & (1u << u))) ++u;
    alive ^= 1u << u;
    int best = brute_matching(g, alive);
    for (auto [v, id] : g.adj[u])
        if (alive & (1u << v)) best = std::max(best, 1 + brute_matching(g, alive ^ (1u << v)));
    return best;
}

std::vector<bool> verify_matching(const Graph& g, const std::vector<int>& edges) {
    std::vector<bool> matched(g.n);
    for (int id : edges) {
        check(0 <= id && id < g.size(), "matching edge ID");
        auto [u, v, w] = g.edges[id];
        check(u != v && !matched[u] && !matched[v], "matching shares endpoints");
        matched[u] = matched[v] = true;
    }
    return matched;
}

void verify_trail(const Graph& g, const Trail& trail) {
    check(trail.vertices.size() == trail.edges.size() + 1, "trail length");
    for (std::size_t i = 0; i < trail.edges.size(); ++i) {
        int id = trail.edges[i], u = trail.vertices[i], v = trail.vertices[i+1];
        check(0 <= id && id < g.size(), "trail edge ID");
        auto e = g.edges[id];
        check((u == e.u && v == e.v) || (!g.directed && u == e.v && v == e.u),
              "trail edge does not join adjacent vertices");
    }
}

bool brute_euler(const Graph& g) {
    auto extend = [&](auto&& self, int u, unsigned left) -> bool {
        if (!left) return true;
        for (auto [v, id] : g.adj[u])
            if ((left & (1u << id)) && self(self, v, left ^ (1u << id))) return true;
        return false;
    };
    for (int u = 0; u < g.n; ++u)
        if (extend(extend, u, (1u << g.size()) - 1)) return true;
    return false;
}

void verify_edge_coloring(const Graph& g, const std::vector<int>& colors, int bound) {
    check(static_cast<int>(colors.size()) == g.size(), "edge coloring length");
    for (const auto& adj : g.adj) {
        std::set<int> used;
        for (auto a : adj)
            check(colors[a.id] > 0 && colors[a.id] <= bound && used.insert(colors[a.id]).second,
                  "invalid edge coloring or too many colors");
    }
}

void verify_faces(const Graph& g, const std::vector<std::vector<Face>>& blocks) {
    std::multiset<std::pair<int, int>> boundary;
    int block_count = 0;
    for (const auto& b : lowlink(g).blocks)
        if (b.vertices.size() >= 3) ++block_count;
    check(static_cast<int>(blocks.size()) == block_count, "embedding block count");
    for (const auto& block : blocks) {
        std::set<int> vertices;
        int directed_edges = 0;
        for (const auto& face : block) {
            check(face.size() >= 3 && std::set<int>(face.begin(), face.end()).size() == face.size(),
                  "face is not a simple cycle");
            for (std::size_t i = 0; i < face.size(); ++i) {
                vertices.insert(face[i]);
                boundary.emplace(face[i], face[(i + 1) % face.size()]);
                ++directed_edges;
            }
        }
        check(vertices.size() + block.size() == static_cast<std::size_t>(directed_edges / 2 + 2),
              "Euler characteristic is not 2");
    }
    auto r = lowlink(g, false);
    for (int id = 0; id < g.size(); ++id) {
        if (r.bridge[id]) continue;
        auto [u, v, w] = g.edges[id];
        check(boundary.erase({u, v}) == 1 && boundary.erase({v, u}) == 1, "face-edge incidences");
    }
    check(boundary.empty(), "extraneous edge in embedding");
}

void undirected_suite() {
    for (int n = 1; n <= 6; ++n) {
        int m = n * (n - 1) / 2;
        for (unsigned mask = 0; mask < (1u << m); ++mask) {
            Graph g(n);
            int bit = 0;
            for (int u = 0; u < n; ++u)
                for (int v = u + 1; v < n; ++v)
                    if (mask & (1u << bit++)) g.insert(u, v);
            try {
                auto r = lowlink(g);
                int count = component_count(g);
                check(r.component_count == count && static_cast<int>(components(g).size()) == count,
                      "component count");
                for (int u = 0; u < n; ++u)
                    check(r.cut[u] == (component_count(g, u) > count), "articulation vs deletion");
                for (int id = 0; id < g.size(); ++id)
                    check(r.bridge[id] == (component_count(g, -1, id) > count), "bridge vs deletion");
                std::vector<int> assigned(g.size());
                for (const auto& block : r.blocks) {
                    g.vertex(block.vertices.front());
                    for (int id : block.edges) ++assigned[id];
                }
                for (int times : assigned) check(times == 1, "block edge partition");
                bool expected_bipartite = false;
                for (int p = 0; p < (1 << n); ++p) {
                    bool valid = true;
                    for (auto [u, v, w] : g.edges) valid &= ((p >> u) ^ (p >> v)) & 1;
                    expected_bipartite |= valid;
                }
                auto part = bipartition(g);
                check(part.has_value() == expected_bipartite, "bipartition vs enumeration");
                int optimum = brute_matching(g, (1u << n) - 1);
                auto verify_optimum = [&](const Matching& matching) {
                    verify_matching(g, matching.edges);
                    check(static_cast<int>(matching.edges.size()) == optimum, "maximum matching");
                };
                verify_optimum(blossom(g));
                if (part) {
                    verify_optimum(hungarian(g, *part));
                    verify_optimum(hopcroft_karp(g, *part));
                    verify_edge_coloring(g, bipartite_edge_coloring(g, *part), maximum_degree(g));
                }
                verify_edge_coloring(g, misra_gries(g), maximum_degree(g) + 1);
                auto cover = minimum_edge_cover(g);
                bool isolated = std::any_of(g.adj.begin(), g.adj.end(),
                                            [](const auto& adj) { return adj.empty(); });
                check(cover.has_value() != isolated, "edge cover existence");
                if (cover) {
                    std::vector<bool> touched(n);
                    for (int id : *cover) touched[g.edges[id].u] = touched[g.edges[id].v] = true;
                    check(static_cast<int>(cover->size()) == n - optimum &&
                          std::all_of(touched.begin(), touched.end(), [](bool x) { return x; }),
                          "minimum edge cover");
                }
                if (auto embedding = dmp(g)) {
                    verify_faces(g, *embedding);
                    auto dual = planar_dual(g).value();
                    check(dual.size() == g.size() && dual.n == g.size() - g.n + count + 1,
                          "dual size and Euler characteristic");
                    int loops = 0;
                    auto colors = color_faces(dual);
                    for (auto [u, v, w] : dual.edges) {
                        loops += u == v;
                        check(u == v || colors[u] != colors[v], "face coloring conflict");
                    }
                    check(loops == static_cast<int>(indices(r.bridge).size()), "dual loops vs bridges");
                }
                if (n <= 5) {
                    check(connectivity(g, true, true) == brute_connectivity(g),
                          "global connectivity vs exhaustive cuts");
                    bool expected = brute_euler(g);
                    for (auto result : {fleury(g), hierholzer(g)}) {
                        check(result.has_value() == expected, "Euler existence vs enumeration");
                        if (result) {
                            verify_trail(g, *result);
                            std::set<int> ids(result->edges.begin(), result->edges.end());
                            check(static_cast<int>(ids.size()) == g.size(), "Euler edge coverage");
                        }
                    }
                    for (bool cycle : {false, true}) {
                        std::vector<int> p(n);
                        std::iota(p.begin(), p.end(), 0);
                        bool found = false;
                        auto a = matrix(g, false);
                        do {
                            bool valid = !cycle || (n >= 3 && a[p.back()][p.front()]);
                            for (int i = 1; i < n; ++i) valid &= a[p[i-1]][p[i]] != 0;
                            found |= valid;
                        } while (!found && std::next_permutation(p.begin(), p.end()));
                        auto path = hamiltonian(g, cycle);
                        check(path.has_value() == found, "Hamilton existence vs permutations");
                        if (path) {
                            if (cycle) {
                                check(path->front() == path->back(), "Hamilton cycle closure");
                                path->pop_back();
                            }
                            check(std::set<int>(path->begin(), path->end()).size() ==
                                  static_cast<std::size_t>(n), "Hamilton vertex coverage");
                            for (int i = 1; i < n; ++i) check(a[(*path)[i-1]][(*path)[i]], "Hamilton edge");
                        }
                    }
                }
            } catch (...) {
                std::cerr << "undirected failure n=" << n << " mask=" << mask << '\n';
                throw;
            }
        }
    }
    std::cout << "33867 labeled undirected simple graphs (1..6 vertices)\n";
}

Weight brute_cut(const Graph& g, int s, int t) {
    Weight best = inf;
    for (int mask = 0; mask < (1 << g.n); ++mask) {
        if (!(mask & (1 << s)) || (mask & (1 << t))) continue;
        Weight value = 0;
        for (auto [u, v, w] : g.edges)
            if ((mask & (1 << u)) && !(mask & (1 << v))) value += w;
        best = std::min(best, value);
    }
    return best;
}

void verify_flow(const Graph& g, int s, int t, const FlowResult& f) {
    std::vector<Weight> net(g.n);
    Weight cut = 0;
    for (int id = 0; id < g.size(); ++id) {
        auto [u, v, cap] = g.edges[id];
        Weight flow = f.edge_flow[id];
        check(flow >= 0 && flow <= cap, "flow arc capacity");
        net[u] += flow;
        net[v] -= flow;
        if (f.source_side[u] && !f.source_side[v]) cut += cap;
    }
    check(f.source_side[s] && !f.source_side[t] && f.value == cut, "min-cut certificate");
    for (int u = 0; u < g.n; ++u)
        check(net[u] == (u == s ? f.value : (u == t ? -f.value : 0)), "flow conservation");
}

void directed_and_weighted_suite(std::mt19937& rng) {
    auto draw = [&](int range) { return static_cast<int>(rng() % range); };
    for (int rep = 0; rep < 400; ++rep) {
        int n = 2 + draw(7);
        Graph g(n, true);
        for (int id = 0, count = draw(30); id < count; ++id)
            g.insert(draw(n), draw(n), draw(12));
        Weight expected = brute_cut(g, 0, n - 1);
        for (auto method : {FlowMethod::depth_first, FlowMethod::edmonds_karp, FlowMethod::dinic}) {
            auto f = max_flow(g, 0, n - 1, method);
            verify_flow(g, 0, n - 1, f);
            check(f.value == expected, "max flow vs exhaustive cuts");
        }

        auto scc = tarjan(g);
        auto dist = floyd_warshall(g);
        for (int u = 0; u < n; ++u) {
            auto b = traverse(g, u, true);
            auto d = traverse(g, u, false);
            check(dist[u] == dijkstra(g, u).distance, "Dijkstra vs Floyd");
            check(dist[u] == bellman_ford(g, u).distance, "Bellman-Ford vs Floyd");
            for (int v = 0; v < n; ++v) {
                check((dist[u][v] != inf) == (b.distance[v] >= 0) &&
                      (dist[u][v] != inf) == (d.distance[v] >= 0), "DFS/BFS reachability");
                check((scc.id[u] == scc.id[v]) == (dist[u][v] != inf && dist[v][u] != inf),
                      "SCC vs reachability");
            }
        }
        for (auto [u, v, w] : condensation(g, scc).edges) check(u < v, "SCC topological order");

        Graph signed_graph(n, true);
        std::vector<int> potential(n);
        for (int& value : potential) value = draw(20) - 10;
        for (auto [u, v, w] : g.edges)
            signed_graph.insert(u, v, w + potential[v] - potential[u]);
        auto reference = floyd_warshall(signed_graph);
        check(johnson(signed_graph) == reference, "Johnson vs Floyd");
        for (int u = 0; u < n; ++u) {
            check(bellman_ford(signed_graph, u).distance == reference[u], "negative edge without a cycle");
            for (int v = 0; v < n; ++v)
                if (dist[u][v] != inf)
                    check(reference[u][v] == dist[u][v] + potential[v] - potential[u], "reweighting");
        }
        Graph arbitrary(n, true);
        for (auto [u, v, w] : g.edges) arbitrary.insert(u, v, w - 5);
        auto fd = floyd_warshall(arbitrary);
        for (int u = 0; u < n; ++u) {
            auto bf = bellman_ford(arbitrary, u);
            for (int v = 0; v < n; ++v)
                check(fd[u][v] == (bf.unbounded[v] ? -inf : bf.distance[v]), "negative-cycle propagation");
        }

        Graph weighted = g.underlying();
        auto p = prim(weighted), k = kruskal(weighted);
        check(p.cost == k.cost && p.trees == k.trees, "Prim vs Kruskal");
        auto direction = strong_orientation(weighted);
        auto low = lowlink(weighted);
        bool expected_orientation = low.component_count == 1 && indices(low.bridge).empty();
        check(direction.has_value() == expected_orientation, "strong orientation existence");
        if (direction) {
            Graph oriented(n, true);
            for (auto [u, v] : *direction) oriented.insert(u, v);
            check(tarjan(oriented).groups.size() == 1, "strong orientation certificate");
        }
    }
    std::cout << "400 networks, exhaustive cuts, shortest paths and SCC certificates\n";
}

void extra_suite(std::mt19937& rng) {
    auto draw = [&](int range) { return static_cast<int>(rng() % range); };
    for (int rep = 0; rep < 300; ++rep) {
        int n = 2 + draw(7), split = 1 + draw(n - 1);
        Graph bip(n);
        std::vector<int> part(n, 1);
        for (int u = 0; u < split; ++u) part[u] = 0;
        for (int id = 0, count = draw(30); id < count; ++id)
            bip.insert(draw(split), split + draw(n - split));
        auto m = hopcroft_karp(bip, part);
        check(static_cast<int>(m.edges.size()) == brute_matching(bip, (1u << n) - 1),
              "matching on multigraph");
        int max_degree = maximum_degree(bip);
        auto covered = verify_matching(bip, max_degree_matching(bip, part));
        for (int u = 0; u < n; ++u)
            check(!max_degree || static_cast<int>(bip.adj[u].size()) != max_degree || covered[u],
                  "MDMatching missed maximum degree vertex");
        verify_edge_coloring(bip, bipartite_edge_coloring(bip, part), max_degree);
        std::vector<int> partitioned;
        for (const auto& t : euler_partition(bip)) {
            verify_trail(bip, t);
            partitioned.insert(partitioned.end(), t.edges.begin(), t.edges.end());
        }
        std::sort(partitioned.begin(), partitioned.end());
        check(static_cast<int>(partitioned.size()) == bip.size(), "Euler partition length");
        for (int i = 0; i < bip.size(); ++i) check(partitioned[i] == i, "Euler partition coverage");

        Graph g(n);
        for (int u = 0; u < n; ++u)
            for (int v = u + 1; v < n; ++v)
                if (draw(3)) g.insert(u, v);
        auto is = greedy_independent_set(g), vc = approximate_vertex_cover(g);
        auto ds = greedy_dominating_set(g), color = greedy_vertex_coloring(g);
        std::set<int> independent(is.begin(), is.end()), cover(vc.begin(), vc.end());
        std::set<int> domination(ds.begin(), ds.end());
        for (auto [u, v, w] : g.edges) {
            check(!independent.count(u) || !independent.count(v), "independent set validity");
            check(cover.count(u) || cover.count(v), "vertex cover validity");
            check(color[u] != color[v], "vertex color conflict");
        }
        int minimum_cover = n;
        for (int mask = 0; mask < (1 << n); ++mask) {
            bool covers = true;
            for (auto [u, v, w] : g.edges)
                if (!(mask & ((1 << u) | (1 << v)))) covers = false;
            if (covers) {
                int count = 0;
                for (int u = 0; u < n; ++u) count += (mask >> u) & 1;
                minimum_cover = std::min(minimum_cover, count);
            }
        }
        check(vc.size() <= static_cast<std::size_t>(2 * minimum_cover), "vertex-cover approximation");
        for (int u = 0; u < n; ++u) {
            check(domination.count(u) || std::any_of(g.adj[u].begin(), g.adj[u].end(),
                [&](Arc a) { return domination.count(a.to); }), "dominating set validity");
        }

        Graph metric(n);
        std::vector<int> x(n), y(n);
        for (int u = 0; u < n; ++u) {
            x[u] = draw(10);
            y[u] = draw(10);
        }
        for (int u = 0; u < n; ++u)
            for (int v = u + 1; v < n; ++v)
                metric.insert(u, v, std::abs(x[u]-x[v]) + std::abs(y[u]-y[v]));
        auto d = matrix(metric, true);
        auto tour_cost = [&](const std::vector<int>& tour) {
            Weight value = 0;
            for (std::size_t i = 1; i < tour.size(); ++i) value += d[tour[i-1]][tour[i]];
            return value;
        };
        std::vector<int> p(n);
        std::iota(p.begin(), p.end(), 0);
        p.push_back(0);
        Weight tsp_optimum = inf;
        do { tsp_optimum = std::min(tsp_optimum, tour_cost(p)); }
        while (std::next_permutation(p.begin() + 1, p.end() - 1));
        for (bool christofides : {false, true}) {
            auto r = tsp(metric, 0, christofides);
            auto& tour = r.trail.vertices;
            check(tour.front() == 0 && tour.back() == 0 && tour.size() == p.size() &&
                  std::set<int>(tour.begin(), tour.end()).size() == static_cast<std::size_t>(n),
                  "TSP tour certificate");
            check(r.cost == tour_cost(tour) && r.cost >= tsp_optimum, "TSP cost");
            if (christofides) check(2 * r.cost <= 3 * tsp_optimum, "Christofides 3/2 bound");
        }

        // Compare postman cost to shortest paths in (current vertex, seen edge mask).
        if (g.size() <= 10 && components(g).size() == 1) {
            Graph h(n);
            for (auto [u, v, w] : g.edges) h.insert(u, v, draw(12));
            int all = (1 << h.size()) - 1;
            std::vector<std::vector<Weight>> best(n, std::vector<Weight>(all + 1, inf));
            using Item = std::tuple<Weight, int, int>;
            std::priority_queue<Item, std::vector<Item>, std::greater<Item>> q;
            best[0][0] = 0;
            q.emplace(0, 0, 0);
            while (!q.empty()) {
                auto [cost, u, mask] = q.top();
                q.pop();
                if (cost != best[u][mask]) continue;
                for (auto [v, id] : h.adj[u]) {
                    int next = mask | (1 << id);
                    Weight candidate = cost + h.edges[id].w;
                    if (candidate >= best[v][next]) continue;
                    best[v][next] = candidate;
                    q.emplace(candidate, v, next);
                }
            }
            auto route = postman(h);
            verify_trail(h, route.trail);
            check(route.trail.vertices.front() == route.trail.vertices.back() &&
                  route.cost == best[0][all], "postman cost vs state search");
            std::set<int> covered_edges(route.trail.edges.begin(), route.trail.edges.end());
            check(static_cast<int>(covered_edges.size()) == h.size(), "postman edge coverage");
        }
    }
    std::cout << "300 bipartite multigraphs and 300 weighted metric instances\n";
}

void weighted_matching_suite(std::mt19937& rng) {
    for (int rep = 0; rep < 4000; ++rep) {
        int n = 2 + static_cast<int>(rng() % 9);
        Graph g(n);
        for (int u = 0; u < n; ++u)
            for (int v = u + 1; v < n; ++v)
                if (rng() % 4) {
                    g.insert(u, v, static_cast<int>(rng() % 15) - 3);
                    if (rng() % 6 == 0) g.insert(u, v, static_cast<int>(rng() % 20) - 3);
                }
        std::vector<Weight> memo(1u << n, -1);
        auto brute = [&](auto&& self, unsigned mask) -> Weight {
            if (!mask) return 0;
            if (memo[mask] >= 0) return memo[mask];
            int u = 0;
            while (!(mask & (1u << u))) ++u;
            unsigned rest = mask ^ (1u << u);
            Weight best = self(self, rest);
            for (auto [v, id] : g.adj[u])
                if (rest & (1u << v))
                    best = std::max(best, g.edges[id].w + self(self, rest ^ (1u << v)));
            return memo[mask] = best;
        };
        auto match = weighted_blossom(g);
        verify_matching(g, match.edges);
        Weight cost = 0;
        for (int id : match.edges) cost += g.edges[id].w;
        if (cost != match.weight || match.weight != brute(brute, (1u << n) - 1)) {
            std::cerr << "weighted matching trial " << rep << '\n';
            write_graph(g);
            check(false, "weighted matching vs exhaustive enumeration");
        }
    }
    Graph star(32);
    for (int u = 1; u < 32; ++u) star.insert(0, u, u);
    check(postman(star).cost == 2 * (31 * 32 / 2), "postman with 32 odd vertices");
    std::cout << "4000 weighted matchings compared to exhaustive enumeration\n";
}

void regressions() {
    Graph parallel(3);
    parallel.insert(0, 1);
    parallel.insert(0, 1);
    parallel.insert(1, 1);
    check(indices(lowlink(parallel).bridge).empty(), "parallel edges are not bridges");
    check(!bipartition(parallel), "self-loop bipartition");
    auto trail = hierholzer(parallel).value();
    verify_trail(parallel, trail);
    check(trail.edges.size() == 3, "Euler trail includes every loop/parallel edge");
    Graph two(2);
    two.insert(0, 1);
    check(!hamiltonian(two, true), "Hamilton cycle cannot repeat an undirected edge");
    two.insert(1, 0);
    check(hamiltonian(two, true).has_value(), "two parallel edges form a cycle");
    Graph reciprocal(2, true);
    reciprocal.insert(0, 1);
    reciprocal.insert(1, 0);
    check(hamiltonian(reciprocal, true).has_value(), "reciprocal arcs form a directed cycle");

    Graph directed(3, true);
    directed.insert(1, 1);
    directed.insert(0, 1);
    directed.insert(1, 2);
    verify_trail(directed, hierholzer(directed).value());

    Graph cycle(4);
    for (int u = 0; u < 4; ++u) cycle.insert(u, (u + 1) % 4);
    check(connectivity(cycle, true, true) == std::make_pair(Weight{2}, Weight{2}), "cycle connectivity");
    cycle.insert(0, 2);
    cycle.insert(1, 3);
    check(connectivity(cycle, true, true) == std::make_pair(Weight{3}, Weight{3}), "K4 connectivity");

    Graph icosahedron(12);
    for (int i = 0; i < 5; ++i) {
        int next = (i + 1) % 5;
        icosahedron.insert(i, next);
        icosahedron.insert(i + 5, next + 5);
        icosahedron.insert(i, i + 5);
        icosahedron.insert(next, i + 5);
        icosahedron.insert(10, i);
        icosahedron.insert(11, i + 5);
    }
    auto colors = five_color_planar(icosahedron);
    for (int c : colors) check(c >= 1 && c <= 5, "five-color bound");
    for (auto [u, v, w] : icosahedron.edges)
        check(colors[u] != colors[v], "degree-five contraction and expansion");

    Graph nonplanar(7);
    for (int u = 0; u < 3; ++u)
        for (int v = 3; v < 6; ++v)
            if (u != 0 || v != 3) nonplanar.insert(u, v);
    nonplanar.insert(0, 6);
    nonplanar.insert(6, 3);
    check(!dmp(nonplanar), "subdivision of K3,3");
}

int main() {
    try {
        regressions();
        std::mt19937 rng(251240055);
        undirected_suite();
        directed_and_weighted_suite(rng);
        extra_suite(rng);
        weighted_matching_suite(rng);
        std::cout << "All C++ checks passed.\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
