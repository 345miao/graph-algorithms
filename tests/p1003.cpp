
#ifdef GTA_UNIVERSAL_TEST
#include "../oj_all.cpp"
#else
#include "../build/oj/P1003.cpp"
#endif
#include <cassert>

int main() {
    GraphAlgorithms g(5, {{1, 2}, {2, 3}, {2, 3}, {3, 4}});
    GraphAlgorithms loop(2, {{1, 1}});
    GraphAlgorithms empty(3, {});
    GraphAlgorithms parallel(4, {{2, 3}, {2, 3}});
    assert((g.articulation_points() == std::vector<int>{2, 3}));
    assert(g.is_bipartite());
    assert(g.euler_trail().empty());
    assert(!loop.is_bipartite());
    assert((loop.euler_trail() == std::vector<int>{1, 1}));
    assert(empty.euler_trail().size() == 1);
    assert(parallel.euler_trail().size() == 3);
    assert(parallel.euler_trail().size() == 3);
    assert((g.articulation_points() == std::vector<int>{2, 3}));
}
