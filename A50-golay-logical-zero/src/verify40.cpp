// C++20, no external data. Example: g++ -O3 -march=native -pthread -std=c++20 verify40.cpp -o verify40
// For the first pass (cut constraints alone), add -DA50_CUT_ONLY.
// Usage: ./verify40 [workers [k]]   (all k and one worker by default)
#include "trees.hpp"
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <thread>

namespace bound {
struct Stats {
    Number roots = 0, assignments = 0, calls = 0, survivors = 0;
    int deepest = 0;
    void include(const Stats& other) {
        roots += other.roots;
        assignments += other.assignments;
        calls += other.calls;
        survivors += other.survivors;
        deepest = std::max(deepest,other.deepest);
    }
};

class Search {
    Cuts cuts;
    bool refine(State& s) {
        ++stats.calls;
        stats.deepest = std::max(stats.deepest,int(s.fixed.size()));
        if (!cuts.axes.possible(s.cells,s.constraints)) return false;
        Choice best;
        for (int i = int(s.cells.size())-1; i >= 0; --i) {
            if (s.cells[i].degree() <= 3) continue;
            Branches options(s,i,cuts);
            if (!options.choose(i,best)) return false;
        }
        if (best.vertex < 0) return true;
        auto& active = cuts.axes.active;
        const auto saved = active.size();
        for (const auto& triple : best.candidates) {
            active.resize(saved);
            Constraints c = s.constraints;
            if (!cuts.check(triple[0],s.fixed,c,true)) continue;
            State next = s;
            next.constraints = c;
            next.split(best.vertex,triple[0]);
            bool ok = true;
            for (int j = 1; j < 3 && triple[j]; ++j) {
                if (!cuts.check(triple[j],next.fixed,next.constraints,true)) {
                    ok = false;
                    break;
                }
                next.split(best.vertex,triple[j]);
            }
            if (ok && refine(next)) return true;
        }
        active.resize(saved);
        return false;
    }

    // In a component with a theta, remove one of its branch vertices
    // (three virtual ports, cycle rank drops by two). Afterwards each
    // remaining cycle can be opened once (two virtual ports).
    bool assign(State& s, int v, int pairs, int triples, int left) {
        if (!left) {
            ++stats.assignments;
            State with_ports = s;
            return refine(with_ports);
        }
        if (v < 0 || s.cells[v].degree() < 4) return false;
        auto& cell = s.cells[v];
        const Ports original = cell.direct;
        for (int t = 0; 2*t <= left; ++t) {
            if (t) cell.direct |= triple_ports(triples+t-1);
            const Ports before = cell.direct;
            for (int p = 0; p+2*t <= left; ++p) {
                if (p) cell.direct |= chord(pairs+p-1);
                cell.whole = cell.direct;
                if (assign(s,v-1,pairs+p,triples+t,left-p-2*t)) return true;
            }
            cell.direct = before;
        }
        cell.whole = cell.direct = original;
        return false;
    }
public:
    Stats stats;
    void solve(const Roots& root) {
        const int k = int(root.size());
        if (k == max_groups) {
            ++stats.survivors;
            return;
        }
        State s;
        if (!cuts.start(root,s.constraints)) return;
        for (Ports m : root) s.cells.push_back({m,m,{}});
        if (!cuts.axes.possible(s.cells,s.constraints)) return;
        ++stats.roots;
        const int cycles = k-base_groups;
        if (cycles > max_cycles) throw std::logic_error("unhandled cycle rank");
        if (assign(s,k-1,0,0,cycles)) ++stats.survivors;
    }
};

bool run(int k, int workers) {
    Enumeration e(k);
    std::printf("k=%d sequences=%llu matrices=%llu representatives=%zu\n",
        k,(unsigned long long)e.sequences,(unsigned long long)e.graphs,e.jobs.size());
    std::fflush(stdout);
    // No terminal pair is assumed. This includes graphs with p = 0.
    // Process high-degree components first to reduce idle time near the end.
    std::stable_sort(e.jobs.begin(),e.jobs.end(),[](const Roots& a, const Roots& b) {
        return popcount(a.back()) > popcount(b.back());
    });
    vector<Stats> counts(workers);
    std::atomic<std::size_t> cursor{0};
    auto work = [&](int i) {
        Search search;
        for (;;) {
            auto j = cursor.fetch_add(1);
            if (j >= e.jobs.size()) break;
            search.solve(e.jobs[j]);
        }
        counts[i] = search.stats;
    };
    vector<std::thread> threads;
    for (int i = 1; i < workers; ++i) threads.emplace_back(work,i);
    work(0);
    for (auto& t : threads) t.join();
    Stats total;
    for (const auto& stats : counts) total.include(stats);
    std::printf("k=%d roots=%llu assignments=%llu calls=%llu max_edges=%d survivors=%llu\n",
        k,(unsigned long long)total.roots,
        (unsigned long long)total.assignments,(unsigned long long)total.calls,total.deepest,
        (unsigned long long)total.survivors);
    std::fflush(stdout);
    return total.survivors == 0;
}
} // namespace bound

int main(int argc, char** argv) {
    const int workers = argc >= 2 ? std::stoi(argv[1]) : 1;
    const int high = argc == 3 ? std::stoi(argv[2]) : bound::max_groups;
    const int low = argc == 3 ? high : bound::base_groups;
    if (argc > 3 || workers < 1 || workers > 256 || low < bound::base_groups || high > bound::max_groups)
#ifdef A50_CUT_ONLY
        throw std::invalid_argument("expected a worker count and optionally k in [8,14]");
#else
        throw std::invalid_argument("expected a worker count and optionally k in [7,14]");
#endif
    bound::prepare();
    for (int k = high; k >= low; --k)
        if (!bound::run(k,workers)) return EXIT_FAILURE;
    return EXIT_SUCCESS;
}
