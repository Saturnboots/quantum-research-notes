#pragma once
#include "tables.hpp"

namespace bound {
struct Constraints {
    Blocks blocks;
    Mask yes = 0, no = 0;  // forced to use Z, or forced to avoid Z
};

struct CountTest {
    Mask set, allowed;
    bool narrow(Mask& yes, Mask& free) const {
        const Mask x = set & free;
        const int n = popcount(x);
        const Mask options = (allowed >> popcount(set & yes)) & bits(n+1);
        if (!options) return false;
        if (x && options == 1) free ^= x;
        if (x && options == (1u<<n)) {
            yes |= x;
            free ^= x;
        }
        return true;
    }
};

// Test the existence of an assignment of the three copy axes. We can stop a
// feasibility test early only by accepting the partial graph. The outer tree
// enumeration always runs to exhaustion or reports a surviving graph.
class Axes {
    vector<Mask> groups, small, bundles;
    Mask neighborhood[outputs]{};
    vector<CountTest> primary, secondary;
    Octads octads;
    unsigned visits = 0;
    static constexpr unsigned budget = 4500;

    // If all but six neighbors of j use Z, a conditional one-site
    // stabilizer forces a pure Z check. Each site outside Z needs its own
    // independent check, in addition to the checks entirely inside Z.
    bool local_z(Mask z_axis, Blocks& blocks) const {
        const int n = popcount(z_axis);
        const int needed = std::max(0,n-11);
        int capacity = 0;
        Mask covered = 0;
        for (Mask g : groups) {
            const int a = popcount(g & z_axis), b = popcount(g)-a;
            capacity += dimension(a+1)+dimension(b);
            if (a >= 7 || b >= 8) covered |= g;  // may support a diagonal check
        }
        if (capacity < needed) return false;
        Mask forced = 0;
        for (int i = 0; i < outputs; ++i) {
            const Mask bit = 1u<<i;
            const Mask rest = neighborhood[i] ^ bit;
            if (popcount(rest & ~z_axis) >= 7) continue;
            if (bit & z_axis) {
                if (!(covered & bit)) return false;
            } else {
                forced |= bit;
            }
            const Mask support = (rest & z_axis) | bit | infinity;
            if (popcount(support) < 8) return false;
            if (popcount(support) <= 11 && !blocks.insert(support)) return false;
        }
        const int extra = popcount(forced);
        return needed+extra <= dimension(n+extra+1);
    }

    // Any permutation of the real marked edges between two current
    // vertices preserves the partial graph. Loops form a separate bundle.
    template<class Cells> void make_bundles(const Cells& cells) {
        bundles.clear();
        Mask used = 0;
        for (int i = 0; i < int(cells.size()); ++i) {
            const Ports other = opposite(cells[i].direct);
            for (int j = 0; j <= i; ++j) {
                const Ports p = other & cells[j].direct;
                if (!p) continue;
                const Mask x = (p | (p>>outputs)) & all;
                if (used&x) throw std::logic_error("overlapping bundles");
                used |= x;
                bundles.push_back(x);
            }
        }
        if (used != all) throw std::logic_error("missing bundle");
        std::array<int,outputs> weight{};
        for (const auto& test : primary) {
            const int w = 128/(popcount(test.allowed)+1);
            for (Mask p = test.set; p; p &= p-1) weight[std::countr_zero(p)] += w;
        }
        auto score = [&](Mask x) { return weight[std::countr_zero(x)]*popcount(x); };
        std::sort(bundles.begin(),bundles.end(),[&](Mask a, Mask b) {
            const int left = score(a), right = score(b);
            return left != right ? left > right : a < b;
        });
    }

    // Cache for merging constraints on exactly equal subsets.
    static constexpr int hash_bits = 12;
    struct Index { Mask set; std::uint64_t serial; std::size_t position; };
    vector<Index> index = vector<Index>(1<<hash_bits);
    std::uint64_t serial = 0;
    void add_test(Mask x, Mask allowed) {
        if (!x || allowed == bits(popcount(x)+1)) return;
        auto& entry = index[(x*2654435769u)>>(32-hash_bits)];
        if (entry.serial == serial && entry.set == x) {
            primary[entry.position].allowed &= allowed;
        } else {
            entry = {x,serial,primary.size()};
            primary.push_back({x,allowed});
        }
    }
    static bool propagate(const vector<CountTest>& tests, Mask& yes, Mask& free) {
        for (int pass = 0; pass < 4; ++pass) {
            const Mask before = free;
            for (const auto& t : tests) if (!t.narrow(yes,free)) return false;
            if (before == free) break;
        }
        return true;
    }

    bool test_xy(Mask x_axis, Mask non_z, Blocks blocks) {
        const Mask y_axis = non_z ^ x_axis;
        for (const auto& cut : active) {
            if (!cut.condition(blocks,x_axis,true)) return false;
            if (!cut.condition(blocks,y_axis,true)) return false;
        }
        return octads.check(blocks);
    }

    // Once Z is fixed, each split bundle is further partitioned into X,Y.
    bool split_xy(Mask x_axis, Mask free, std::size_t k, Mask non_z, const Blocks& blocks) {
        if (++visits > budget) return true;
        if (!propagate(secondary,x_axis,free)) return false;
        if (!free) return test_xy(x_axis,non_z,blocks);
        while (!(free & bundles.at(k))) ++k;
        const Mask m = free & bundles[k];
        for (Mask v = 0;; v |= lowest(m^v)) {
            if (split_xy(x_axis|v,free^m,k+1,non_z,blocks)) return true;
            if (v == m) return false;
        }
    }

    bool test_z(Mask z_axis, Blocks blocks) {
        if (!local_z(z_axis,blocks)) return false;
        for (const auto& cut : active)
            if (!((cut.legal_singles(z_axis)>>popcount(cut.single & z_axis))&1)) return false;
        for (const auto& cut : active)
            if (!cut.condition(blocks,z_axis)) return false;
        if (!octads.check(blocks)) return false;

        const Mask non_z = all ^ z_axis;
        secondary.clear();
        for (Mask s : small) {
            if (!(s & z_axis)) secondary.push_back({s,bits(popcount(s))^1u});
        }
        for (const auto& cut : active) {
            const auto& counts = cut.counts();
            if (!counts.constrained) continue;
            for (int t = 1; t <= (cut.h ? 7 : 1); ++t) {
                if (cut.h && !cut.single && (t&1)) continue;
                const Mask x = cut.subset(t) & non_z;
                const int n = popcount(x);
                const Mask legal = counts.x_counts[t] & bits(n+1);
                if (legal == bits(n+1)) continue;
                Mask allowed = 0;
                for (int h = 0; h <= n; ++h)
                    if ((legal>>h) & (legal>>(n-h)) & 1) allowed |= 1u<<h;
                if (!allowed) return false;
                secondary.push_back({x,allowed});
            }
        }
        // The target and the tests are symmetric under exchange of X and Y.
        return split_xy(lowest(non_z),non_z&(non_z-1),0,non_z,blocks);
    }
    bool split_z(Mask yes, Mask free, std::size_t k, const Blocks& blocks) {
        if (++visits > budget) return true;
        if (!propagate(primary,yes,free)) return false;
        if (!free) return test_z(yes,blocks);
        while (!(free & bundles.at(k))) ++k;
        Mask m = free & bundles[k];
        for (Mask v = 0;; v |= lowest(m^v)) {
            if (split_z(yes|v,free^m,k+1,blocks)) return true;
            if (v == m) return false;
        }
    }
public:
    vector<Cut> active;
    void start(const Roots& roots) {
#ifdef A50_CUT_ONLY
        // No copy axes are available in the first pass. Keep small empty.
        return;
#endif
        active.clear();
        groups.clear();
        small.clear();
        std::fill_n(neighborhood,outputs,Mask{0});
        for (Ports p : roots) {
            const Mask x = (p | (p>>outputs)) & all;
            groups.push_back(x);
            if (popcount(x) <= 6) small.push_back(x);
            for (Mask v = x; v; v &= v-1) neighborhood[std::countr_zero(v)] |= x;
        }
    }
    bool monochrome(Mask yes) const {
        for (Mask x : small) if (!(x & ~yes)) return true;
        return false;
    }
    template<class Cells> bool possible(const Cells& cells, Constraints& c) {
#ifdef A50_CUT_ONLY
        return octads.check(c.blocks);
#endif
        if ((c.yes & c.no) || !octads.check(c.blocks)) return false;
        ++serial;
        primary.clear();
        for (Mask s : small) add_test(s,bits(popcount(s)));
        for (const auto& cut : active) {
            const auto& counts = cut.counts();
            if (!counts.constrained) continue;
            for (int t = 1; t <= (cut.h ? 7 : 1); ++t) {
                if (cut.h && !cut.single && (t&1)) continue;
                add_test(cut.subset(t),counts.z_counts[t]);
            }
        }
        Mask free = all ^ (c.yes | c.no);
        if (!propagate(primary,c.yes,free)) return false;
        c.no = all ^ (free | c.yes);
        int kept = 0;
        for (auto t : primary) {
            t.allowed = (t.allowed >> popcount(t.set & c.yes)) & bits(popcount(t.set & free)+1);
            if (!t.allowed) return false;
            t.set &= free;
            if (t.allowed != bits(popcount(t.set)+1)) primary[kept++] = t;
        }
        primary.resize(kept);
        make_bundles(cells);
        visits = 0;
        return split_z(c.yes,free,0,c.blocks);
    }
};
} // namespace bound
