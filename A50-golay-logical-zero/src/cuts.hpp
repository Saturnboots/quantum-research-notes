#pragma once
#include "axes.hpp"

namespace bound {
// Consequences from one set of crossing forest edges, with all choices of
// colors of the original components. A full buffer discards excess tests.
struct Consequences {
    static constexpr int capacity = 16;
    Cut cuts[capacity];
    Blocks blocks;
    int count = 0;
    Mask yes = 0, no = 0;
    bool bad = false;

    void reset() {
        count = blocks.count = blocks.pairs = 0;
        yes = no = 0;
        bad = false;
    }
    bool add(Mask a, Mask b, Mask single, Mask left, int z) {
        const int i = popcount(a), j = popcount(b), h = popcount(left);
        const auto& entry = table[z][h][i][j];
        if (!entry.possible) return false;
        const Cut cut{single,left,a,std::uint8_t(z),std::uint8_t(h),std::uint8_t(i),std::uint8_t(j)};
        if (!cut.unmeasured(blocks,b)) return false;
        if (entry.constrained) {
            for (int t = 1; t <= (h ? 7 : 1); ++t) {
                if (h && !single && (t&1)) continue;
                const Mask x = cut.subset(t);
                if (entry.z_counts[t] == 1) no |= x;
                if (entry.z_counts[t] == (1u<<popcount(x))) yes |= x;
            }
            if (yes & no) return false;
        }
        if ((entry.constrained || entry.measured_blocks) && count < capacity)
            cuts[count++] = cut;
        return true;
    }

    bool apply(Constraints& c, Axes& axes, bool commit) const {
        if (bad) return false;
        c.yes |= yes;
        c.no |= no;
        if (c.yes & c.no) return false;
        for (int j = 0; j < count; ++j) {
            const auto& cut = cuts[j];
            if (!cut.counts().constrained) continue;
            const Mask fixed = c.yes | c.no;
            if ((cut.left | exchange(cut.left)) & ~fixed) continue;
            const Mask free = cut.single & ~fixed;
            const int n = popcount(free);
            const Mask allowed = cut.legal_singles(c.yes) >> popcount(cut.single & c.yes);
            const Mask options = allowed & bits(n+1);
            if (!options) return false;
            if (options == 1) c.no |= free;
            if (options == (1u<<n)) c.yes |= free;
        }
        if (!c.blocks.merge(blocks)) return false;
        if (commit && count) axes.active.insert(axes.active.end(),cuts,cuts+count);
        return true;
    }
};

class Cuts {
    static constexpr int hash_bits = 12;
    struct Entry {
        Ports key;
        std::uint64_t serial;
        Consequences value;
    };
    vector<Entry> memo = vector<Entry>(1<<hash_bits);
    vector<Ports> colors, components;
    Mask doubles = 0;
    std::uint64_t serial = 0;

    void compute(Consequences& result, Ports change, int z) const {
        result.reset();
        for (Ports pattern : colors) {
            const Ports side = pattern ^ change;
            const Mask x = crossing(side);
            const Mask single = x & ~doubles;
            const Mask ends = x & doubles;
            const Mask both = ends & exchange(ends);
            const Mask left = ends ^ both;
            const Mask a = inside(side) | both;
            const Mask b = all ^ (single | a | left | exchange(left));
            if (!result.add(a,b,single,left,z)) {
                result.bad = true;
                return;
            }
        }
    }
    bool test(Ports change, int n, Constraints& c, bool commit) {
        const int z = n+virtual_cost(change);
        if (z >= 11) return true;
        // Flipping a whole original component merely permutes its colors.
        // All virtual ports belonging to a pair or triple lie in one component.
        Ports m = change & marked_ports;
        for (Ports root : components) if (m & first(root)) m ^= root;
        const Ports key = (Ports(z) << (2*outputs)) | m;
        const auto hash = ((key ^ (key>>27))*0x9e3779b97f4a7c15ULL)>>(64-hash_bits);
        auto& e = memo[hash];
        if (e.serial != serial || e.key != key) {
            e.serial = serial;
            e.key = key;
            compute(e.value,m,z);
        }
#ifdef A50_CUT_ONLY
        if (e.value.bad) return false;
        if (!e.value.blocks.count && !e.value.blocks.pairs) return true;
        return c.blocks.merge(e.value.blocks);
#else
        return e.value.apply(c,axes,commit);
#endif
    }

public:
    Axes axes;

    bool start(const Roots& roots, Constraints& c) {
        ++serial;
        unsigned p = 0;
        for (Ports x : roots) {
            if (popcount(x) != 2) break;
            if (p >= max_pairs || x != (Ports{3} << (2*p)))
                throw std::logic_error("degree-two order");
            ++p;
        }
        if (p == roots.size()) throw std::logic_error("missing component");
        doubles = bits(2*p);
        components.assign(roots.begin()+p,roots.end());
        colors.resize(1u << (components.size()-1));
        colors[0] = 0;
        for (unsigned t = 1; t < colors.size(); ++t)
            colors[t] = colors[t & (t-1)] | components[std::countr_zero(t)];
        axes.start(roots);
        return test(0,0,c,true);
    }
    bool check(Ports arm, const vector<Ports>& fixed, Constraints& c, bool commit) {
        if (split_chords(arm) > 1) return false;
        if (!test(arm,1,c,commit)) return false;
        const int n = int(fixed.size());
        for (int i = n-1; i >= 0; --i)
            if (!test(arm^fixed[i],2,c,commit)) return false;
        for (int i = n-1; i > 0; --i) {
            const Ports m = arm^fixed[i];
            for (int j = i-1; j >= 0; --j)
                if (!test(m^fixed[j],3,c,commit)) return false;
        }
        return !axes.monochrome(c.yes);
    }
};
} // namespace bound
