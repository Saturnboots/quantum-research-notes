#pragma once
#include "octads.hpp"

namespace bound {
// Separated pairs with a Z near the left / right endpoint have counts a,b.
// There are at most 11 pairs, and a+b <= 11.
constexpr int pair_index(int a, int b) { return (a+b)*(a+b+1)/2+a; }
constexpr int max_pairs = outputs/2;
constexpr int sides = outputs+1;

struct CountsTable {
    // The three disjoint sets are the single crossings, the left endpoints
    // of split pairs and their right endpoints.  Indices 1..7 are unions.
    Mask z_counts[8]{}, x_counts[8]{};
    static constexpr int states = pair_index(max_pairs,0)+1;
    Mask singles[states]{};
    Mask on_z[states]{}, on_other[states]{};
    bool possible = false;
    bool constrained = false;
    bool ordinary_blocks = false;
    bool measured_blocks = false;
};

inline CountsTable table[11][max_pairs+1][sides][sides];
inline Requirement plain[11][sides][sides];
inline Requirement measured[11][sides][sides][sides];

// For fixed i,j before assigning h intermediate vertices, tabulate the
// possible counts after all choices. Moving a midpoint to the left changes
// the number of crossings of a given axis by -1, +1, or 0.
inline void prepare_counts(int z, int h, int i, int j) {
    const int s = outputs-2*h-i-j;
    auto& entry = table[z][h][i][j];
    for (int t = 0; t <= h; ++t) {
        const auto& r = plain[z][i+t][j+h-t];
        if (!r.possible) return;
        entry.ordinary_blocks |= r.useful();
    }
#ifdef A50_CUT_ONLY
    // The first pass stops before using any Pauli or adjacent-axis test.
    entry.possible = true;
    return;
#endif
    Mask z_ok[12][12]{}, x_ok[12][12]{};
    for (int a = 0; a <= h; ++a) {
        for (int b = 0; a+b <= h; ++b) {
            Mask counts[12]{1u<<a};
            for (int k = 0; k < h; ++k) {
                for (int t = k; t >= 0; --t) {
                    if (k < a) counts[t+1] |= counts[t]>>1;
                    else if (k < a+b) counts[t+1] |= counts[t]<<1;
                    else counts[t+1] |= counts[t];
                }
            }
            for (int m = 0; m <= s; ++m) {
                bool allow_z = true, allow_x = true;
                bool z_blocks = false, x_blocks = false;
                for (int t = 0; t <= h; ++t) {
                    const auto* tests = measured[z][i+t][j+h-t];
                    for (Mask q = counts[t]; q; q &= q-1) {
                        const int v = m+std::countr_zero(q);
                        allow_z &= tests[v].possible;
                        allow_x &= tests[h+s-v].possible;
                        z_blocks |= tests[v].useful();
                        x_blocks |= tests[h+s-v].useful();
                    }
                }
                if (allow_z) z_ok[a][b] |= 1u<<m;
                if (allow_x) x_ok[a][b] |= 1u<<m;
                const int cell = pair_index(a,b);
                if (!allow_z || z_blocks) entry.on_z[cell] |= 1u<<m;
                if (!allow_x || x_blocks) entry.on_other[cell] |= 1u<<m;
                entry.measured_blocks |= z_blocks || x_blocks || !allow_z || !allow_x;
            }
            if ((z_ok[a][b] & x_ok[a][b]) != bits(s+1)) entry.constrained = true;
        }
    }
    if (!entry.constrained) {
        entry.possible = true;
        return;
    }

    // Endpoint counts for Z, X and Y are (a,b), (c,d), (h-a-c,h-b-d).
    // No pair is monochromatic, so each row sum is at most h.
    for (int a = 0; a <= h; ++a) for (int b = 0; a+b <= h; ++b) {
        for (int c = 0; c+a <= h; ++c) for (int d = 0; d+b <= h; ++d) {
            if (c+d > h || a+b+c+d < h) continue;
            const Mask x = x_ok[c][d], y = x_ok[h-a-c][h-b-d];
            for (Mask q = z_ok[a][b]; q; q &= q-1) {
                const int m = std::countr_zero(q);
                for (int v = 0; v <= s-m; ++v) {
                    if (!((x>>v) & (y>>(s-m-v)) & 1)) continue;
                    entry.possible = true;
                    entry.singles[pair_index(a,b)] |= 1u<<m;
                    for (int t = 1; t <= 7; ++t) {
                        const int nz = ((t&1)?m:0) + ((t&2)?a:0) + ((t&4)?b:0);
                        const int nx = ((t&1)?v:0) + ((t&2)?c:0) + ((t&4)?d:0);
                        entry.z_counts[t] |= 1u<<nz;
                        entry.x_counts[t] |= 1u<<nx;
                    }
                }
            }
        }
    }
}

inline void prepare() {
    for (int z = 0; z <= 10; ++z) {
        for (int i = 0; i <= outputs; ++i) {
            for (int j = 0; i+j <= outputs; ++j) {
                plain[z][i][j] = Requirement::make(i,j,i+j-12-z);
                for (int t = 0; t <= outputs-i-j; ++t)
                    measured[z][i][j][t] = Requirement::make(i+t+1,outputs-j-t,i-z);
            }
        }
        for (int h = 0; h <= max_pairs; ++h)
            for (int i = 0; i+2*h <= outputs; ++i)
                for (int j = 0; i+j+2*h <= outputs; ++j)
                    prepare_counts(z,h,i,j);
    }
}

// The double-edge midpoints with equal far colors are assigned that color.
// Only split pairs need both choices. Left and exchange(left) are the two
// sets of labels of the split pairs. A subset v moves to the left.
struct Cut {
    Mask single, left, inside_left;
    std::uint8_t z,h,i,j;
    const CountsTable& counts() const { return table[z][h][i][j]; }

    Mask subset(int t) const {
        return ((t&1)?single:0) | ((t&2)?left:0) | ((t&4)?exchange(left):0);
    }
    Mask legal_singles(Mask z_axis) const {
        if (!counts().constrained) return bits(popcount(single)+1);
        const int a = popcount(left & z_axis), b = popcount(exchange(left) & z_axis);
        if (a+b > h) return 0;
        return counts().singles[pair_index(a,b)];
    }
    bool unmeasured(Blocks& result, Mask inside_right) const {
        if (!counts().ordinary_blocks) return true;
        for (Mask v = left;; v = (v-1)&left) {
            const int t = popcount(v);
            const auto& r = plain[z][i+t][j+h-t];
            if (!result.impose(inside_left|v,inside_right|exchange(left^v),r)) return false;
            if (!v) return true;
        }
    }
    bool condition(Blocks& result, Mask axis, bool non_z = false) const {
        const auto& entry = counts();
        if (!entry.measured_blocks) return true;
        // Skip the 2^h midpoint assignments if all their tests are vacuous.
        const int a_count = popcount(axis & left);
        const int b_count = popcount(axis & exchange(left));
        if (a_count+b_count > h) return false;
        const int cell = pair_index(a_count,b_count);
        const Mask work = non_z ? entry.on_other[cell] : entry.on_z[cell];
        if (!((work>>popcount(axis & single)) & 1)) return true;
        const Mask selected = non_z ? all^axis : axis;
        for (Mask v = left;; v = (v-1)&left) {
            const int t = popcount(v);
            const Mask cross = single | (left^v) | exchange(v);
            const Mask m = selected & cross;
            const Mask a = inside_left | v;
            const auto& r = measured[z][i+t][j+h-t][popcount(m)];
            if (!result.impose(a|m|infinity,a|(cross^m),r)) return false;
            if (!v) return true;
        }
    }
};
} // namespace bound
