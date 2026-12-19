#pragma once
// Quotient multigraphs common to both passes of the proof.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

namespace bound {
using Mask = std::uint32_t;
using Ports = std::uint64_t;
using std::popcount;
using std::vector;
constexpr int outputs = 23;
constexpr int max_groups = 14;
constexpr int max_cycles = 5;
constexpr Mask all = (1u << outputs) - 1;
constexpr Ports marked_ports = (Ports{1} << (2*outputs)) - 1;
constexpr Ports port(int i) { return Ports{1} << i; }
constexpr Ports first(Ports s) { return s & (0-s); }
constexpr Ports opposite(Ports s) { return ((s & all) << outputs) | ((s >> outputs) & all); }
constexpr Mask inside(Ports s) { return s & (s >> outputs) & all; }
constexpr Mask crossing(Ports s) { return (s ^ (s >> outputs)) & all; }
// Positions h and h+23 are the two ends of marked edge h.
// An ordinary component becomes a tree after deleting some trivalent
// vertices (three virtual ports apiece) and cutting the remaining cycles
// (one pair apiece). Six cycles will be excluded on whole components.
// Their bit ranges are disjoint, so the cut cost is additive.
constexpr int pairs_offset = 2*outputs;
constexpr Ports chord(int i) { return port(pairs_offset+i) | port(pairs_offset+max_cycles+i); }
constexpr Ports triple_ports(int i) { return Ports{7} << (pairs_offset+2*max_cycles+3*i); }

constexpr int dim[] = {0,0,0,0,0,0,0,0,1,1,1,1,2,2,3,4,5,5,6,7,8,9,10,11};
// Required number of crossing ordinary bonds for i,j exclusive labels.
constexpr int lower(int i, int j) {
    return 11 - dim[i] - dim[j] - (outputs-i-j);
}

constexpr Mask infinity = 1u<<outputs;
constexpr Mask extended = all | infinity;
constexpr Mask bits(int n) { return (Mask{1} << n)-1; }
constexpr Mask lowest(Mask s) { return s & -s; }
constexpr int dimension(int n) { return n==24 ? 12 : dim[n]; }
constexpr Mask exchange(Mask x) {
    return ((x & 0x55555555u)<<1) | ((x>>1)&0x55555555u);
}
constexpr int split_chords(Ports m) {
    return popcount(((m>>pairs_offset)^(m>>(pairs_offset+max_cycles))) & bits(max_cycles));
}
constexpr int virtual_cost(Ports m) {
    int cost = split_chords(m);
    for (int j = 0; j < max_cycles/2; ++j) {
        const Ports selected = triple_ports(j) & m;
        if (selected && selected != triple_ports(j)) ++cost;
    }
    return cost;
}
static_assert(2*outputs+2*max_cycles+3*(max_cycles/2) <= 64);

using Roots = vector<Ports>;
using Number = std::uint64_t;
#ifdef A50_CUT_ONLY
constexpr int base_groups = 8;  // 23 - 30/2
#else
constexpr int base_groups = 7;  // 23 - 32/2
#endif

// Fill an upper triangle, with a loop counted twice in the degree. For
// every subset of completed rows store the volume and internal edge count.
class Enumeration {
    const int k;
    int capacity[2*outputs+1]{};
    int degree[max_groups]{}, free_ports[max_groups]{};
    int multiplicity[max_groups][max_groups]{};
    vector<int> volume, internal;
    vector<vector<int>> incident;
    std::unordered_set<std::string> seen;

    // Use a permutation to reduce duplicate work. Equality of the full
    // upper triangles certifies isomorphism. A canonical form is unnecessary.
    std::string key() const {
        std::array<int,max_groups> order{}, color{}, fresh{};
        std::array<std::array<int,max_groups+2>,max_groups> signature{};
        std::iota(order.begin(),order.begin()+k,0);
        std::copy(degree,degree+k,color.begin());
        for (int pass = 0; pass < 2; ++pass) {
            for (int i = 0; i < k; ++i) {
                auto& s = signature[i];
                s[0] = color[i];
                s[1] = multiplicity[i][i];
                for (int j = 0; j < k; ++j)
                    s[j+2] = 32*color[j] + multiplicity[i][j];
                std::sort(s.begin()+2,s.begin()+k+2);
            }
            std::stable_sort(order.begin(),order.begin()+k,
                [&](int i,int j){ return signature[i] < signature[j]; });
            fresh[order[0]] = 0;
            for (int j = 1; j < k; ++j) {
                int a = order[j-1], b = order[j];
                fresh[b] = fresh[a] + (signature[a] != signature[b]);
            }
            color = fresh;
        }
        std::string code;
        code.reserve(k*(k+1)/2);
        for (int i = 0; i < k; ++i)
            for (int j = i; j < k; ++j)
                code.push_back(char(multiplicity[order[i]][order[j]]));
        return code;
    }

    void emit() {
        ++graphs;
        if (!seen.insert(key()).second) return;
        Roots root(k);
        int h = 0;
        for (int i = 0; i < k; ++i) {
            for (int j = i; j < k; ++j) {
                for (int t = 0; t < multiplicity[i][j]; ++t) {
                    if (h >= outputs) throw std::logic_error("too many labels");
                    root[i] |= port(h);
                    root[j] |= port(h+outputs);
                    ++h;
                }
            }
        }
        if (h != outputs) throw std::logic_error("too few labels");
        for (int i = 0; i < k; ++i)
            if (popcount(root[i]) != degree[i]) throw std::logic_error("incorrect degree");
        jobs.push_back(std::move(root));
    }

    bool equal_prefix(int i, int j) const {
        if (degree[j] != degree[j-1]) return false;
        for (int h = 0; h < i; ++h)
            if (multiplicity[h][j] != multiplicity[h][j-1]) return false;
        return true;
    }
    void column(int i, int j, int left) {
        if (j == k) {
            if (!left) row(i+1);
            return;
        }
        int high = std::min(left,free_ports[j]);
        if (j>i+1 && equal_prefix(i,j)) high = std::min(high,multiplicity[i][j-1]);
        const int bit = 1<<i;
        for (int s = 0; s < bit; ++s) {
            const int used = internal[s+bit] + incident[j][s];
            high = std::min(high,capacity[volume[s+bit]+degree[j]]-used);
            if (high < 0) return;
        }
        int low = left;
        for (int h = j+1; h < k; ++h) low -= free_ports[h];
        for (int m = std::max(low,0); m <= high; ++m) {
            multiplicity[i][j] = multiplicity[j][i] = m;
            free_ports[j] -= m;
            for (int s = 0; s < bit; ++s) incident[j][s+bit] = incident[j][s]+m;
            column(i,j+1,left-m);
            free_ports[j] += m;
        }
    }
    void row(int i) {
        if (i == k) {
            emit();
            return;
        }
        const int bit = 1<<i;
        int high = free_ports[i]/2;
        for (int s = 0; s < bit; ++s) {
            const int used = internal[s]+incident[i][s];
            high = std::min(high,capacity[volume[s+bit]]-used);
            if (high < 0) return;
        }
        for (int loops = 0; loops <= high; ++loops) {
            multiplicity[i][i] = loops;
            for (int s = 0; s < bit; ++s)
                internal[s+bit] = internal[s]+incident[i][s]+loops;
            column(i,i+1,free_ports[i]-2*loops);
        }
    }
    void list(int i, int minimum, int total) {
        if (i == k) {
            if (total) return;
            ++sequences;
            seen.clear();
            std::copy(degree,degree+k,free_ports);
            for (int s = 1; s < (1<<k); ++s)
                volume[s] = volume[s & (s-1)] + degree[std::countr_zero(unsigned(s))];
            row(0);
            return;
        }
        for (int d = minimum; d*(k-i) <= total; ++d) {
            if (i+1 == k && d != total) continue;
            degree[i] = d;
            list(i+1,d,total-d);
        }
    }
public:
    Number sequences = 0, graphs = 0;
    vector<Roots> jobs;

    explicit Enumeration(int n) : k(n), volume(1<<k), internal(1<<k), incident(k) {
        for (int i = 0; i < k; ++i) incident[i].resize(1<<i);
        for (int i = 0; i <= outputs; ++i) {
            for (int j = 0; j <= outputs-i; ++j) {
                int d = outputs+i-j;
                if (lower(i,j) <= 0) capacity[d] = std::max(capacity[d],i);
            }
        }
        list(0,2,2*outputs);
    }
};

} // namespace bound
