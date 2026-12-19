#pragma once
#include "cuts.hpp"
// Centroid decomposition and orbit representatives for trivalent trees.
#include <functional>
#include <climits>
#include <memory>
#include <utility>

namespace bound {

// Each cell will eventually become a trivalent tree. An old tree edge
// occupies one slot, represented by all the ports on its far side.
struct Cell {
    Ports whole, direct;
    vector<Ports> branches;
    int degree() const { return popcount(direct) + int(branches.size()); }
};

struct State {
    vector<Cell> cells;
    vector<Ports> fixed;
    Constraints constraints;

    void split(int v, Ports arm) {
        Cell& center = cells[v];
        Cell leaf{center.whole, center.direct & arm, {}};
        center.direct &= ~arm;
        int kept = 0;
        for (Ports side : center.branches) {
            if (side & arm) {
                if ((side & arm) != side) throw std::logic_error("crossing tree edges");
                leaf.branches.push_back(side);
            } else center.branches[kept++] = side;
        }
        center.branches.resize(kept);
        center.branches.push_back(arm);
        leaf.branches.push_back(center.whole ^ arm);
        if (leaf.degree() < 3 || center.degree() < 3) throw std::logic_error("bad split");
        cells.push_back(std::move(leaf));
        fixed.push_back(arm);
    }
};

// For a group of interchangeable bundles, a subset is specified up to
// permutation by its nonincreasing counts. When joining two subsets, fix
// the first one and permute the second within the group.
using Counts = std::array<std::uint8_t,outputs>;
struct Matching { int sum; Counts second; };

class Shapes {
    int width, copies;
    vector<Counts> counts;
    vector<int> complement_id;
    vector<vector<Matching>> options;

    void generate(Counts& x, int i, int limit) {
        if (i == copies) {
            counts.push_back(x);
            return;
        }
        for (int j = 0; j <= limit; ++j) {
            x[i] = std::uint8_t(j);
            generate(x,i+1,j);
        }
    }
    int id(const Counts& a) const {
        auto it = std::lower_bound(counts.begin(),counts.end(),a);
        if (it == counts.end() || *it != a) throw std::logic_error("missing shape");
        return int(it-counts.begin());
    }
    void joins(int i, const Counts& a, Counts& b, int* available, vector<Matching>& out) {
        if (i == copies) {
            Counts sum{};
            for (int h = 0; h < copies; ++h) sum[h] = a[h]+b[h];
            std::sort(sum.begin(),sum.begin()+copies,std::greater<>());
            out.push_back({id(sum),b});
            return;
        }
        int top = width-a[i];
        if (i && a[i] == a[i-1]) top = std::min(top,int(b[i-1]));
        for (int v = 0; v <= top; ++v) {
            if (!available[v]) continue;
            --available[v];
            b[i] = std::uint8_t(v);
            joins(i+1,a,b,available,out);
            ++available[v];
        }
    }
public:
    int radix() const { return int(counts.size()); }
    int complement(int x) const { return complement_id[x]; }
    const Counts& at(int id) const { return counts[id]; }
    bool simple() const { return options.empty(); }
    const vector<Matching>& matches(int a, int b) const { return options[a*radix()+b]; }

    Shapes(int n, int r) : width(n), copies(r) {
        Counts x{};
        generate(x,0,n);
        if (radix() > 1024) throw std::logic_error("unexpected shape count");
        for (const auto& a : counts) {
            Counts b{};
            for (int i = 0; i < r; ++i) b[i] = n-a[r-1-i];
            complement_id.push_back(id(b));
        }
        if (width == 1 || copies == 1) return;
        options.resize(radix()*radix());
        for (int i = 0; i < radix(); ++i) {
            for (int j = 0; j < radix(); ++j) {
                int available[outputs+1]{};
                for (int h = 0; h < r; ++h) ++available[counts[j][h]];
                Counts b{};
                joins(0,counts[i],b,available,options[i*radix()+j]);
            }
        }
    }
};

struct Group {
    // Marked edges to a fixed neighbor, a loop, a chord, or a fixed branch.
    enum Kind { neighbor, loop, cycle, branch, loose };
    Kind kind;
    int width, target;
    vector<Ports> items;
    int stride = 0;
    const Shapes* shapes = nullptr;

    void initialize(int& product) {
        static thread_local std::unique_ptr<Shapes> data[outputs+1][outputs+1];
        if (width > outputs || items.size() > outputs) throw std::logic_error("oversized bundle");
        auto& table = data[width][items.size()];
        if (!table) table = std::make_unique<Shapes>(width,int(items.size()));
        shapes = table.get();
        stride = product;
        if (product > INT_MAX/shapes->radix()) throw std::logic_error("too many subsets");
        product *= shapes->radix();
    }
    int digit(int code) const { return (code/stride) % shapes->radix(); }
    Ports take(int i, int k) const {
        const Ports m = items[i];
        if (k == width) return m;
        Ports rest = m;
        for (int j = 0; j < k; ++j) rest &= rest-1;
        return m ^ rest;
    }
    Ports representative(int digit) const {
        const Counts& counts = shapes->at(digit);
        Ports m = 0;
        for (int i = 0; i < int(items.size()) && counts[i]; ++i) m |= take(i,counts[i]);
        return m;
    }
};

class Partition {
    const vector<Cell>& cells;
    bool twins(int u, int v) const {
        const Cell& a = cells[u];
        const Cell& b = cells[v];
        if (!a.branches.empty() || !b.branches.empty() || a.degree()>3 || b.degree()>3) return false;
        if ((a.direct | b.direct) & ~marked_ports) return false;
        const Ports x = opposite(a.direct), y = opposite(b.direct);
        for (const auto& c : cells) {
            if (popcount(c.direct & x) != popcount(c.direct & y)) return false;
        }
        return true;
    }
    void add(Group::Kind kind, Ports mask, int v = -1) {
        int width = kind == Group::branch ? 1 : popcount(mask);
        if (kind != Group::branch && kind != Group::loose) {
            for (auto& g : groups) {
                if (g.kind != kind || g.width != width) continue;
                if (kind == Group::neighbor && !twins(v,g.target)) continue;
                g.items.push_back(mask);
                return;
            }
        }
        groups.push_back({kind,width,v,{mask}});
    }
public:
    vector<Group> groups;
    int product = 1;
    Partition(const State& state, int v) : cells(state.cells) {
        const auto& cell = cells[v];
        for (int i = 0; i < int(cells.size()); ++i) {
            if (i == v) continue;
            const Ports m = cell.direct & opposite(cells[i].direct);
            if (m) add(Group::neighbor,m,i);
        }
        for (Mask x = inside(cell.direct); x; x &= x-1)
            add(Group::loop,first(x) | (first(x) << outputs));
        for (int i = 0; i < max_cycles; ++i) {
            Ports m = cell.direct & chord(i);
            if (m) add(m == chord(i) ? Group::cycle : Group::loose,m);
        }
        // Virtual ports left by deleting a trivalent vertex form one
        // interchangeable bundle. Different triples are kept distinct.
        for (int i = 0; i < max_cycles/2; ++i) {
            const Ports m = cell.direct & triple_ports(i);
            if (m) add(Group::loose,m);
        }
        for (Ports x : cell.branches) add(Group::branch,x);
        int degree = 0;
        for (auto& g : groups) {
            g.initialize(product);
            degree += g.width*int(g.items.size());
        }
        if (degree != cell.degree()) throw std::logic_error("lost a port");
    }
    Ports representative(int code) const {
        Ports m = 0;
        for (const auto& g : groups) m |= g.representative(g.digit(code));
        return m;
    }
    int complement(int code) const {
        int result = 0;
        for (const auto& g : groups) result += g.stride*g.shapes->complement(g.digit(code));
        return result;
    }
};

struct Arm {
    int code;
    Ports ports;
};
using Triple = std::array<Ports,3>;
struct Choice {
    int vertex = -1;
    std::uint64_t score = UINT64_MAX;
    vector<Triple> candidates;
};

class Branches {
    const State& state;
    const Cell& cell;
    const int d;
    Cuts& cuts;
    Partition partition;
    vector<int> seen;
    vector<Arm> arms;
    vector<int> begin;
    vector<Triple> triples;
    vector<bool> largest;
    int distinct = 0;

    void store(int id, Ports x) {
        seen[id] = int(arms.size());
        arms.push_back({id,x});
    }
    void combine(int code) {
        if (seen[code] != -1) return;
        const Ports x = partition.representative(code);
        auto test = state.constraints;
        if (cuts.check(x,state.fixed,test,false)) store(code,x);
        else seen[code] = -2;
    }
    void finish(int i, int j, int code, Ports second, int size) {
        const int other = partition.complement(code);
        const int k = seen[other];
        if (k < begin[d-size] || k >= begin[d-size+1]) return;
        if (k < j) return;
        // If the centroid edge is balanced, either end is a centroid.
        if (size*2 == d && other > code) return;
        if (!largest[k]) {
            largest[k] = true;
            ++distinct;
        }
        Ports first_arm = arms[i].ports;
        if (first_arm & second) throw std::logic_error("overlapping arms");
        Ports third = cell.whole ^ first_arm ^ second;
        // The largest arm always has size >= 2. Singletons need no split.
        triples.push_back({third,j >= begin[2] ? second : 0,i >= begin[2] ? first_arm : 0});
    }
    template<bool complete>
    void merge(int i, int j, int pos, int sum, Ports second, int size) {
        const auto& groups = partition.groups;
        for (int h = pos; h < int(groups.size()); ++h) {
            const Group& g = groups[h];
            const auto& shapes = *g.shapes;
            int a = g.digit(arms[i].code), b = g.digit(arms[j].code);
            if (!a || !b || shapes.simple()) {
                if (a+b >= shapes.radix()) return;
                sum += (a+b)*g.stride;
                if constexpr (complete) {
                    if (b) second |= g.representative(a+b) ^ g.representative(a);
                }
                continue;
            }
            for (const auto& join : shapes.matches(a,b)) {
                Ports extra = 0;
                if constexpr (complete) {
                    const auto& left = shapes.at(a);
                    for (int t = 0; t < int(g.items.size()); ++t)
                        extra |= g.take(t,left[t]+join.second[t]) ^ g.take(t,left[t]);
                }
                merge<complete>(i,j,h+1,sum+join.sum*g.stride,second|extra,size);
            }
            return;
        }
        if constexpr (complete) finish(i,j,sum,second,size);
        else combine(sum);
    }
public:
    Branches(const State& s, int v, Cuts& tests)
        : state(s), cell(s.cells[v]), d(cell.degree()), cuts(tests),
          partition(s,v), seen(partition.product,-1), begin(d+2) {}

    bool choose(int v, Choice& best) {
        for (const auto& g : partition.groups) {
            const Ports x = g.representative(1);
            store(g.stride,x);
        }
        begin[2] = int(arms.size());
        for (int size = 2; size <= d/2; ++size) {
            for (int a = 1; a <= size/2; ++a) {
                const int b = size-a;
                for (int i = begin[a]; i < begin[a+1]; ++i) {
                    for (int j = a==b ? i : begin[b]; j < begin[b+1]; ++j) {
                        merge<false>(i,j,0,0,0,size);
                    }
                }
            }
            begin[size+1] = int(arms.size());
            if (size == 2 && begin[2] == begin[3]) return false;
        }
        largest.resize(arms.size());
        // a <= b <= d-a-b <= d/2. Within equal sizes use arm order.
        for (int a = 1; a <= d/3; ++a) {
            for (int b = std::max(a,(d+1)/2-a); b <= (d-a)/2; ++b) {
                for (int i = begin[a]; i < begin[a+1]; ++i) {
                    for (int j = a==b ? i : begin[b]; j < begin[b+1]; ++j)
                        merge<true>(i,j,0,0,0,a+b);
                }
            }
        }
        if (triples.empty()) return false;
        // This score affects only the choice of which cell to split.
        const int k = int(state.cells.size()-state.fixed.size());
        std::uint64_t score = std::uint64_t(distinct) << 32;
        for (int t = 0; t < (k <= 8 ? 7 : 4); ++t) score /= d;
        if (score < best.score) best = {v,score,std::move(triples)};
        return true;
    }
};
} // namespace bound
