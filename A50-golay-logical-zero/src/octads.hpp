#pragma once
#include "graphs.hpp"

namespace bound {
// A shortening of the extended code on s sites must have dimension >= r.
// Keep implications that force an octad in at most eleven sites, or a
// shortening of dimension two on exactly twelve sites.
enum class Rule : std::uint8_t { none, contains, complement, half };

struct Requirement {
    Rule left = Rule::none, right = Rule::none;
    bool possible = true;
    bool useful() const { return left != Rule::none || right != Rule::none; }

    static Rule infer(int s, int r) {
        if (r <= std::max(0,s-12)) return Rule::none;
        if (s == 12) return r == 2 ? Rule::half : Rule::none;
        return s > 12 ? Rule::complement : Rule::contains;
    }

    // Demand d(A) + d(B) >= total. The two sets may overlap.
    static Requirement make(int a, int b, int total) {
        if (total > dimension(a)+dimension(b)) return {Rule::none, Rule::none, false};
        return {infer(a,total-dimension(b)),infer(b,total-dimension(a)),true};
    }
};

inline bool compatible(Mask a, Mask b) {
    const int t = popcount(a&b);
    return t==0 || t==2 || t==4 || t==8;
}

// Lists are bounded. Dropping a necessary condition only retains extra
// candidates. No branch is rejected because a list reached its capacity.
struct Blocks {
    static constexpr int capacity = 48, pair_capacity = 16;
    Mask sets[capacity]{}, halves[pair_capacity]{};
    int count = 0, pairs = 0;

    bool insert(Mask set) {
        const int size = popcount(set);
        if (size < 8 || size > 11) throw std::logic_error("bad octad container");
        for (int i = 0; i < count;) {
            const Mask other = sets[i], common = set & other;
            if (common == other) return true;
            const int u = popcount(set | other), t = popcount(common);
            if (u < 12) {
                // Distinct octads would use at least twelve coordinates.
                if (t < 8) return false;
                sets[i] = sets[--count];
                if (set != common) {
                    set = common;
                    i = 0;
                }
            } else {
                // Two distinct octads intersect in 0,2,4 positions.
                const int overlap = t >= 4 ? 4 : t >= 2 ? 2 : 0;
                if (t < 8 && u+overlap < 16) return false;
                ++i;
            }
        }
        if (count < capacity) sets[count++] = set;
        return true;
    }

    bool half(Mask set) {
        if (popcount(set) != 12) throw std::logic_error("bad half");
        if (!(set & infinity)) set ^= extended;
        for (int j = 0; j < pairs; ++j) {
            Mask other = halves[j];
            if (set == other) return true;
            int t = popcount(set & other);
            if (t == 1 || t == 11) return false;
            if (t == 2) other ^= extended;
            if (popcount(set & other) == 10) {
                if (!insert(set & other) || !insert(extended ^ (set | other))) return false;
            }
        }
        if (pairs < pair_capacity) halves[pairs++] = set;
        // Removing infinity costs at most one dimension.
        return insert(set & all);
    }

    bool impose(Mask set, Rule rule) {
        if (rule == Rule::none) return true;
        if (rule == Rule::half) return half(set);
        return insert(rule == Rule::complement ? extended ^ set : set);
    }
    bool impose(Mask a, Mask b, const Requirement& r) {
        return r.possible && impose(a,r.left) && impose(b,r.right);
    }
    bool merge(const Blocks& other) {
        for (int i = 0; i < other.count; ++i) if (!insert(other.sets[i])) return false;
        for (int i = 0; i < other.pairs; ++i) if (!half(other.halves[i])) return false;
        return true;
    }
};

// Prune octad domains of size up to binomial(10,8) by pairwise support.
class Octads {
    struct Domain {
        Mask words[45];
        int size;
        bool supports(Mask x) const {
            for (int j = 0; j < size; ++j) if (compatible(words[j],x)) return true;
            return false;
        }
    };
    Domain lists[Blocks::capacity];
    Mask forced[2*Blocks::capacity];
    int known, used;

    bool fits(Mask x, const Blocks& c) const {
        for (int i = 0; i < known; ++i) if (!compatible(x,forced[i])) return false;
        for (int i = 0; i < c.pairs; ++i) {
            const int t = popcount(x & c.halves[i]);
            if (t == 1 || t == 7) return false;
        }
        return true;
    }
    bool prune() {
        bool changed;
        do {
            changed = false;
            for (int i = 0; i < used; ++i) {
                auto& a = lists[i];
                int kept = 0;
                for (int t = 0; t < a.size; ++t) {
                    const Mask x = a.words[t];
                    bool possible = true;
                    for (int j = 0; j < used; ++j) {
                        if (i != j && lists[j].size <= 10 && !lists[j].supports(x)) {
                            possible = false;
                            break;
                        }
                    }
                    if (possible) a.words[kept++] = x;
                }
                if (!kept) return false;
                if (kept < a.size) changed = true;
                a.size = kept;
            }
        } while (changed);
        return true;
    }
public:
    bool check(const Blocks& c) {
        if (c.count <= 1 && !c.pairs) return true;
        known = used = 0;
        for (int i = 0; i < c.count; ++i) {
            Mask x = c.sets[i];
            if (popcount(x) != 8) continue;
            if (!fits(x,c)) return false;
            forced[known++] = x;
        }
        for (int i = 1; i < known && known < 24; ++i) {
            for (int j = 0; j < i && known < 24; ++j) {
                Mask x = forced[i] ^ forced[j];
                if (popcount(x) != 8 || std::find(forced,forced+known,x) != forced+known) continue;
                if (!fits(x,c)) return false;
                forced[known++] = x;
            }
        }
        for (int size : {9,10}) {
            for (int i = 0; i < c.count; ++i) {
                const Mask m = c.sets[i];
                if (popcount(m) != size) continue;
                auto& a = lists[used++];
                a.size = 0;
                for (Mask s = m; s; s &= s-1) {
                    Mask x = m ^ lowest(s);
                    if (size == 9) {
                        if (fits(x,c)) a.words[a.size++] = x;
                    } else {
                        for (Mask t = s & (s-1); t; t &= t-1) {
                            Mask y = x ^ lowest(t);
                            if (fits(y,c)) a.words[a.size++] = y;
                        }
                    }
                }
                if (!a.size) return false;
                if (a.size == 1) forced[known++] = a.words[0];
            }
        }
        return used <= 1 || prune();
    }
};
} // namespace bound
