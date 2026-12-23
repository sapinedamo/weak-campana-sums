// Exhaustively list the powerful integers through 2^50 + 23.
// This control uses neither the continued fraction test nor the residue sieve.
#ifdef NDEBUG
#error assertions required
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>

using U = std::uint64_t;

int main() {
    constexpr U cap = U(1) << 50, top = cap + 23;
    std::vector<U> terms;
    terms.reserve(3 * (U(1) << 25));
    for (U b = 1; b*b*b <= top; ++b) {
        bool squarefree = true;
        for (U j = 2; j*j <= b; ++j)
            if (!(b % (j*j))) { squarefree = false; break; }
        if (!squarefree) continue;
        const U coeff = b*b*b;
        for (U y=1; coeff*y*y <= top; ++y)
            terms.push_back(coeff*y*y);
    }
    std::sort(terms.begin(), terms.end());
    assert(std::adjacent_find(terms.begin(), terms.end()) == terms.end());
    U pairs=0, triples=0;
    for (auto mid=terms.begin(); mid!=terms.end() && *mid<cap; ++mid) {
        for (auto lo=mid; lo!=terms.begin();) {
            --lo;
            U step=*mid-*lo;
            if (step > 24) break;
            ++pairs;
            if (std::binary_search(mid+1,terms.end(),*mid+step)) {
                ++triples;
                std::printf("triple %llu %llu %llu\n",(unsigned long long)*lo,
                            (unsigned long long)*mid,(unsigned long long)(*mid+step));
                assert(*mid==25 && step==24);
            }
        }
    }
    assert(triples==1);
    std::printf("terms %zu pairs %llu triples %llu\n",terms.size(),
                (unsigned long long)pairs,(unsigned long long)triples);
}
