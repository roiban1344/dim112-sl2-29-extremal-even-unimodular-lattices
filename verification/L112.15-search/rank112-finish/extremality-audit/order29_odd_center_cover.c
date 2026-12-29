/* Enumerate the 29-cycle parity profiles up to translation, including a check mode. */
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

enum { positions = 29, pairs = 14, signatures = 1 << pairs };
static const uint32_t mask = (UINT32_C(1) << positions) - 1;
static unsigned canonical[signatures];
static uint8_t bits[positions+1], enabled[signatures], narrowed[signatures], essential[signatures];
static uint32_t square_neighbors[positions];
static uint64_t visited, hard, unhit;
static unsigned verify_mode, difference_mode, difference_verify, essential_mode;

static uint32_t multiply(uint32_t pattern, unsigned factor, unsigned width, unsigned folding) {
    uint32_t result = 0;
    while (pattern) {
        unsigned bit = (unsigned)__builtin_ctz(pattern);
        pattern &= pattern - 1;
        unsigned k = (factor * (bit + folding)) % positions;
        if (folding && k > pairs) k = positions - k;
        assert(k >= folding && k - folding < width);
        result |= UINT32_C(1) << (k-folding);
    }
    return result;
}

static uint32_t rotate(uint32_t pattern, unsigned i) {
    return i ? ((pattern << i) & mask) | (pattern >> (positions-i)) : pattern;
}

static uint32_t reverse(uint32_t pattern) {
    pattern = ((pattern >> 1) & 0x55555555U) | ((pattern & 0x55555555U) << 1);
    pattern = ((pattern >> 2) & 0x33333333U) | ((pattern & 0x33333333U) << 2);
    pattern = ((pattern >> 4) & 0x0f0f0f0fU) | ((pattern & 0x0f0f0f0fU) << 4);
    return rotate(__builtin_bswap32(pattern) >> (32-positions), 1);
}

static int balanced_bipartite(uint32_t vertices, uint32_t anchors) {
    uint32_t possible = 1;
    uint32_t present = 0, color[2] = {0,0};
    const unsigned wanted = (unsigned)__builtin_popcount(vertices)/2;
    while (vertices & ~present) {
        uint32_t start = vertices & ~present;
        start &= -start;
        uint32_t frontier = start, component = start;
        color[0] |= start;
        unsigned parity = 0;
        while (frontier) {
            uint32_t adjacent = 0;
            for (uint32_t active = frontier; active; active &= active-1) {
                unsigned i = (unsigned)__builtin_ctz(active);
                adjacent |= square_neighbors[i] & ((anchors >> i)&1 ? vertices : anchors);
            }
            if (adjacent & color[parity]) return 0;
            parity ^= 1;
            frontier = adjacent & ~component;
            color[parity] |= frontier;
            component |= frontier;
        }
        present |= component;
        unsigned first = (unsigned)__builtin_popcount(component & color[0]);
        unsigned second = (unsigned)__builtin_popcount(component & color[1]);
        possible = (possible << first) | (possible << second);
    }
    return (int)((possible >> wanted) & 1);
}

static void difference_case(uint32_t pattern, uint32_t reflected) {
    if (__builtin_popcount(pattern) < 4) return;
    uint32_t anchors = 0;
    unsigned candidates[positions], count = 0;
    int accepted = 0;
    for (uint32_t centers=pattern; centers; centers &= centers-1) {
        unsigned c = (unsigned)__builtin_ctz(centers);
        uint32_t delta = rotate(pattern,c ? positions-c : 0) ^ rotate(reflected,c);
        unsigned key = canonical[(delta >> 1)&(signatures-1)];
        if (!enabled[key]) continue;
        anchors |= UINT32_C(1)<<c;
        accepted |= narrowed[key];
        unsigned repeated = 0;
        for (unsigned i=0;i<count;i++) repeated |= candidates[i] == key;
        if (!repeated) candidates[count++] = key;
    }
    assert(anchors && count);
    if (difference_verify && accepted) return;
    if (!balanced_bipartite(pattern,anchors)) return;
    hard++;
    if (difference_verify) {
        if (!unhit) fprintf(stderr,"first missed balanced parity profile %08x\n",pattern);
        unhit++;
        return;
    }
    printf("%08x",pattern);
    for (unsigned i=0;i<count;i++) printf("\t%u",candidates[i]);
    putchar('\n');
}

static void visit(uint32_t pattern) {
    if (!pattern || (__builtin_popcount(pattern) & 1)) return;
    visited++;
    uint32_t reflected = reverse(pattern);
    if (difference_mode) {
        difference_case(pattern,reflected);
        return;
    }
    unsigned candidates[positions], count = 0;
    unsigned only = signatures;
    for (uint32_t centers = pattern; centers; centers &= centers-1) {
        unsigned center = (unsigned)__builtin_ctz(centers);
        unsigned back = center ? positions-center : 0;
        uint32_t difference = rotate(pattern,back) ^ rotate(reflected,center);
        unsigned syndrome = (difference >> 1) & (signatures-1);
        unsigned key = canonical[syndrome];
        assert(__builtin_popcount(difference) == 2*__builtin_popcount(syndrome));
        if (enabled[key]) {
            if (!essential_mode) return;
            if (only == signatures) only = key;
            else if (key != only) return;
        }
        if (__builtin_popcount(syndrome)==7) {
            unsigned present = 0;
            for (unsigned i=0;i<count;i++) present |= candidates[i]==key;
            if (!present) candidates[count++]=key;
        }
    }
    if (only < signatures) {
        essential[only] = 1;
        return;
    }
    if (verify_mode) {
        if (!unhit) fprintf(stderr,"first missed parity profile %08x\n",pattern);
        unhit++;
    } else {
        assert(count);
        hard++;
        printf("%08x",pattern);
        for (unsigned i=0;i<count;i++) printf("\t%u",candidates[i]);
        putchar('\n');
    }
}

static void necklaces(unsigned index, unsigned period, uint32_t pattern) {
    if (index > positions) {
        if (positions % period == 0) visit(pattern);
        return;
    }
    bits[index] = bits[index-period];
    necklaces(index+1,period,pattern | ((uint32_t)bits[index] << (index-1)));
    if (!bits[index-period]) {
        bits[index] = 1;
        necklaces(index+1,index,pattern | (UINT32_C(1) << (index-1)));
    }
}

static void read_signatures(const char *name, uint8_t *destination) {
    FILE *input=fopen(name,"r");
    assert(input);
    unsigned s;
    int status;
    while ((status=fscanf(input,"%u",&s))==1) {
        assert(s<signatures && canonical[s]==s && !destination[s]);
        destination[s]=1;
    }
    assert(status==EOF);
    fclose(input);
}

int main(int argc,char **argv) {
    for (unsigned i=0;i<positions;i++)
        assert(reverse(UINT32_C(1)<<i) == multiply(UINT32_C(1)<<i,positions-1,positions,0));
    for (unsigned s=0;s<signatures;s++) {
        unsigned v=s, best=s;
        for (unsigned j=1;j<=pairs;j++) {
            v=multiply(v,2,pairs,1);
            if (v<best) best=v;
        }
        assert(v==s);
        canonical[s]=best;
    }
    difference_mode=(argc>=2 && strcmp(argv[1],"--square-cases")==0);
    if (difference_mode) {
        assert(argc==3 || argc==4);
        read_signatures(argv[2],enabled);
        difference_verify=(argc==4);
        if (difference_verify) {
            read_signatures(argv[3],narrowed);
            for (unsigned s=0;s<signatures;s++) {
                assert(!narrowed[s] || enabled[s]);
                if (canonical[s]==s && (__builtin_popcount(s)==1 || __builtin_popcount(s)==3))
                    assert(narrowed[s]); /* The exceptional three-to-one profile has at most this weight. */
            }
        }
        for (unsigned i=0;i<positions;i++)
            for (unsigned j=1;j<positions;j++)
                square_neighbors[i] |= UINT32_C(1)<<((i+j*j)%positions);
    } else if (argc==3 && strcmp(argv[1],"--essential")==0) {
        essential_mode=verify_mode=1;
        read_signatures(argv[2],enabled);
    } else if (argc==2) {
        verify_mode=1;
        read_signatures(argv[1],enabled);
    } else {
        assert(argc==1);
        for (unsigned s=0;s<signatures;s++)
            if (__builtin_popcount(s)<=5) enabled[canonical[s]]=1;
    }
    necklaces(1,1,0);
    assert(visited==((UINT64_C(1) << (positions-1))-1)/positions);
    if (essential_mode) {
        unsigned fixed=0, flexible=0;
        for (unsigned s=0;s<signatures;s++) {
            if (essential[s]) fixed++;
            else if (enabled[s]) {
                printf("%u\n",s);
                flexible++;
            }
        }
        fprintf(stderr,"Essential selected classes %u; individually redundant %u.\n",fixed,flexible);
    }
    fprintf(stderr,"Verified %llu translation classes; hard profiles %llu; missed %llu.\n",
            (unsigned long long)visited,(unsigned long long)hard,(unsigned long long)unhit);
    return unhit != 0;
}
