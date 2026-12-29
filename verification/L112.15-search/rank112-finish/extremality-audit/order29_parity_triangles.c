/* Exact covers of odd positions by triangles, represented as pairs of 14-bit masks. */
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

enum { N = 29, S = 14, M = 1 << S };
static const uint32_t mask = (UINT32_C(1) << N) - 1;
static uint8_t a[N+1], square[N], inverse[N];
static uint32_t dilation[N][4][256];
static uint8_t allowed[2][1 << (2*S-3)];
static uint64_t necklace_count, affine_count, symmetric_count, edges[2], triangles[4];
static int checking;

static uint32_t shift(uint32_t x,unsigned n) {
    return n ? ((x<<n)&mask)|(x>>(N-n)) : x;
}

static uint32_t transform(uint32_t x,unsigned t) {
    const uint32_t (*p)[256] = dilation[t];
    return p[0][x&255]|p[1][(x>>8)&255]|p[2][(x>>16)&255]|p[3][x>>24];
}

static int rotation_less(uint32_t x,uint32_t limit) {
    for (unsigned j=0;j<N;j++)
        if (shift(x,j)<limit) return 1;
    return 0;
}

static unsigned signature(uint32_t x,unsigned center) {
    const uint32_t y=shift(x,center ? N-center : 0);
    const uint32_t r=transform(y,N-1);
    return (unsigned)((y^r)>>1)&(M-1);
}

static unsigned edge(uint32_t x,unsigned u,unsigned v,int write) {
    unsigned d=(v+N-u)%N;
    unsigned cls=!square[d];
    unsigned dist=cls+1;
    unsigned factor=dist*inverse[d]%N;
    assert(square[factor]);
    uint32_t y=transform(shift(x,u ? N-u : 0),factor);
    assert((y&(1U|(1U<<dist)))==(1U|(1U<<dist)));
    unsigned left=signature(y,0),right=signature(y,dist);
    assert((__builtin_popcount(left)&1)&&(__builtin_popcount(right)&1));
    unsigned p=(left<<S)|right;
    uint8_t *spot=&allowed[cls][p>>3];
    uint8_t bit=(uint8_t)(1U<<(p&7));
    unsigned present=(*spot&bit)!=0;
    if (write && !present) {
        *spot|=bit;
        ++edges[cls];
    }
    return present;
}

static unsigned mark_triangle(uint32_t x,unsigned i,unsigned j,unsigned k,int write) {
    unsigned count=0;
    count+=edge(x,i,j,write);
    count+=edge(x,j,i,write);
    count+=edge(x,i,k,write);
    count+=edge(x,k,i,write);
    count+=edge(x,j,k,write);
    count+=edge(x,k,j,write);
    return count;
}

static void visit(uint32_t x) {
    unsigned weight=__builtin_popcount(x);
    if (!weight || (weight&1)) return;
    ++necklace_count;
    assert(!rotation_less(x,x));
    for (unsigned k=2;k<N;k++)
        if (square[k] && rotation_less(transform(x,k),x)) return;
    ++affine_count;
    uint32_t reflected=transform(x,N-1);
    for (unsigned j=0;j<N;j++)
        if (shift(reflected,j)==x) {
            ++symmetric_count;
            return;
        }
    assert(weight>=4);
    unsigned pos[N],counts[N],length=0;
    for (uint32_t remaining=x;remaining;remaining&=remaining-1) {
        unsigned j=(unsigned)__builtin_ctz(remaining);
        pos[length]=j;
        counts[length++]=__builtin_popcount(signature(x,j));
    }
    unsigned u=0,v=0,w=0,best=1000,rank=4;
    for (unsigned i=0;i<length;i++)
        for (unsigned j=i+1;j<length;j++)
            for (unsigned k=j+1;k<length;k++) {
                if (checking) {
                    if (mark_triangle(x,pos[i],pos[j],pos[k],0)==6) return;
                    continue;
                }
                unsigned cls=3-square[pos[j]-pos[i]]-square[pos[k]-pos[i]]-square[pos[k]-pos[j]];
                unsigned score=100*cls+counts[i]+counts[j]+counts[k];
                if (score<best) {
                    best=score;
                    u=pos[i];v=pos[j];w=pos[k];rank=cls;
                }
            }
    assert(!checking && rank<=3);
    ++triangles[rank];
    mark_triangle(x,u,v,w,1);
}

static void necklaces(unsigned i,unsigned period,uint32_t current) {
    if (i>N) {
        if (!(N%period)) visit(current);
        return;
    }
    a[i]=a[i-period];
    necklaces(i+1,period,current|((uint32_t)a[i]<<(N-i)));
    if (!a[i-period]) {
        a[i]=1;
        necklaces(i+1,i,current|(UINT32_C(1)<<(N-i)));
    }
}

int main(int argc,char **argv) {
    assert(argc==3 || (argc==4 && !strcmp(argv[1],"--verify")));
    checking=argc==4;
    for (unsigned i=1;i<N;i++) {
        square[i*i%N]=1;
        for (unsigned j=1;j<N;j++)
            if (i*j%N==1) inverse[i]=j;
        for (unsigned k=0;k<4;k++)
            for (unsigned b=0;b<256;b++)
                for (unsigned bit=0;bit<8 && 8*k+bit<N;bit++)
                    if ((b>>bit)&1) dilation[i][k][b]|=UINT32_C(1)<<(i*(8*k+bit)%N);
    }
    assert(square[1] && !square[2] && square[N-1]);
    if (checking)
        for (unsigned i=0;i<2;i++) {
            FILE *f=fopen(argv[i+2],"rb");
            assert(f && fread(allowed[i],1,sizeof allowed[i],f)==sizeof allowed[i]);
            assert(fgetc(f)==EOF);
            fclose(f);
        }
    necklaces(1,1,0);
    assert(necklace_count==((UINT64_C(1)<<(N-1))-1)/N);
    fprintf(stderr,"Translation classes %llu; affine classes %llu; reflective classes %llu.\n",
            (unsigned long long)necklace_count,(unsigned long long)affine_count,
            (unsigned long long)symmetric_count);
    if (checking) {
        fprintf(stderr,"Verified all nonreflective profiles have a covered triangle.\n");
        return 0;
    }
    assert(triangles[0]+triangles[1]+triangles[2]+triangles[3]==affine_count-symmetric_count);
    fprintf(stderr,"Triangles by number of nonsquare edges: %llu %llu %llu %llu.\n",
            (unsigned long long)triangles[0],(unsigned long long)triangles[1],
            (unsigned long long)triangles[2],(unsigned long long)triangles[3]);
    for (unsigned i=0;i<2;i++) {
        FILE *f=fopen(argv[i+1],"wb");
        assert(f && fwrite(allowed[i],1,sizeof allowed[i],f)==sizeof allowed[i]);
        fclose(f);
        fprintf(stderr,"Difference %u exact allowed signature pairs %llu.\n",i+1,(unsigned long long)edges[i]);
    }
}
