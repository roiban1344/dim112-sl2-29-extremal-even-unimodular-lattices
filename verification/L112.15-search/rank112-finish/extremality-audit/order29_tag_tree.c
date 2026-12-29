#include <stdint.h>
#include <stdlib.h>

#ifdef __AVX512F__
#include <immintrin.h>
#endif

enum { MAX_AXES = 8, LEAF_SIZE = 24, RANK = 56 };

struct node {
    size_t lo, hi, left, right;
    int64_t min[MAX_AXES], max[MAX_AXES];
    int64_t span;
};

struct tree {
    const int64_t *points;
    size_t *order;
    struct node *nodes;
    size_t used, axes;
};

static int64_t position(const struct tree *t, size_t i, size_t axis) {
    return t->points[t->axes * t->order[i] + axis];
}

static void select_middle(struct tree *t, size_t left, size_t right, size_t mid, size_t axis) {
    while (right - left > 1) {
        const int64_t p = position(t, left + (right - left) / 2, axis);
        size_t a = left, b = right;
        while (a < b) {
            while (a < b && position(t, a, axis) < p) ++a;
            while (a < b && position(t, b - 1, axis) > p) --b;
            if (a >= b) break;
            --b;
            const size_t tmp = t->order[a];
            t->order[a] = t->order[b];
            t->order[b] = tmp;
            ++a;
        }
        if (mid < b) right = b;
        else if (mid >= a) left = a;
        else break;
    }
}

static size_t build(struct tree *t, size_t lo, size_t hi) {
    size_t id = t->used++;
    struct node *n = &t->nodes[id];
    n->lo = lo;
    n->hi = hi;
    n->span = 0;
    n->left = n->right = 0;
    for (size_t j = 0; j < t->axes; ++j) {
        n->min[j] = n->max[j] = position(t, lo, j);
        for (size_t i = lo + 1; i < hi; ++i) {
            int64_t v = position(t, i, j);
            if (v < n->min[j]) n->min[j] = v;
            if (v > n->max[j]) n->max[j] = v;
        }
    }
    if (hi-lo > LEAF_SIZE) {
        size_t axis = 0;
        for (size_t j = 1; j < t->axes; ++j)
            if (n->max[j]-n->min[j] > n->max[axis]-n->min[axis]) axis = j;
        n->span = n->max[axis]-n->min[axis];
        const size_t mid = lo + (hi-lo)/2;
        select_middle(t, lo, hi, mid, axis);
        n->left = build(t, lo, mid);
        n->right = build(t, mid, hi);
    }
    return id;
}

struct paired {
    const int64_t *left_q, *right_q, *left_products, *right_rows;
    int64_t goal, bound;
    uint64_t nodes, projected_pairs, dot_pairs, hit_a, hit_b;
};

static int query_trees(const struct tree *a, size_t i, const struct tree *b, size_t j,
                       struct paired *s) {
    const struct node *u = &a->nodes[i], *v = &b->nodes[j];
    int64_t lower = 0;
    ++s->nodes;
    for (size_t k = 0; k < a->axes; ++k) {
        const int64_t min = u->min[k]+v->min[k], max = u->max[k]+v->max[k];
        const int64_t gap = min > 0 ? min : (max < 0 ? -max : 0);
        lower += gap*gap;
        if (lower > s->bound) return 0;
    }
    if (u->left && (!v->left || u->span >= v->span))
        return query_trees(a,u->left,b,j,s) || query_trees(a,u->right,b,j,s);
    if (v->left)
        return query_trees(a,i,b,v->left,s) || query_trees(a,i,b,v->right,s);
    for (size_t k = u->lo; k < u->hi; ++k) {
        const size_t l = a->order[k];
        const int64_t *lp = a->points+a->axes*l;
        const int64_t target = s->goal-s->left_q[l];
        for (size_t h = v->lo; h < v->hi; ++h) {
            ++s->projected_pairs;
            const size_t r = b->order[h];
            const int64_t *rp = b->points+b->axes*r;
            int64_t length = 0;
            for (size_t axis = 0; axis < a->axes; ++axis) {
                const int64_t coord = lp[axis]+rp[axis];
                length += coord*coord;
                if (length > s->bound) break;
            }
            if (length > s->bound) continue;
            ++s->dot_pairs;
            int64_t total = s->right_q[r];
            for (size_t axis = 0; axis < RANK; ++axis)
                total += s->left_products[l*RANK+axis]*s->right_rows[r*RANK+axis];
            if (total == target) {
                s->hit_a = l;
                s->hit_b = r;
                return 1;
            }
        }
    }
    return 0;
}

struct scan {
    const int64_t *right_q, *right_rows;
    const int64_t *point, *products;
    int64_t target, bound;
    uint64_t nodes, projected_pairs, dot_pairs;
};

static size_t query(const struct tree *t, size_t node_id, struct scan *s) {
    struct node *n = &t->nodes[node_id];
    int64_t lower = 0;
    ++s->nodes;
    for (size_t j = 0; j < t->axes; ++j) {
        const int64_t min = s->point[j] + n->min[j], max = s->point[j] + n->max[j];
        const int64_t dist = (min > 0) ? min : ((max < 0) ? -max : 0);
        lower += dist*dist;
        if (lower > s->bound) return SIZE_MAX;
    }
    if (n->left) {
        const size_t hit = query(t, n->left, s);
        return hit != SIZE_MAX ? hit : query(t, n->right, s);
    }
    for (size_t i = n->lo; i < n->hi; ++i) {
        ++s->projected_pairs;
        const size_t k = t->order[i];
        int64_t length = 0;
        for (size_t j = 0; j < t->axes; ++j) {
            const int64_t value = s->point[j] + t->points[k*t->axes+j];
            length += value*value;
            if (length > s->bound) break;
        }
        if (length > s->bound) continue;
        ++s->dot_pairs;
        int64_t total = s->right_q[k];
        for (size_t j = 0; j < RANK; ++j)
            total += s->products[j]*s->right_rows[k*RANK+j];
        if (total == s->target) return k;
    }
    return SIZE_MAX;
}

/* Each bucket gets an exact integer tree. The caller proves the arithmetic bounds. */
int order29_pairs(
    size_t na, size_t nb, size_t axes,
    const int64_t *lp, const int64_t *rp,
    const int64_t *ln, const int64_t *rn,
    const int64_t *left_products, const int64_t *right_rows,
    int64_t bound, int64_t numerator, int both, uint64_t stats[5]) {
    if (!na || !nb || !axes || axes > MAX_AXES) return -1;
    struct tree t = {rp, malloc(nb*sizeof(size_t)), malloc(nb*sizeof(struct node)), 0, axes};
    if (!t.order || !t.nodes) {
        free(t.order);
        free(t.nodes);
        return -1;
    }
    for (size_t i = 0; i < nb; ++i) t.order[i] = i;
    build(&t, 0, nb);
    if (both) {
        struct tree left = {lp, malloc(na*sizeof(size_t)), malloc(na*sizeof(struct node)), 0, axes};
        if (!left.order || !left.nodes) {
            free(left.order);
            free(left.nodes);
            free(t.order);
            free(t.nodes);
            return -1;
        }
        for (size_t i = 0; i < na; ++i) left.order[i] = i;
        build(&left,0,na);
        struct paired proof = {ln,rn,left_products,right_rows,numerator,bound,0,0,0,0,0};
        int result = query_trees(&left,0,&t,0,&proof);
        stats[0] = proof.nodes;
        stats[1] = proof.projected_pairs;
        stats[2] = proof.dot_pairs;
        stats[3] = proof.hit_a;
        stats[4] = proof.hit_b;
        free(left.order);
        free(left.nodes);
        free(t.order);
        free(t.nodes);
        return result;
    }
    struct scan s = {rn, right_rows, NULL, NULL, 0, bound, 0, 0, 0};
    int found = 0;
    for (size_t i = 0; i < na; ++i) {
        s.target = numerator-ln[i];
        s.point = lp+i*axes;
        s.products = left_products+i*RANK;
        const size_t j = query(&t, 0, &s);
        if (j != SIZE_MAX) {
            stats[3] = i;
            stats[4] = j;
            found = 1;
            break;
        }
    }
    stats[0] = s.nodes;
    stats[1] = s.projected_pairs;
    stats[2] = s.dot_pairs;
    free(t.order);
    free(t.nodes);
    return found;
}

/* The 14-bit parity tags have an independently verified edge cover. */
int order29_signature_pairs(
    size_t na, size_t axes, const uint16_t *left_mask, const uint32_t *right_order,
    const uint32_t *right_offsets, const uint32_t *edge_offsets, const uint16_t *edges,
    const int64_t *lp, const int64_t *rp, const int64_t *ln, const int64_t *rn,
    const int64_t *left_products, const int64_t *right_rows,
    int64_t bound, int64_t numerator, uint64_t stats[4]) {
    uint64_t parity_count=0, dot_count=0;
    for (size_t i=0;i<na;i++) {
        size_t mask=left_mask[i];
        int64_t target=numerator-ln[i];
        const int64_t *point=lp+i*axes;
        const int64_t *products=left_products+i*RANK;
        for (uint32_t e=edge_offsets[mask];e<edge_offsets[mask+1];e++) {
            const unsigned right=edges[e];
            for (uint32_t t=right_offsets[right];t<right_offsets[right+1];t++) {
                size_t j=right_order[t];
                int64_t low=0;
                const int64_t *row=rp+j*axes;
                for (size_t axis=0;axis<axes;axis++) {
                    const int64_t v=point[axis]+row[axis];
                    low+=v*v;
                    if (low>bound) break;
                }
                ++parity_count;
                if (low>bound) continue;
                ++dot_count;
                int64_t total=rn[j];
                for (size_t k=0;k<RANK;k++) total+=products[k]*right_rows[j*RANK+k];
                if (total==target) {
                    stats[0]=parity_count;
                    stats[1]=dot_count;
                    stats[2]=i;
                    stats[3]=j;
                    return 1;
                }
            }
        }
    }
    stats[0]=parity_count;
    stats[1]=dot_count;
    return 0;
}

/* Fixed triangle join. Floor coordinates in units of 32. The absolute
   unrounded sum is at least 32 * max(|left_floor + right_floor + 1| - 1, 0).
   Clipping each component from above also preserves the lower bound. */
int order29_signature_pairs_packed(
    size_t na, size_t nb, const uint16_t *left_mask, const uint32_t *right_order,
    const uint32_t *right_offsets, const uint32_t *edge_offsets, const uint16_t *edges,
    const int32_t *lp, const int32_t *rp, const int64_t *ln, const int64_t *rn,
    const int64_t *left_products, const int64_t *right_rows,
    int32_t bound, int32_t clip, int64_t numerator, uint64_t stats[4]) {
    uint32_t *right_candidates = malloc(nb*sizeof(uint32_t));
    if (!right_candidates) return -1;
    uint64_t parity_count = 0, dot_count = 0;
    for (size_t i = 0; i < na; ++i) {
        const unsigned mask = left_mask[i];
        const int32_t *point = lp+6*i;
        const int64_t *products = left_products+i*RANK;
        const int64_t target = numerator-ln[i];
        size_t count = 0;
        for (uint32_t e = edge_offsets[mask]; e < edge_offsets[mask+1]; ++e) {
            const unsigned tag = edges[e];
            const uint32_t start = right_offsets[tag], end = right_offsets[tag+1];
            for (uint32_t u = start; u < end; ++u) right_candidates[count++] = u;
        }
        parity_count += count;
        size_t at = 0;
        while (at < count) {
            unsigned candidates;
#ifdef __AVX512F__
            if (count-at >= 16) {
                const __m512i indexes = _mm512_loadu_si512(right_candidates+at);
                const __m512i zero = _mm512_setzero_si512(), one = _mm512_set1_epi32(1);
                const __m512i cap = _mm512_set1_epi32(clip);
                __m512i sum = zero;
                for (size_t axis = 0; axis < 6; ++axis) {
                    const __m512i row = _mm512_i32gather_epi32(indexes,rp+axis*nb,4);
                    const __m512i combine = _mm512_add_epi32(_mm512_set1_epi32(point[axis]+1),row);
                    const __m512i gap = _mm512_max_epi32(zero,_mm512_sub_epi32(_mm512_abs_epi32(combine),one));
                    const __m512i clipped = _mm512_min_epi32(gap,cap);
                    sum = _mm512_add_epi32(sum,_mm512_mullo_epi32(clipped,clipped));
                }
                candidates = _mm512_cmple_epi32_mask(sum,_mm512_set1_epi32(bound));
            } else
#endif
            {
                int32_t sum = 0;
                const uint32_t u = right_candidates[at];
                for (size_t axis = 0; axis < 6; ++axis) {
                    const int32_t combine = point[axis]+rp[axis*nb+u]+1;
                    int32_t gap = abs(combine);
                    if (gap > 0) --gap;
                    if (gap > clip) gap = clip;
                    sum += gap*gap;
                }
                candidates = (sum <= bound);
            }
            while (candidates) {
                const unsigned found = (unsigned)__builtin_ctz(candidates);
                candidates &= candidates-1;
                const size_t j = right_order[right_candidates[at+found]];
                ++dot_count;
                int64_t total = rn[j];
                for (size_t k = 0; k < RANK; ++k) total += products[k]*right_rows[j*RANK+k];
                if (total == target) {
                    stats[0] = parity_count;
                    stats[1] = dot_count;
                    stats[2] = i;
                    stats[3] = j;
                    free(right_candidates);
                    return 1;
                }
            }
#ifdef __AVX512F__
            at += count-at >= 16 ? 16 : 1;
#else
            ++at;
#endif
        }
    }
    stats[0] = parity_count;
    stats[1] = dot_count;
    free(right_candidates);
    return 0;
}
