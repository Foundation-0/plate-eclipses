/* Anchored box search.  All input tokens are decimal integers:
 * n periods permutations seed halfwidth min_inside
 * n rows of lag (= epoch - JD), millimagnitudes, stratum
 * periods positive trial periods in the same ticks as lag and halfwidth.
 * Prints period, score and inclusive null exceedances for BLS, median and Huber.
 */
#include <ctype.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { MAX_ROWS = 65535, MAX_FOLDS = 250000, MAX_MEMBERS = 1 << 24 };
typedef struct { uint64_t period; int offset, count; } Fold;
typedef struct { uint64_t period; double score; int exceed; } Peak;

static Fold folds[MAX_FOLDS];
static uint16_t members[MAX_MEMBERS], mask[MAX_ROWS];
static uint64_t lag[MAX_ROWS], state;
static int original[MAX_ROWS], values[MAX_ROWS], work[MAX_ROWS];
static int stratum[MAX_ROWS], start[MAX_ROWS + 1], order[MAX_ROWS];
static int n, used, baseline;
static int64_t total, clipped_total;

static void fail(const char *why)
{
    fprintf(stderr, "scan: %s\n", why);
    exit(EXIT_FAILURE);
}

/* Unlike scanf conversions, reject overflow even on malformed input. */
static int next(void)
{
    int c;
    do {
        c = getchar();
    } while (isspace(c));
    return c;
}

static uint64_t token(uint64_t limit, int *sign)
{
    int c = next();
    if (sign != NULL) {
        *sign = c == '-' ? -1 : 1;
        if (c == '-') c = getchar();
    }
    if (!isdigit(c)) fail("expected integer");
    uint64_t x = 0;
    do {
        unsigned digit = (unsigned)(c - '0');
        if (digit > limit || x > (limit - digit) / 10) fail("integer out of range");
        x = 10 * x + digit;
        c = getchar();
    } while (isdigit(c));
    if (c != EOF && !isspace(c)) fail("invalid integer");
    return x;
}

/* SplitMix64 with rejection of the short residue block, then Fisher-Yates. */
static int draw(uint64_t bound)
{
    uint64_t x;
    do {
        x = (state += UINT64_C(0x9e3779b97f4a7c15));
        x = (x ^ (x >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
        x = (x ^ (x >> 27)) * UINT64_C(0x94d049bb133111eb);
        x ^= x >> 31;
    } while (x < -bound % bound);
    return (int)(x % bound);
}

static void permute(void)
{
    memcpy(values, original, n * sizeof *values);
    for (int g = 0; g < n; ++g) {
        for (int j = start[g+1] - 1; j > start[g]; --j) {
            int a = order[j], b = order[start[g] + draw(j - start[g] + 1)];
            int tmp = values[a];
            values[a] = values[b];
            values[b] = tmp;
        }
    }
}

static void read_folds(int periods, uint64_t halfwidth, int minimum)
{
    int offset = 0;
    for (int j = 0; j < periods; ++j) {
        uint64_t p = token(UINT64_MAX, NULL);
        if (!p) fail("zero period");
        int m = 0;
        for (int i = 0; i < n; ++i) {
            /* Distance to either neighbouring positive multiple, without k*p. */
            uint64_t r = lag[i] % p;
            if ((lag[i] >= p && r <= halfwidth) || p - r <= halfwidth)
                mask[m++] = (uint16_t)i;
        }
        if (m < minimum || m == n) continue;
        /* Identical masks have equal scores for every permutation. */
        size_t bytes = m * sizeof *mask;
        if (used && folds[used-1].count == m &&
            memcmp(mask, members + offset - m, bytes) == 0) continue;
        if (m > MAX_MEMBERS - offset) fail("too many fold members");
        memcpy(members + offset, mask, bytes);
        folds[used++] = (Fold){p, offset, m};
        offset += m;
    }
    if (next() != EOF || ferror(stdin)) fail("unexpected input");
    if (!used) fail("no eligible fold");
}

static int compare(const void *a, const void *b)
{
    return *(const int *)a - *(const int *)b;
}

/* Twice the sample median. Most eclipse cores are small. */
static int median2(int m)
{
    if (m > 32) {
        qsort(work, m, sizeof *work, compare);
    } else {
        for (int j = 1; j < m; ++j) {
            int x = work[j], k = j;
            while (k && work[k-1] > x) {
                work[k] = work[k-1];
                --k;
            }
            work[k] = x;
        }
    }
    return work[m/2] + work[(m-1)/2];
}

/* Huber score about the pooled median, doubled for half-integer medians.
 * Bound influence at 0.6 mag, the nominal modern dip. */
static int clipped(int x)
{
    int d = 2*x - baseline;
    return d < -1200 ? -1200 : d > 1200 ? 1200 : d;
}

static double bls(int64_t sum, int64_t all, int m, double scale)
{
    double d = (double)(sum * n - all * m);
    return d > 0 ? d * d / (n * scale) : 0;
}

static void search(Peak *mean, Peak *median, Peak *huber)
{
    mean->score = median->score = huber->score = -1;
    for (int j = 0; j < used; ++j) {
        Fold f = folds[j];
        int m = f.count;
        int64_t sum = 0, limited = 0;
        for (int i = 0; i < m; ++i) {
            work[i] = values[members[f.offset+i]];
            sum += work[i];
            limited += clipped(work[i]);
        }
        /* m(n-m)/n times squared positive contrast.  BLS contrasts the
         * inside and outside means. The median uses a fixed global centre.
         * n <= 65535 and |value| <= 10^6 keep integer sums/products in range.
         */
        double scale = (double)m * (n - m);
        double score = bls(sum, total, m, scale);
        if (score > mean->score) *mean = (Peak){f.period, score, 0};
        score = bls(limited, clipped_total, m, scale) / 4;
        if (score > huber->score) *huber = (Peak){f.period, score, 0};
        double d = median2(m) - baseline;
        score = d > 0 ? d * d * scale / (4 * n) : 0;
        if (score > median->score) *median = (Peak){f.period, score, 0};
    }
}

int main(void)
{
    n = (int)token(MAX_ROWS, NULL);
    int periods = (int)token(MAX_FOLDS, NULL);
    int permutations = (int)token(10000000, NULL);
    state = token(UINT64_MAX, NULL);
    uint64_t halfwidth = token(UINT64_MAX, NULL);
    int minimum = (int)token(MAX_ROWS, NULL);
    if (!minimum || minimum >= n || !periods) fail("invalid scan dimensions");

    for (int i = 0; i < n; ++i) {
        lag[i] = token(UINT64_MAX, NULL);
        int sign;
        int mag = (int)token(1000000, &sign);
        work[i] = original[i] = values[i] = mag * sign;
        total += original[i];
        stratum[i] = (int)token(n - 1, NULL);
        ++start[stratum[i]];
    }
    baseline = median2(n);
    for (int i = 0; i < n; ++i) clipped_total += clipped(values[i]);
    /* Stable counting sort of row indices by stratum. */
    for (int g = 1; g < n; ++g) start[g] += start[g-1];
    start[n] = n;
    for (int i = n - 1; i >= 0; --i) order[--start[stratum[i]]] = i;
    read_folds(periods, halfwidth, minimum);

    Peak observed[3], null[3];
    search(&observed[0], &observed[1], &observed[2]);
    for (int i = 0; i < permutations; ++i) {
        permute();
        search(&null[0], &null[1], &null[2]);
        for (int j = 0; j < 3; ++j)
            observed[j].exceed += (null[j].score >= observed[j].score);
    }
    for (int j = 0; j < 3; ++j)
        printf("%" PRIu64 " %.17g %d\n", observed[j].period, observed[j].score,
               observed[j].exceed);
    return ferror(stdout) ? EXIT_FAILURE : EXIT_SUCCESS;
}
