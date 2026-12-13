/* Fixed epoch and duration. Sweep every possible eclipse contact in P.
 * Input in integer ticks: Pmin Pmax half_duration n, then n pairs
 * (nonnegative lag, dim=1 or bright=0). Output maximal compatible
 * intervals: lower include_lower upper include_upper, in rational ticks. */
#include <ctype.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>

enum { LIMIT = 1000000000, CAPACITY = 65536 };
typedef struct {
    int64_t num, den;
    int enter, leave;
} Contact;
static Contact edges[CAPACITY];
static int count;

static int64_t number(void)
{
    int c;
    int64_t value = 0;
    do { c = getchar(); } while (isspace(c));
    if (!isdigit(c)) exit(EXIT_FAILURE);
    do {
        value = 10 * value + (c - '0');
        if (value > LIMIT) exit(EXIT_FAILURE);
        c = getchar();
    } while (isdigit(c));
    if (c != EOF && !isspace(c)) exit(EXIT_FAILURE);
    return value;
}

/* Numerators and cycle counts are at most 2*LIMIT, so products fit. */
static int compare(const void *a, const void *b)
{
    const Contact *x = a, *y = b;
    int64_t left = x->num * y->den, right = y->num * x->den;
    return (left > right) - (left < right);
}

static void sweep(int balance)
{
    int open = 0;
    for (int i = 0; i < count;) {
        Contact x = edges[i];
        int starts = 0, ends = 0;
        do {
            starts += edges[i].enter;
            ends += edges[i].leave;
            ++i;
        } while (i < count && compare(&edges[i], &x) == 0);

        /* Both contacts are inside. Check the point then its right gap.
         * A point can be a singleton solution or a puncture in a solution. */
        balance += starts;
        for (int point = 1; point >= 0; --point) {
            if (!point) balance -= ends;
            int valid = balance == 0 && (point || i < count);
            if (open == valid) continue;
            if (valid) {
                printf("%" PRId64 "/%" PRId64 " %d ", x.num, x.den, point);
            } else {
                printf("%" PRId64 "/%" PRId64 " %d\n", x.num, x.den, !point);
            }
            open = valid;
        }
    }
}

int main(void)
{
    int64_t lo = number(), hi = number(), h = number(), n = number();
    if (2 * h >= lo || lo > hi || n > CAPACITY) return EXIT_FAILURE;
    Contact first = {lo, 1, 0, 0}, last = {hi, 1, 0, 0};
    edges[count++] = first;
    edges[count++] = last;
    int balance = 0;  /* negative count of violated labels */
    for (int i = 0; i < n; ++i) {
        int64_t lag = number(), dim = number();
        if (dim > 1) return EXIT_FAILURE;
        if (lag <= h) {
            balance -= !dim;  /* cycle zero for the entire domain */
            continue;
        }
        balance -= (int)dim;
        int delta = dim ? 1 : -1;
        /* Because 2h < P, at most one cycle applies per lag at any P. */
        for (int64_t k = (lag - h + hi - 1) / hi; k <= (lag + h) / lo; ++k) {
            if (count > CAPACITY - 2) return EXIT_FAILURE;
            Contact left = {lag - h, k, 0, 0}, right = {lag + h, k, 0, 0};
            if (compare(&left, &first) < 0) left = first;
            if (compare(&right, &last) > 0) right = last;
            left.enter = right.leave = delta;
            edges[count++] = left;
            edges[count++] = right;
        }
    }
    int c;
    do { c = getchar(); } while (isspace(c));
    if (c != EOF || ferror(stdin)) return EXIT_FAILURE;
    qsort(edges, count, sizeof *edges, compare);
    sweep(balance);
    return ferror(stdout) ? EXIT_FAILURE : EXIT_SUCCESS;
}
