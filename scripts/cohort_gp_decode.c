/* Fast path for biallelic VCF GP triples written at thousandth precision.
 * Return zero for unsupported syntax; the caller reparses that complete record
 * with HTSlib. Input is one bounded, newline-stripped VCF sample section. */
#include <stddef.h>
#include <string.h>
#include <math.h>

static int probability(const char **cursor, const char *end, const float *table, float *value)
{
    const char *p = *cursor;
    if (p == end || (*p != '0' && *p != '1')) return 0;
    int milli = (*p++ - '0') * 1000;
    if (p < end && *p == '.') {
        ++p;
        int scale = 100;
        if (p == end || *p < '0' || *p > '9') return 0;
        while (p < end && *p >= '0' && *p <= '9') {
            if (!scale) return 0;
            milli += (*p++ - '0') * scale;
            scale /= 10;
        }
    }
    if (milli > 1000) return 0;
    *value = table[milli];
    *cursor = p;
    return 1;
}

int cohort_gp_decode(const char *data, size_t length, size_t samples, int gp_index,
                     const float *table, double *dosages, double *variances)
{
    const char *p = data, *end = data + length;
    int valid = 0;
    for (size_t i = 0; i < samples; ++i) {
        const char *tab = memchr(p, '\t', (size_t)(end-p));
        const char *stop = tab ? tab : end;
        if ((tab == NULL) != (i + 1 == samples)) return 0;
        const char *gp = p;
        for (int j = 0; j < gp_index && gp < stop; ++j) {
            const char *colon = memchr(gp, ':', (size_t)(stop-gp));
            gp = colon ? colon + 1 : stop;
        }
        if (gp < stop && !(*gp == '.' && (gp+1 == stop || gp[1] == ':'))) {
            float values[3];
            for (int j = 0; j < 3; ++j) {
                if (!probability(&gp, stop, table, values+j)) return 0;
                if (j < 2 && (gp == stop || *gp++ != ',')) return 0;
            }
            if (gp != stop && *gp != ':') return 0;
            double a = values[0], b = values[1], c = values[2], sum = a + b + c;
            if (fabs(sum - 1.0) <= 0.001501) {
                dosages[valid] = (b + 2*c) / sum;
                variances[valid++] = (b*(a+c) + 4*a*c) / (sum*sum);
            }
        }
        p = tab ? tab+1 : end;
    }
    return p == end ? valid + 1 : 0;
}
