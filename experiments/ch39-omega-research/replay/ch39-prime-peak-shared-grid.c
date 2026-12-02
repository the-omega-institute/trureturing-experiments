#include <stdio.h>
#include <stdlib.h>
#include <flint/fmpz.h>
#include <flint/arb.h>
#include <flint/acb_dirichlet.h>

/* FLINT 3.6.0, real ball arithmetic. See the companion derivation for the alias bounds. */
enum { PREC = 112, COUNT = 22491, MESH = 512, BITS = 24 };
/* All inputs to B are positive real arguments. */
static void background(arb_t out, const arb_t s) {
    arb_t pos, neg, den;
    arb_init(pos); arb_init(neg); arb_init(den);
    arb_mul_2exp_si(pos, s, -1);
    arb_neg(neg, pos);
    arb_exp(pos, pos, PREC);
    arb_exp(neg, neg, PREC);
    arb_mul_2exp_si(den, s, 1);
    arb_neg(den, den);
    arb_exp(den, den, PREC);
    arb_neg(den, den); arb_add_ui(den, den, 1, PREC);
    arb_div(den, neg, den, PREC);
    arb_add(out, pos, neg, PREC); arb_sub(out, out, den, PREC);
    arb_clear(pos); arb_clear(neg); arb_clear(den);
}

static void make_bump(arb_ptr bump) {
    arb_t x;
    arb_init(x);
    for (long j = 0; j < MESH; ++j) {
        arb_set_ui(x, j); arb_div_ui(x, x, MESH, PREC);
        arb_mul(x, x, x, PREC);
        arb_neg(x, x); arb_add_ui(x, x, 1, PREC);
        arb_inv(x, x, PREC);
        arb_neg(x, x); arb_add_ui(x, x, 1, PREC);
        arb_exp(bump+j, x, PREC);
    }
    arb_clear(x);
}

/* Poisson summation on j/512 gives |alias| < 2^-68 for |y| <= 312.5. */
static void weights(arb_ptr weight, arb_srcptr zero, arb_srcptr bump) {
    arb_t y, term, step, cosine, z;
    arb_init(y); arb_init(term); arb_init(step); arb_init(cosine); arb_init(z);
    for (long i = 0; i < COUNT; ++i) {
        arb_div_ui(step, zero+i, 64*MESH, PREC);
        arb_zero(z);
        for (long j = 1; j < MESH; ++j) {
            arb_mul_ui(y, step, j, PREC); arb_cos(cosine, y, PREC);
            arb_addmul(z, cosine, bump+j, PREC);
        }
        arb_mul_2exp_si(z, z, 1);
        arb_add_ui(z, z, 1, PREC); arb_div_ui(z, z, MESH, PREC);
        arb_add_error_2exp_si(z, -68);
        arb_div_ui(term, zero+i, 200000, PREC); arb_sin(term, term, PREC);
        arb_mul(weight+i, z, term, PREC); arb_mul_2exp_si(weight+i, weight+i, -4);
    }
    arb_clear(y); arb_clear(term); arb_clear(step); arb_clear(cosine); arb_clear(z);
}

/* P(y+h/2)-P(y-h/2) at y/h = k-1/2 + numerator/2^BITS. */
static int difference_at(arb_ptr output, long k, long numerator, arb_srcptr zero, arb_srcptr weight, arb_srcptr bump) {
    arb_t y, halfh, shift, t, left, right, up, down, total, tmp;
    arb_init(y); arb_init(halfh); arb_init(shift); arb_init(t);
    arb_init(left); arb_init(right); arb_init(up); arb_init(down); arb_init(total); arb_init(tmp);
    arb_set_si(y, 2*k-1); arb_mul_2exp_si(y, y, -1);
    arb_set_si(t, numerator); arb_mul_2exp_si(t, t, -BITS);
    arb_add(y, y, t, PREC); arb_div_ui(y, y, 100000, PREC);
    arb_one(halfh); arb_div_ui(halfh, halfh, 200000, PREC);
    for (long j = 1-MESH; j < MESH; ++j) {
        arb_set_si(shift, j); arb_div_ui(shift, shift, 64*MESH, PREC);
        arb_add(t, y, shift, PREC);
        arb_sub(left, t, halfh, PREC); arb_add(right, t, halfh, PREC);
        background(up, right); background(down, left); arb_sub(tmp, up, down, PREC);
        arb_addmul(total, tmp, bump+labs(j), PREC);
    }
    arb_div_ui(total, total, 64*MESH, PREC); arb_add_error_2exp_si(total, -67);
    for (long i = 0; i < COUNT; ++i) {
        arb_mul(t, y, zero+i, PREC); arb_sin(t, t, PREC);
        arb_addmul(total, weight+i, t, PREC);
    }
    if (output != NULL) arb_set(output, total);
    int sign = arb_is_positive(total) - arb_is_negative(total);
    arb_clear(y); arb_clear(halfh); arb_clear(shift); arb_clear(t);
    arb_clear(left); arb_clear(right); arb_clear(up); arb_clear(down); arb_clear(total); arb_clear(tmp);
    return sign;
}

int main(void) {
    arb_ptr zeros = _arb_vec_init(COUNT+1), bump = _arb_vec_init(MESH), w = _arb_vec_init(COUNT);
    arb_t cutoff, count, difference;
    fmpz_t first;
    arb_init(cutoff); arb_init(count); arb_init(difference);
    fmpz_init_set_ui(first, 1);
    acb_dirichlet_hardy_z_zeros(zeros, first, COUNT+1, 72);
    fmpz_clear(first);
    for (long i = 1; i <= COUNT; ++i)
        if (!arb_lt(zeros+i-1,zeros+i)) return EXIT_FAILURE;
    arb_set_ui(cutoff, 20000); acb_dirichlet_zeta_nzeros(count, cutoff, PREC);
    if (!arb_equal_si(count, COUNT) || !arb_lt(zeros+COUNT-1,cutoff) || !arb_gt(zeros+COUNT,cutoff)) return 5;
    make_bump(bump); weights(w, zeros, bump);
    const long index[] = {69315, 109861, 138629}, scale = 1L << BITS;
    long lower[3], upper[3];
    for (long n = 0; n < 3; ++n) {
        lower[n] = 0; upper[n] = scale;
        if (difference_at(NULL, index[n],0,zeros,w,bump) != 1 || difference_at(NULL, index[n],scale,zeros,w,bump) != -1) return 6;
        while (upper[n]-lower[n] > 1) {
            long mid = (lower[n]+upper[n])/2;
            int sign = difference_at(NULL, index[n],mid,zeros,w,bump);
            if (!sign) break;
            if (sign > 0) lower[n] = mid; else upper[n] = mid;
        }
        printf("switch %ld: (%ld, %ld) / %ld\n", n, lower[n], upper[n], scale); fflush(stdout);
    }
    const long expected[] = {3658330, 12228406, 15705347};
    for (long n = 0; n < 3; ++n)
        if (lower[n] != expected[n] || upper[n] != expected[n]+1) return EXIT_FAILURE;
    if (upper[0] >= lower[1] || upper[1] >= lower[2]) return EXIT_FAILURE;
    printf("negative mass: (%ld, %ld) / %ld\n", lower[1]-upper[0], upper[1]-lower[0], scale);
    for (long n = 0; n < 3; ++n) {
        /* The favorable neighbor lies right of peak 2, left of peak 3 and right of peak 4. */
        long phase = n == 2 ? 3*scale/2 : scale/2;
        difference_at(difference, index[n], phase, zeros, w, bump);
        if (n != 1) arb_neg(difference,difference);
        arb_mul_ui(difference,difference,100000,PREC);
        printf("favorable slope %ld: ", n);
        arb_printn(difference, 24, 0);
        putchar('\n');
    }
    arb_clear(difference); arb_clear(cutoff); arb_clear(count); _arb_vec_clear(zeros,COUNT+1);
    _arb_vec_clear(w,COUNT); _arb_vec_clear(bump,MESH); flint_cleanup();
    return 0;
}
