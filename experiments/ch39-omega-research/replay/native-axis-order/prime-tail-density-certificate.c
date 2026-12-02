/* Two native shift densities with indistinguishable fixed upper-tail readings. */
#include <flint/acb.h>
#include <flint/arb.h>
#include <stdio.h>
#include <stdlib.h>

enum { precision = 128 };

/* Certify a single simple zero in the closed disk by comparing F to its
   linear term on the boundary. The returned rectangle encloses that disk. */
static int isolate(acb_t enclosure, slong real_scaled, slong imag_scaled,
                   const arb_t log_v, const arb_t log_w, const arb_t delta)
{
    acb_t v_power, w_power, difference, derivative;
    arb_t radius, left, right, v_second, w_second, residual, slope, remainder;
    acb_init(v_power);
    acb_init(w_power);
    acb_init(difference);
    acb_init(derivative);
    arb_init(radius);
    arb_init(left);
    arb_init(right);
    arb_init(v_second);
    arb_init(w_second);
    arb_init(residual);
    arb_init(slope);
    arb_init(remainder);

    arb_set_si(acb_realref(enclosure), real_scaled);
    arb_set_si(acb_imagref(enclosure), imag_scaled);
    acb_div_ui(enclosure, enclosure, 100000, precision);
    arb_one(radius);
    arb_div_ui(radius, radius, 10000, precision);

    acb_mul_arb(v_power, enclosure, log_v, precision);
    acb_exp(v_power, v_power, precision);
    acb_mul_arb(w_power, enclosure, log_w, precision);
    acb_exp(w_power, w_power, precision);
    acb_sub(difference, v_power, w_power, precision);
    acb_sub_arb(difference, difference, delta, precision);
    acb_abs(residual, difference, precision);
    acb_mul_arb(derivative, v_power, log_v, precision);
    acb_mul_arb(difference, w_power, log_w, precision);
    acb_sub(derivative, derivative, difference, precision);
    acb_abs(slope, derivative, precision);

    /* For either negative log, the modulus is greatest at the left edge. */
    arb_sub(left, acb_realref(enclosure), radius, precision);
    arb_add(right, acb_realref(enclosure), radius, precision);
    arb_mul(v_second, log_v, left, precision);
    arb_exp(v_second, v_second, precision);
    arb_mul(v_second, v_second, log_v, precision);
    arb_mul(v_second, v_second, log_v, precision);
    arb_mul(w_second, log_w, left, precision);
    arb_exp(w_second, w_second, precision);
    arb_mul(w_second, w_second, log_w, precision);
    arb_mul(w_second, w_second, log_w, precision);
    arb_add(remainder, v_second, w_second, precision);
    arb_mul(remainder, remainder, radius, precision);
    arb_mul(remainder, remainder, radius, precision);
    arb_mul_2exp_si(remainder, remainder, -1);

    flint_printf("center=(%wd,%wd)/100000, residual=", real_scaled, imag_scaled);
    arb_printn(residual, 10, 0);
    printf(", slope=");
    arb_printn(slope, 10, 0);
    printf(", remainder=");
    arb_printn(remainder, 10, 0);
    putchar('\n');
    arb_add(residual, residual, remainder, precision);
    arb_mul(slope, slope, radius, precision);
    int ok = arb_is_negative(right) && arb_lt(residual, slope);
    acb_add_error_arb(enclosure, radius);
    ok = ok && arb_is_positive(acb_imagref(enclosure));

    acb_clear(v_power);
    acb_clear(w_power);
    acb_clear(difference);
    acb_clear(derivative);
    arb_clear(radius);
    arb_clear(left);
    arb_clear(right);
    arb_clear(v_second);
    arb_clear(w_second);
    arb_clear(residual);
    arb_clear(slope);
    arb_clear(remainder);
    return ok;
}

/* For g_q(x)=Re[i (1-q) x^(-q)/Im q], return a sup bound and the
   exact integral against the periodic 1-Lipschitz test x(1-x). */
static void density_bounds(arb_t sup, arb_t moment, const acb_t q)
{
    acb_t one_minus, two_minus, three_minus, denominator;
    acb_init(one_minus);
    acb_init(two_minus);
    acb_init(three_minus);
    acb_init(denominator);
    acb_neg(one_minus, q);
    acb_add_ui(one_minus, one_minus, 1, precision);
    acb_add_ui(two_minus, one_minus, 1, precision);
    acb_add_ui(three_minus, two_minus, 1, precision);

    acb_abs(sup, one_minus, precision);
    arb_div(sup, sup, acb_imagref(q), precision);
    acb_mul(denominator, two_minus, three_minus, precision);
    acb_mul_arb(denominator, denominator, acb_imagref(q), precision);
    acb_mul_onei(one_minus, one_minus);
    acb_div(one_minus, one_minus, denominator, precision);
    arb_set(moment, acb_realref(one_minus));
    acb_clear(one_minus);
    acb_clear(two_minus);
    acb_clear(three_minus);
    acb_clear(denominator);
}

int main(void)
{
    arb_t log_w, log_v, delta, w, v, sup1, sup2, moment1, moment2, bound;
    acb_t q1, q2;
    arb_init(log_w);
    arb_init(log_v);
    arb_init(delta);
    arb_init(w);
    arb_init(v);
    arb_init(sup1);
    arb_init(sup2);
    arb_init(moment1);
    arb_init(moment2);
    arb_init(bound);
    acb_init(q1);
    acb_init(q2);
    arb_log_ui(v, 3, precision);
    arb_log_ui(w, 2, precision);
    arb_div(v, v, w, precision);
    arb_sub_ui(v, v, 1, precision);
    arb_one(w);
    arb_sub(w, w, v, precision);
    arb_sub(delta, v, w, precision);
    arb_log(log_w, w, precision);
    arb_log(log_v, v, precision);
    int ok = arb_is_positive(delta) && arb_is_negative(log_w) && arb_is_negative(log_v);
    ok &= isolate(q1, -36422, 1819225, log_v, log_w, delta);
    ok &= isolate(q2, -24579, 5459047, log_v, log_w, delta);
    ok = ok && arb_lt(acb_imagref(q1), acb_imagref(q2));

    density_bounds(sup1, moment1, q1);
    density_bounds(sup2, moment2, q2);
    arb_add(bound, sup1, sup2, precision);
    arb_div_ui(bound, bound, 3, precision);
    printf("absolute perturbation bound=");
    arb_printn(bound, 10, 0);
    putchar('\n');
    arb_one(sup1);
    ok = ok && arb_lt(bound, sup1);

    arb_sub(bound, moment2, moment1, precision);
    arb_mul_ui(bound, bound, 2, precision);
    arb_div_ui(bound, bound, 3, precision);
    printf("signed difference for x(1-x)=");
    arb_printn(bound, 10, 0);
    putchar('\n');
    arb_set_ui(sup1, 169);
    arb_div_ui(sup1, sup1, 100000, precision);
    ok = ok && arb_gt(bound, sup1);
    acb_clear(q1);
    acb_clear(q2);
    arb_clear(log_w);
    arb_clear(log_v);
    arb_clear(delta);
    arb_clear(w);
    arb_clear(v);
    arb_clear(sup1);
    arb_clear(sup2);
    arb_clear(moment1);
    arb_clear(moment2);
    arb_clear(bound);
    flint_cleanup();
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
