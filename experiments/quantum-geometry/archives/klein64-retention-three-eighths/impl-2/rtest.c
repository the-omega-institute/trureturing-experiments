#include <stdio.h>
#include <fenv.h>
#include <math.h>
/* checks that FE_UPWARD is in effect for + * / sqrt as compiled with the certificate's flags */
int main(int argc, char **argv) {
    fesetround(FE_UPWARD);
    volatile double one = 1.0, three = 3.0, tiny = 1e-30, two = 2.0;
    double q = one / three, qd = -((-one) / three);
    double s = one + tiny, sd = -((-one) - tiny);
    double r = sqrt(two);
    printf("1/3 up %a down %a differ=%d\n", q, qd, q != qd);
    printf("1+1e-30 up %a down %a differ=%d\n", s, sd, s != sd);
    printf("sqrt2 %a (r*r>=2: %d)\n", r, r * r >= 2.0);
    return !(q != qd && s != sd);
}
