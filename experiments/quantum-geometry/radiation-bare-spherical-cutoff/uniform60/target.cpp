#include "interval.hpp"
#include <iomanip>
#include <iostream>

int main(){
    const I pi=constant(mpfr_const_pi);
    const I a=I(4)/9;
    I re=-square(pi*a)/12, im=a*constant(mpfr_const_euler);
    const int n=16384;
    for(int k=1;k<=n;++k){
        const I u=a/k, v=square(u);
        re=re+(v-logi(1+v))/2;
        im=im+monotone(u,mpfr_atan)-u;
    }
    re=re+I(0,(square(square(a))/(12*I(n)*n*n)).h);
    im=im+I(-(a*square(a)/(6*I(n)*n)).h,0);
    // -2 conjugate(Gamma(1-i a)^2 (a/2)^(2 i a))/(1-i a).
    const I angle=-2*(im+a*logi(a/2)), amp=-2*expi(2*re)/(1+square(a));
    const I c=trip(angle,mpfr_cos), s=trip(angle,mpfr_sin);
    const I x=amp*(c-a*s),y=amp*(s+a*c);
    std::cout<<std::setprecision(17)<<x.l<<' '<<x.h<<' '<<y.l<<' '<<y.h<<'\n';
}
