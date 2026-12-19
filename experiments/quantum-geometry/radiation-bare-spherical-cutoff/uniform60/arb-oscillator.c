/* Validated local Taylor integration with a global energy-norm error bound.
   Build with IEEE binary64 nearest rounding and contraction disabled. */
#include <assert.h>
#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

#define R 64
#define ORDER 23
#define TERMS (ORDER-1)
#define LANES 4
typedef double V __attribute__((vector_size(8*LANES)));
typedef uint64_t Bits __attribute__((vector_size(8*LANES)));
typedef struct {double m,r;} Scalar;
typedef struct {V m,r;} Ball;
typedef struct {
    double dt, tail, coupling;
    Scalar scaled[TERMS][4];
    Scalar q,b;
} Step;
typedef struct {
    int count;
    double event_error;
    Scalar header[72];
    Step *steps;
} Node;

static V absolute(V v) {
    Bits raw;
    memcpy(&raw,&v,sizeof raw);
    raw &= UINT64_C(0x7fffffffffffffff);
    memcpy(&v,&raw,sizeof v);
    return v;
}
static V upward(V v) {
    return v*(1.+0x1p-46)+0x1p-970;
}
static Ball point(V v) { return (Ball){v,{0}}; }
static Ball unpack(Scalar a) { return (Ball){(V){0}+a.m,(V){0}+a.r}; }
static Ball bounded(V m,V r) { return (Ball){m,upward(r+absolute(m)*0x1p-52)}; }
static Ball add(Ball a,Ball b) { return bounded(a.m+b.m,a.r+b.r); }
static Ball subtract(Ball a,Ball b) { return bounded(a.m-b.m,a.r+b.r); }
static Ball scale(Ball a,V x) { return bounded(a.m*x,a.r*absolute(x)); }
static Ball mul(Ball a,Ball b) {
    return bounded(a.m*b.m,absolute(a.m)*b.r+a.r*(absolute(b.m)+b.r));
}
static V square_root(V v) {
    for(int k=0;k<LANES;++k) v[k]=sqrt(v[k]);
    return v;
}
static Ball root(Ball a) {
    V m=square_root(a.m);
    return bounded(m,1.0000001*a.r/m);
}
static Ball reciprocal(Ball a) {
    V m=1./a.m;
    return bounded(m,1.0000001*a.r*(absolute(m)*absolute(m)));
}
static V norm_inf(V a,V b) {
    a=absolute(a); b=absolute(b);
    return (a+b+absolute(a-b))*.5;
}

// The safety factors cover the positive sums, products and divisions below.
static double audit_up(double x) {
    return x*(1+0x1p-42)+0x1p-970;
}

static double audit_down(double x) {
    return x/(1+0x1p-42)-0x1p-970;
}

static void audit(Node node) {
    assert(node.count > 0 && node.event_error > 0 && node.event_error < 4e-14);
    for (int i=0;i<72;++i) {
        assert(isfinite(node.header[i].m));
        assert(isfinite(node.header[i].r) && node.header[i].r >= 0);
    }
    Scalar nu=node.header[0], q_end=node.header[5];
    assert(audit_down(nu.m-nu.r) > .95 && audit_up(nu.m+nu.r) < 1);
    assert(audit_down(q_end.m-q_end.r) > 1e-8);
    for (int i=0;i<node.count;++i) {
        const Step *step=&node.steps[i];
        const double d=-step->dt;
        assert(d >= 0x1p-45 && d <= .5);
        assert(isfinite(step->tail) && step->tail >= 0);
        assert(isfinite(step->coupling) && step->coupling >= 0);
        double sums[2]={0}, radii[2]={0};
        for (int j=0;j<TERMS;++j) {
            for (int k=0;k<4;++k) {
                Scalar a=step->scaled[j][k];
                assert(isfinite(a.m) && isfinite(a.r) && a.r >= 0);
                sums[k%2]+=fabs(a.m)+a.r;
                radii[k%2]+=a.r;
            }
        }
        Scalar q=step->q, b=step->b;
        assert(isfinite(q.m) && isfinite(q.r) && q.r >= 0);
        assert(isfinite(b.m) && isfinite(b.r) && b.r >= 0);
        const double q_low=audit_down(d*d*(q.m-q.r));
        const double b_low=audit_down(d*d*(b.m-b.r));
        const double combined_low=audit_down(q_low+4095*b_low);
        assert(q_low > 0 && combined_low > 0);
        assert(audit_up(4096*d*d*fmax(q.m+q.r,b.m+b.r)) <= .361);
        assert(audit_up(4096*fmax(sums[0],sums[1])) <= 1);
        assert(audit_up(sums[0]/q_low) <= 2);
        assert(audit_up((sums[0]+4095*sums[1])/combined_low) <= 2);
        assert(audit_up(radii[0]/q_low) <= 0x1p-50);
        assert(audit_up((radii[0]+4095*radii[1])/combined_low) <= 0x1p-50);
    }
}

static Node read_input(const char *prefix,int index) {
    char path[4096];
    assert(snprintf(path,sizeof path,"%s-cert-%02d.bin",prefix,index)>0);
    FILE *f=fopen(path,"rb");
    assert(f);
    Node out;
    assert(fread(&out.count,sizeof(int),1,f)==1);
    assert(fread(&out.event_error,sizeof(double),1,f)==1);
    assert(fread(out.header,sizeof(Scalar),72,f)==72);
    assert(out.count > 0);
    out.steps=malloc(out.count*sizeof(Step));
    assert(out.steps && fread(out.steps,sizeof(Step),out.count,f)==(size_t)out.count);
    assert(fgetc(f)==EOF && fclose(f)==0);
    audit(out);
    return out;
}

static void read_row(const Node *node,int h,const int *multiplicity,Scalar *out) {
    const int h2=h*h, maxs=R*R-h2;
    const Scalar *coeff=node->header;
    const Ball nu=unpack(coeff[0]), lp=unpack(coeff[1]), norm=unpack(coeff[2]);
    const Ball inverse_ell=unpack(coeff[3]), inverse_p=unpack(coeff[4]);
    const Ball q_end=unpack(coeff[5]), qp_move=unpack(coeff[6]), b_move=unpack(coeff[7]);
    const Ball center=unpack(coeff[7+h]);
    int count=0, transverse[R*R+LANES];
    for (int s=0;s<=maxs;++s) if(multiplicity[s]) transverse[count++]=s;
    for (int i=count;i<count+LANES;++i) transverse[i]=transverse[count-1];
    const V hvec=(V){0}+h2;
    const Ball norm_ell=mul(norm,inverse_ell);
    for(int i=0;i<count;i+=LANES) {
        V s;
        for(int k=0;k<LANES;++k) s[k]=transverse[i+k];
        const Ball omega=mul(nu,root(point(h2+s)));
        const Ball x0=reciprocal(root(scale(omega,(V){2,2,2,2})));
        const Ball vy0=scale(mul(omega,x0),(V){-1,-1,-1,-1});
        const Ball dx0=scale(mul(lp,x0),(V){-.03125,-.03125,-.03125,-.03125});
        const Ball dvy0=scale(mul(lp,vy0),(V){.03125,.03125,.03125,.03125});
        V x=x0.m, y={0}, vx={0}, vy=vy0.m, dx=dx0.m, dy={0}, dvx={0}, dvy=dvy0.m;
        const V omega_hi=upward(omega.m+omega.r);
        V e=upward(omega_hi*x0.r+vy0.r), e_p=upward(omega_hi*dx0.r+dvy0.r);
        for(int index=0;index<node->count;++index) {
            const Step *step=&node->steps[index];
            const V dt=(V){0}+step->dt;
            Ball q=add(scale(unpack(step->q),hvec),scale(unpack(step->b),s));
            V hi=upward(square_root(upward(q.m+q.r)));
            V bound_u=upward(norm_inf(norm_inf(x,y)*hi,norm_inf(vx,vy)));
            V bound_up=upward(norm_inf(norm_inf(dx,dy)*hi,norm_inf(dvx,dvy)));
            V tail_u=upward(4*step->tail*bound_u);
            V tail_p=upward(4*step->tail*(bound_u+bound_up));
            V w[TERMS],wp[TERMS];
            for(int j=0;j<TERMS;++j) {
                w[j]=hvec*step->scaled[j][0].m+s*step->scaled[j][1].m;
                wp[j]=hvec*step->scaled[j][2].m+s*step->scaled[j][3].m;
            }
            V ux[ORDER+1],uy[ORDER+1],tx[ORDER+1],ty[ORDER+1];
            ux[0]=x; ux[1]=dt*vx; uy[0]=y; uy[1]=dt*vy;
            tx[0]=dx; tx[1]=dt*dvx; ty[0]=dy; ty[1]=dt*dvy;
            V px=x+ux[1], py=y+uy[1], dpx=dx+tx[1], dpy=dy+ty[1];
            V pvx=vx, pvy=vy, dpvx=dvx, dpvy=dvy;
            for(int j=2;j<=ORDER;++j) {
                V a={0},b={0},c={0},d={0};
                for(int k=0;k<=j-2;++k) {
                    const int l=j-2-k;
                    a+=w[k]*ux[l]; b+=w[k]*uy[l];
                    c+=w[k]*tx[l]+wp[k]*ux[l];
                    d+=w[k]*ty[l]+wp[k]*uy[l];
                }
                const double xf=-1./(j*(j-1));
                const double vf=-1./((j-1)*step->dt);
                ux[j]=xf*a; uy[j]=xf*b; tx[j]=xf*c; ty[j]=xf*d;
                px+=ux[j]; py+=uy[j]; dpx+=tx[j]; dpy+=ty[j];
                pvx+=vf*a; pvy+=vf*b; dpvx+=vf*c; dpvy+=vf*d;
            }
            // Normwise binary64 forward error proved in README.md.
            e_p=upward(e_p+step->coupling*e+tail_p+0x1p-38*(bound_u+bound_up));
            e=upward(e+tail_u+0x1p-38*bound_u);
            x=px; y=py; vx=pvx; vy=pvy;
            dx=dpx; dy=dpy; dvx=dpvx; dvy=dpvy;
        }
        // The clock displacement after the final dyadic time is <4e-14.
        // At the endpoint the raw-component system has infinity norm <=100.
        V omega_lo=.999*square_root(h2*(q_end.m-q_end.r));
        V e_moving=upward(200*node->event_error*(1+absolute(x)+absolute(y)+absolute(vx)+absolute(vy)
                   +absolute(dx)+absolute(dy)+absolute(dvx)+absolute(dvy)+(e+e_p)*(1+1./omega_lo)));
        const Ball px={x,upward(e/omega_lo+e_moving)}, py={y,upward(e/omega_lo+e_moving)};
        const Ball pvx={vx,upward(e+e_moving)}, pvy={vy,upward(e+e_moving)};
        const Ball dpx={dx,upward(e_p/omega_lo+e_moving)}, dpy={dy,upward(e_p/omega_lo+e_moving)};
        const Ball dpvx={dvx,upward(e_p+e_moving)}, dpvy={dvy,upward(e_p+e_moving)};
        const Ball pen=add(mul(px,px),mul(py,py)), kin=add(mul(pvx,pvx),mul(pvy,pvy));
        const Ball hq=scale(q_end,hvec);
        Ball raw=mul(add(kin,mul(hq,pen)),scale(inverse_p,(V){-1,-1,-1,-1}));
        Ball tangent=add(add(mul(pvx,dpvx),mul(pvy,dpvy)),
                        mul(hq,add(mul(px,dpx),mul(py,dpy))));
        raw=add(raw,scale(tangent,(V){32,32,32,32}));
        raw=add(raw,mul(scale(qp_move,hvec),pen));
        raw=add(raw,mul(scale(b_move,-2*s),add(mul(px,pvx),mul(py,pvy))));
        Ball result=subtract(mul(norm_ell,raw),mul(norm,center));
        for(int k=0;k<LANES && i+k<count;++k) {
            assert(isfinite(result.m[k]) && isfinite(result.r[k]) && result.r[k]>=0);
            out[transverse[i+k]]=(Scalar){result.m[k],result.r[k]};
        }
    }
}

int main(int argc,char **argv) {
    assert(argc==4 || argc==6);
    assert(sizeof(Step)==24+TERMS*64+32 && sizeof(Scalar)==16);
    volatile double minimum_normal=DBL_MIN;
    assert(FLT_RADIX==2 && DBL_MANT_DIG==53 && fegetround()==FE_TONEAREST);
    assert(minimum_normal*.5 > 0);
    const int count=atoi(argv[2]);
    const int low=argc==6?atoi(argv[4]):0, high=argc==6?atoi(argv[5]):count-1;
    int multiplicity[R*R+1]={0};
    for(int m=-R;m<=R;++m)
        for(int k=-R;k<=R;++k)
            if(m*m+k*k<=R*R) multiplicity[m*m+k*k]+=2;
    Node *nodes=calloc(count,sizeof(Node));
    assert(nodes);
    for(int j=low;j<=high;++j) nodes[j]=read_input(argv[1],j);
    const size_t stride=R*(R*R+1);
    Scalar *output=calloc((high-low+1)*stride,sizeof(Scalar));
    assert(output);
    #pragma omp parallel for schedule(dynamic,1) collapse(2)
    for(int j=low;j<=high;++j) for(int h=1;h<=R;++h)
        read_row(&nodes[j],h,multiplicity,output+(j-low)*stride+(h-1)*(R*R+1));
    FILE *f=fopen(argv[3],"wb");
    assert(f && fwrite(output,sizeof(Scalar),(high-low+1)*stride,f)==(high-low+1)*stride);
    assert(fclose(f)==0);
    for(int j=low;j<=high;++j) free(nodes[j].steps);
    free(nodes);
    free(output);
}
