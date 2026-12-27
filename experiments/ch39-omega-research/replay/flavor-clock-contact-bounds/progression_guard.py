import frontier as f
from phase_progressions import phases

def guard(prec,limit):
    m=f.model()
    f.l.ex=f.cache_run(f.REPLAY/'ch39-physical-shared-scale.py')
    f.ctx.prec,f.ctx.cap,f.ctx.threads=prec,3,1
    reference=f.acb.zeta_zero(11661).imag
    physical=m['physical']
    three_modes=physical['mask']['three_mode_test']()(reference)
    ok=three_modes
    if three_modes:
        _,alpha,curv=physical['observables'](11661)
        ok=physical['inside'](alpha,f.arb('.117'),f.arb('.119')) and physical['inside'](curv,f.arb('.998'),f.arb('1.002'))
        print('reference gauge, curvature',alpha.str(14),curv.str(14))
    assert not ok
    f.ctx.prec,f.ctx.cap=prec,3
    comp=f.cache_run(f.REPLAY/'ch39-two-ckm-probabilities.py')
    pars=comp['spectral_data']()
    flavor=physical['joint']['flavor']
    c=flavor['singlet'](11661)[1]
    u,v=comp['probabilities'](c,pars)
    slope=-u[1]/v[1]
    assert f.arb('1.16626614')<slope<f.arb('1.16626615')
    for j in range(512):
        x=f.arb(-1)+f.arb(j)/256
        u,v=comp['probabilities'](x.union(x+f.arb(1)/256),pars)
        assert u[2]+slope*v[2]>f.arb('3.5297e-8')
    _,_,poles,slopes=f.l.ex['shared']['flavor_data']()
    N=f.moments(3)[0][::-1]
    b=f.sign_root(lambda b:f.l.evaluate(b,N,poles,slopes)[0],f.arb(220000),f.arb(230000),steps=85)
    g,coeff,interior,weights=f.l.evaluate(b,N,poles,slopes)
    assert g.contains(0) and coeff>0 and 0<interior<b and min(weights)>0
    print('precision',prec,'reference five-charge cut-9',three_modes,'full acceptance',ok,'dimensionless radial bound',b.sqrt().str(20),'height cut implies scale above',(limit*b.sqrt()).str(21))
    return b.sqrt()

if __name__=='__main__':
    assert guard(224,1000000).overlaps(guard(320,1000000))
