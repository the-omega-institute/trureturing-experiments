"""Certify two recurring high-height phase boxes with up probabilities on opposite sides."""
import frontier as f

def box(n,prec,width):
    f.ctx.prec,f.ctx.cap,f.ctx.threads=prec,3,1
    m=f.l.ex['physical']
    joint=m['joint']
    model,initial=m['model_inputs']()
    geom=joint['chiral']['source']['geometry']
    center=geom['phases'](f.acb.zeta_zero(n).imag)
    assert len(center)==2
    phase={k:z*f.acb(0,f.arb(0,width)).exp() for k,z in center.items()}
    # Frozen unit-conductance enclosure is uniform for all h>10000 at fixed clocks.
    supplier=joint['chiral']['source']['spectral_supplier'](model)
    rows=supplier(f.arb(10001),clocks=center)
    layers={}
    for q in (0,*model['charges']):
        base=joint['chiral']['ordered']([v for v,charge in rows if charge==q])
        radius=34*f.arb(8).sqrt()*q*width
        layers[q]=[v+f.arb(0,radius) for v in base]
    energy,alpha,curve=m['layer_observables'](model,initial,layers)
    assert f.arb('.117')<alpha<f.arb('.119') and f.arb('.998')<curve<f.arb('1.002')
    flavor=joint['flavor']
    prop=flavor['reference_readout']()(flavor['singlet_at'](phase)[0])[2]**2
    print('phase center from index',n,'width',width.str(6),'gauge',alpha.str(13),'curvature',curve.str(14),'up probability',prop.str(13),flush=True)
    return prop

if __name__=='__main__':
    f.model()
    f.l.ex=f.cache_run(f.REPLAY/'ch39-physical-shared-scale.py')
    for n in (2529893,25215595):
        box(n,256,f.arb(2)**-46)
