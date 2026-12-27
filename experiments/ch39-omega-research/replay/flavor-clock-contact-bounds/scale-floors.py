import frontier as f

def main(precision,cut):
    f.ctx.prec,f.ctx.cap,f.ctx.threads=precision,3,1
    inv,ref,poles,sl=f.l.ex['shared']['flavor_data']()
    d1,d2,d3=[e.derivative()(ref) for e in inv]
    assert d1<0<d2 and d3>0
    b0=(-2*d1)/(d2+(d2**2-4*d1*d3).sqrt())
    f.l.radau.exp=f.l.ex
    ev2,h=f.l.radau.inputs(precision)
    b2=f.sign_root(lambda b:ev2(b)[0],f.arb(74000),f.arb(76000))
    g,c,a,v,w=ev2(b2)
    assert g.contains(0) and c>0 and 0<a<b2 and min(v,w)>0
    m=f.moments(3)[0][::-1]
    b3=f.sign_root(lambda b:f.l.evaluate(b,m,poles,sl)[0],f.arb(220000),f.arb(230000))
    g,c,a,wt=f.l.evaluate(b3,m,poles,sl)
    assert g.contains(0) and c>0 and 0<a<b3 and min(wt)>0
    times=f.moments(4)[1]
    b4=(f.arb('41312660.31094738')/h)**2
    score,contacts,coeff=f.l.ex['upper_polynomial'](b4,times,poles,sl)
    assert score<0 and 0<contacts[0]<contacts[1]<b4 and sum(coeff)>0
    values=[cut*b.sqrt() for b in (b0,b2,b3,b4)]
    print('precision',precision,'cut',cut,'floors for 0,2,3,4 times',[x.str(20) for x in values])
    return values

if __name__=='__main__':
    f.model();f.l.ex=f.cache_run(f.REPLAY/'ch39-physical-shared-scale.py')
    a=main(640,8388608);b=main(896,8388608)
    assert all(x.overlaps(y) for x,y in zip(a,b))
