"""在一个完整能量数量级内分类逐荷连续谱的全部两圈交点。"""
from pathlib import Path
from runpy import run_path

from flint import arb

branches = run_path(str(Path(__file__).with_name("ch39-charged-down-branches.py")))
charged, equal = branches["charged"], branches["equal"]
flow, q = branches["flow"], branches["q"]


def classify(tables, known_root, *, certify_small=None):
    mass = (tables[0], charged["high"])
    wbox = flow["hull"]("-.45","-.4")
    lbox = arb("1e12").log().union(arb("1e13").log())
    shifts = flow["mass_shifts"](wbox)
    for logs, shift in zip(tables, shifts):
        assert max(v.upper() for v in logs)+shift < 0
        assert charged["high"]+shift > 0
    pending = [(wbox, lbox, 0)]
    excluded = contained = 0
    while pending:
        w, ell, depth = pending.pop()
        assert depth < 20
        wm, lm = w.mid(), ell.mid()
        values = equal["taylor"]["end"](mass,wm,lm,species_light=tables,split_down=True)
        f,g = values[0]-values[1], values[2]-values[1]
        (a,c),(b,d) = equal["transverse"]["sensitivity"](mass,w,ell,1024,
                                                       species_light=tables,split_down=True)
        det = a.mid()*d.mid()-b.mid()*c.mid()
        assert not det.contains(0)
        rows = [(d.mid()/det, -b.mid()/det), (-c.mid()/det, a.mid()/det)]
        new = []
        for i, (u,v) in enumerate(rows):
            center = (wm, lm)[i]-u*f-v*g
            new.append(center+(int(i==0)-u*a-v*c)*(w-wm)+(int(i==1)-u*b-v*d)*(ell-lm))
        if not w.overlaps(new[0]) or not ell.overlaps(new[1]):
            excluded += 1
            continue
        small = (w.intersection(new[0]), ell.intersection(new[1]))
        if certify_small is not None and known_root is None:
            if small[0].rad() < q("5e-8") and small[1].rad() < q("2e-6"):
                known_root = certify_small(tables, *small)
                assert wbox.contains(known_root[0]) and lbox.contains(known_root[1])
        if known_root and all(box.contains(s) for box,s in zip(known_root,small)):
            contained += 1
            continue
        if small[0].rad() < w.rad()/2 or small[1].rad() < ell.rad()/2:
            pending.append((*small, depth+1))
            continue
        w, ell = small
        if 50*w.rad() > ell.rad():
            pending.extend((part,ell,depth+1) for part in
                           (w.lower().union(w.mid()), w.mid().union(w.upper())))
        else:
            pending.extend((w,part,depth+1) for part in
                           (ell.lower().union(ell.mid()), ell.mid().union(ell.upper())))
    return excluded, contained


def verify():
    model, _, _ = equal["shell"]()
    ref = charged["spectra"](model, 35)
    for h in range(36,44):
        target = charged["spectra"](model, h)
        tables = [r+12*t for r,t in zip(ref,target)]
        known = ((q("-.4309725")+arb(0,q("2e-6")), q("28.6365238")+arb(0,q("1e-4")))
                 if h == 36 else None)
        excluded, contained = classify(tables,known)
        assert (contained > 0) == (h == 36)
        print(h, "排除的参数盒", excluded, "只余已认证唯一根盒", contained, flush=True)


if __name__ == "__main__":
    verify()
