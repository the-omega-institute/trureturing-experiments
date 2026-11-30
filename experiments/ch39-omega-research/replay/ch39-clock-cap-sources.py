"""在原十九站用有限正质量源的球冠行列式识别双钟。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat

decoder = run_path(str(Path(__file__).with_name("ch39-global-port-intensity-inverse.py")))
fiber = decoder["fiber"]


def block(matrix, rows, cols):
    return acb_mat([[matrix[i,j] for j in cols] for i in rows])


def cap_offsets(model, settings):
    sites = model["sites"]
    full = model["matrix"](0,{})
    light, heavy = range(9), range(9,19)
    cross = block(full,light,heavy)
    heavy_block = block(full,heavy,heavy)
    inverse = heavy_block.inv()
    offsets = []
    for center, cutoff in settings:
        potential = [int(sum((a-b)**2 for a,b in zip(site,sites[center])) <= cutoff)
                     for site in sites]
        loaded = acb_mat(heavy_block)
        for j in heavy:
            loaded[j-9,j-9] += potential[j]
        offset = cross*(inverse-loaded.inv())*cross.conjugate().transpose()
        for i in light:
            offset[i,i] += potential[i]
        offsets.append(offset)
    return offsets


def verify():
    model, schur, _ = fiber["equal"]["shell"]()
    settings = ((0,0), (1,0), (6,0), (9,0), (0,32), (14,68), (11,152), (9,172),
                (9,216), (10,216), (6,244), (9,296), (13,296), (9,504), (10,504))
    reference = {724:acb(1), 804:acb(1)}
    offsets = cap_offsets(model, settings)
    baseline = [(schur(reference)+offset).det().real for offset in offsets]
    functions = [fiber["fourier"](lambda ph:schur(ph)+offset, reference, sites=())[0]
                 for offset in offsets]

    # 在第 36 枚检验原十九站加源与轻重分块的两种计算。
    actual = model["phases"](acb.zeta_zero(36).imag)
    assert not actual[724].imag.contains(0)
    sites = model["sites"]
    reflected = [sites.index((y,x,z)) for x,y,z in sites]
    assert sorted(reflected[:9]) == list(range(9))
    assert all(i < 6 <= j < 9 for i,j,d,_ in model["edges"] if d in (724,804))
    for (center,cutoff),offset,base in zip(settings,offsets,baseline):
        a, b = model["matrix"](0, actual), model["matrix"](0, reference)
        for i,site in enumerate(sites):
            if sum((x-y)**2 for x,y in zip(site,sites[center])) <= cutoff:
                a[i,i] += 1
                b[i,i] += 1
        assert ((schur(actual)+offset).det().real/base-a.det().real/b.det().real).contains(0)

    def read(z, w):
        core = schur({724:z,804:w})
        return [(core+offset).det().real/base-1 for offset,base in zip(offsets,baseline)]

    contraction, inverse_norm = decoder["certify_decoder"](functions, read)
    assert contraction < fiber["q"](".053") and inverse_norm < 141000000


if __name__ == "__main__":
    verify()
