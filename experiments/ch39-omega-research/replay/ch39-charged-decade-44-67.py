"""按已公开的模型与矩形检验紧邻的二十四枚实际正零点。"""
from pathlib import Path
from runpy import run_path

decade = run_path(str(Path(__file__).with_name("ch39-charged-unification-decade.py")))


def verify():
    model, _, _ = decade["equal"]["shell"]()
    reference = decade["charged"]["spectra"](model, 35)
    for height in range(44, 68):
        target = decade["charged"]["spectra"](model, height)
        tables = [r+12*t for r,t in zip(reference, target)]
        excluded, contained = decade["classify"](tables, None)
        assert excluded and contained == 0
        print(height, "高能整窗排除，最终排除的参数盒", excluded, flush=True)


if __name__ == "__main__":
    verify()
