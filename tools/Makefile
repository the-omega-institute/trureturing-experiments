HERE := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))

XI_MODE ?= mps
XI_FIRST ?= 1
XI_LAST ?= 1399999
XI_CHUNK ?= 65536
XI_PRECISION ?= 256
XI_DIGITS ?= 40
XI_STATE ?= /tmp/qgh-xi-quantization-state
XI_REPORT ?= /tmp/qgh-xi-quantization-state/report.md

.PHONY: xi-quantization xi-quantization-test
xi-quantization:
	@PYTHONDONTWRITEBYTECODE=1 PYTORCH_ENABLE_MPS_FALLBACK=0 uv run --python 3.12 --with torch==2.8.0 --with numpy==2.0.2 --with python-flint==0.8.0 python "$(HERE)/scripts/agent/xi_quantization.py" --mode "$(XI_MODE)" --first "$(XI_FIRST)" --last "$(XI_LAST)" --chunk "$(XI_CHUNK)" --precision "$(XI_PRECISION)" --digits "$(XI_DIGITS)" --state-dir "$(XI_STATE)" --report "$(XI_REPORT)"

xi-quantization-test:
	@python3 -B "$(HERE)/scripts/agent/test_xi_quantization.py"

-include $(dir $(lastword $(MAKEFILE_LIST)))prime-slab.mk
