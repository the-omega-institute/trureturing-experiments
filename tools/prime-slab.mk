SLAB_FIRST ?=
SLAB_LAST ?=
SLAB_CHUNK ?= 64
SLAB_MAX_CHUNKS ?= 0
SLAB_PRECISIONS ?= 128,256,512
SLAB_STATE ?= $(HOME)/.local/state/qgh-prime-slab-pilot-0909
EXPERIMENTS_ROOT ?= $(HERE)/..
SLAB_INPUT ?= $(EXPERIMENTS_ROOT)/docs/reports/prime-slab-corner-order-0909.json
SLAB_INPUT_SHA ?= 9d28055d5255580ed58274822359961483d1deecbb7b4e38ce497948a4808672
SLAB_ENV = PYTHONDONTWRITEBYTECODE=1 PYTORCH_ENABLE_MPS_FALLBACK=0 uv run --python 3.12 --with torch==2.8.0 --with numpy==2.0.2 --with python-flint==0.8.0 python
CPU_SLAB_INPUT ?=
CPU_SLAB_SHA ?=
CPU_SLAB_OUTPUT ?=
CPU_SLAB_PHASE ?= pilot
CPU_SLAB_BOXES ?= 64
CPU_SLAB_DEADLINE ?=

.PHONY: prime-slab-test prime-slab-cpu prime-slab-cpu-test prime-slab-cpu-mutation-test prime-slab-mutation-test prime-slab-search prime-slab-verify prime-slab-device-test

prime-slab-test:
	@$(SLAB_ENV) "$(HERE)/scripts/agent/test_prime_slab_search.py"

prime-slab-cpu:
	@$(SLAB_ENV) "$(HERE)/scripts/agent/prime_slab_cpu.py" --input "$${CPU_SLAB_INPUT}" --input-sha256 "$${CPU_SLAB_SHA}" --output "$${CPU_SLAB_OUTPUT}" --phase "$${CPU_SLAB_PHASE}" --max-boxes "$${CPU_SLAB_BOXES}" --deadline "$${CPU_SLAB_DEADLINE}"
prime-slab-cpu: export CPU_SLAB_INPUT := $(value CPU_SLAB_INPUT)
prime-slab-cpu: export CPU_SLAB_SHA := $(value CPU_SLAB_SHA)
prime-slab-cpu: export CPU_SLAB_OUTPUT := $(value CPU_SLAB_OUTPUT)
prime-slab-cpu: export CPU_SLAB_PHASE := $(value CPU_SLAB_PHASE)
prime-slab-cpu: export CPU_SLAB_BOXES := $(value CPU_SLAB_BOXES)
prime-slab-cpu: export CPU_SLAB_DEADLINE := $(value CPU_SLAB_DEADLINE)

prime-slab-cpu-test:
	@$(SLAB_ENV) "$(HERE)/scripts/agent/prime_slabs/test_cpu.py"

prime-slab-cpu-mutation-test:
	@$(SLAB_ENV) "$(HERE)/scripts/agent/prime_slabs/test_cpu.py" --mutation-check

prime-slab-mutation-test:
	@$(SLAB_ENV) "$(HERE)/scripts/agent/test_prime_slab_search.py" --mutation-dir "$(SLAB_STATE)"

prime-slab-search:
	@$(SLAB_ENV) "$(HERE)/scripts/agent/prime_slab_search.py" search --first-box "$(SLAB_FIRST)" --last-box "$(SLAB_LAST)" --chunk-boxes "$(SLAB_CHUNK)" --max-chunks "$(SLAB_MAX_CHUNKS)" --precisions "$(SLAB_PRECISIONS)" --state-dir "$(SLAB_STATE)" --input "$(SLAB_INPUT)" --input-sha256 "$(SLAB_INPUT_SHA)"

prime-slab-verify:
	@$(SLAB_ENV) "$(HERE)/scripts/agent/prime_slab_search.py" verify --first-box "$(SLAB_FIRST)" --last-box "$(SLAB_LAST)" --chunk-boxes "$(SLAB_CHUNK)" --max-chunks "$(SLAB_MAX_CHUNKS)" --precisions "$(SLAB_PRECISIONS)" --state-dir "$(SLAB_STATE)" --input "$(SLAB_INPUT)" --input-sha256 "$(SLAB_INPUT_SHA)"

prime-slab-device-test:
	@$(SLAB_ENV) "$(HERE)/scripts/agent/prime_slab_search.py" device-test --state-dir "$(SLAB_STATE)" --input "$(SLAB_INPUT)" --input-sha256 "$(SLAB_INPUT_SHA)"
