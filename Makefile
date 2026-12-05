# The development checks, in one place. `make check` after a change (about half a minute), `make full`
# before a push (about two minutes). After a change to the C++, `make engine` first.
MAKEFLAGS += --jobs=4 --output-sync=target
BIN ?= .venv/bin/

.PHONY: check full audit engine python cpp web app desktop docs

check: python cpp web

full: check app desktop docs

# Rebuilds what is made from the C++: the test programs, the Python extension, the editor's WebAssembly.
engine:
	cmake --build build
	uv pip install -q --python $(BIN)python -e .
	cd web && npm run -s wasm

python:
	$(BIN)ruff check -q .
	$(BIN)pytest -q -n 4

cpp:
	cmake --build build > /dev/null
	ctest --test-dir build --output-on-failure | tail -3
	node web/spike/harness.mjs "$(CURDIR)/build-wasm/rna_layout.mjs" web/spike/fixtures.json | tail -1

web:
	cd web && npm run -s check && npm test -s

# The built editor in headless Chromium.
app:
	cd web && npm run -s build && npm run -s build:lib && npm run -s test:render

desktop: app
	cd electron && npm test -s

docs:
	uvx mkdocs build --strict -q -d build/docs-site

# The slower visual audit, run now and then.
audit:
	cd web && npm run -s build && npm run -s test:audit
