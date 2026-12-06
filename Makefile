# The development checks, in one place. `make check` after a change (about half a minute), `make full`
# before a push (about two minutes). After a change to the C++, `make engine` first.
MAKEFLAGS += --jobs=4 --output-sync=target
BIN ?= .venv/bin/
# Some tools (Node, Ninja) make the pipes they are handed non-blocking, which stops macOS's make 3.81
# from handing out jobs: its two are kept from every recipe.
NO_JOB_PIPE = 3<&- 4<&-

.PHONY: check full audit engine python cpp web app desktop docs

check: python cpp web

full: check app desktop docs

# Rebuilds what is made from the C++: the test programs, the Python extension, the editor's WebAssembly.
engine:
	(cmake --build build) $(NO_JOB_PIPE)
	(uv pip install -q --python $(BIN)python -e .) $(NO_JOB_PIPE)
	(cd web && npm run -s wasm) $(NO_JOB_PIPE)

python:
	($(BIN)ruff check -q .) $(NO_JOB_PIPE)
	($(BIN)pytest -q -n 4) $(NO_JOB_PIPE)

cpp:
	(cmake --build build > /dev/null) $(NO_JOB_PIPE)
	(ctest --test-dir build --output-on-failure | tail -3) $(NO_JOB_PIPE)
	(node web/spike/harness.mjs "$(CURDIR)/build-wasm/rna_layout.mjs" web/spike/fixtures.json | tail -1) $(NO_JOB_PIPE)

web:
	(cd web && npm run -s check && npm test -s) $(NO_JOB_PIPE)

# The built editor in headless Chromium.
app:
	(cd web && npm run -s build && npm run -s build:lib && npm run -s test:render) $(NO_JOB_PIPE)

desktop: app
	(cd electron && npm test -s) $(NO_JOB_PIPE)

docs:
	(uvx --with mkdocs-material mkdocs build --strict -q -d build/docs-site) $(NO_JOB_PIPE)

# The slower visual audit, run now and then.
audit:
	(cd web && npm run -s build && npm run -s test:audit) $(NO_JOB_PIPE)
