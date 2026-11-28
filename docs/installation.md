(installation)=

# Installation

PriMut targets **Python 3.13** and is built and managed with
[`uv`](https://docs.astral.sh/uv/). No other package manager is required.

## Prerequisites

- **Python 3.13** (the project enforces `requires-python == "3.13.*"`).
- **`uv`** — install it once (e.g. `curl -LsSf https://astral.sh/uv/install.sh | sh`).

## End-user install

From a released wheel on PyPI (or a locally built one):

```bash
uv tool install primut
# or, into a virtual environment:
uv venv && source .venv/bin/activate
uv pip install primut
```

Then run the GUI or the CLI:

```bash
primut              # GUI
primut --cli ...    # command line
```

## Development install

Clone the repository and create the project environment:

```bash
git clone https://github.com/markdoerr/primut.git
cd primut
uv sync             # runtime + dev dependencies into .venv
```

`uv sync` reads `pyproject.toml` and the pinned `uv.lock`, creates `.venv`, and
installs the package in editable mode. The dev tools (ruff, zuban, pytest) come from
the `dev` dependency group; `pycrucible` lives in the `packaging` group:

```bash
uv sync --group dev          # dev tools (ruff, zuban, pytest)
uv sync --group packaging    # pycrucible (standalone builds)
```

Verify the environment:

```bash
uv run ruff check src/primut/ tests/
uv run zuban check src/primut tests
uv run pytest
```

## Building a wheel

```bash
uv build              # produces dist/primut-*.{whl,tar.gz}
```

## Standalone executable (PyCrucible)

A single self-contained binary can be built with PyCrucible (it bundles the
runtime dependencies, including the compiled extensions of `biopython`,
`primer3-py`, and `pydantic`):

```bash
uv sync --group packaging
uv run pycrucible --embed . -o dist/primut --uv-path "$(which uv)"
```

PyCrucible builds a **native** binary for the platform it runs on (no
cross-compilation). See the `build.yml` GitHub Actions workflow, which produces one
binary per OS (Linux, Windows, macOS).

## Docker

A production Docker image is provided in `docker/Dockerfile`:

```bash
docker build -f docker/Dockerfile -t primut:0.0.0 .
docker run --name primut primut:0.0.0
```
