# Agent Guidelines

## Package Management

- Use `uv` as the Python package manager and runtime.
  - Run scripts/tools via `uv run <tool>` (e.g. `uv run pytest`, `uv run ruff check`).
  - Add dependencies with `uv add`; sync the environment with `uv sync`.
  - Never use `pip` directly.

## Code Style

- Follow ruff standards. Before committing, always run:
  ```
  uv run ruff check --fix .
  uv run ruff format .
  ```
- Line length: **120 characters**.
- Enabled ruff rule-sets: `B`, `D`, `C4`, `S`, `F`, `E`, `W`, `UP`, `I`, `RUF`.
- Ignored rules: `D203`, `D212`, `D100`, `D104`, `D107`, `D401` — use D211 / D213 docstring style.
- Test files (`tests/**`) may omit docstrings and use `assert` freely (`S101` ignored there).

## Code Optimization

- Prefer modern Python 3.13+ features and idioms.
- Avoid unnecessary imports, variables, or functions.
- Suggest more efficient algorithms or data structures when applicable.
- Find common patterns and abstract them into reusable functions or classes (adhering the DRY principle).

## Type Annotations

- Add type hints to all function signatures and variables where inferable.
- Verify with `uv run zuban check` ([zuban](https://github.com/zubanls/zuban/) );
  configuration lives in `[tool.zuban]` in `pyproject.toml` (it type-checks `src/` and
  `tests/`, targeting Python 3.13). Keep the check clean before committing.

## Docstrings

- Add Google-style docstrings to all public functions, methods, and classes.
- Module-level and `__init__` docstrings are optional (D100, D104, D107 are ignored).

## Python Version

- Target **Python 3.13**; prefer modern syntax and stdlib features:
  - `match` / `case` for structural pattern matching.
  - `X | Y` union types instead of `Optional[X]` or `Union[X, Y]`.
  - `tomllib`, `pathlib`, `typing.Self`, etc.

## Project Structure

- Source code lives under `src/<package_name>/` (src layout).
- Tests live under `tests/`; the package is importable after `uv sync`.
- Do not place importable source files at the project root.

## Testing

- Use `pytest` for all tests; run via `uv run pytest`.
- Maintain or improve coverage (reported to `term-missing` and `xml`).
- When adding features, add corresponding tests in `tests/`.

## Commit Messages

- Follow **Conventional Commits** format (enforced by commitlint):
  ```
  <type>(<scope>): <short summary>
  ```
  Common types: `feat`, `fix`, `docs`, `chore`, `refactor`, `test`, `ci`, `build`.
- Commits of type `chore`, `ci`, `refactor`, `style`, `test` are excluded from the changelog.

<!-- gitnexus:start -->
# GitNexus — Code Intelligence

This project is indexed by GitNexus as **primut** (3624 symbols, 7608 relationships, 308 execution flows).

> Index stale? Run `node .gitnexus/run.cjs analyze --index-only` from the project root — it auto-selects an available runner. No `.gitnexus/run.cjs` yet? Bootstrap with `npx`, `bunx`, or `pnpm dlx` — e.g. `bunx gitnexus@latest analyze` (npm 11 npx crash; #1939).

## Always Do

- **MUST run impact before editing.** Use `impact({target: "symbolName", direction: "upstream"})` or `node .gitnexus/run.cjs impact "symbolName" --direction upstream --repo .`; report callers, processes, and risk. Never substitute grep for graph analysis.
- **MUST analyze graph changes before committing.** Use `detect_changes({scope: "all"})` (MCP) or `node .gitnexus/run.cjs detect-changes --scope all --repo .` (CLI fallback). `partial: true` or `truncated: true` is not a clean check — a zero means unseen, not unaffected; re-run it. For regression review: `detect_changes({scope: "compare", base_ref: "main"})` or `node .gitnexus/run.cjs detect-changes --scope compare --base-ref "main" --repo .`.
- MUST warn on HIGH/CRITICAL `risk` pre-edit; never use `riskSharedAxes` to waive a HIGH/CRITICAL `risk` warning. Compare File/symbol: MCP File omits axes; Graph-RAG expands File.
- **MUST treat `risk: UNKNOWN` as unresolved, not as low.** An empty caller set is not evidence the symbol is unused — it can also mean the callers are not resolvable by the index (plain-object property access, dynamic dispatch, cross-language calls). `impact` pairs `UNKNOWN` with a `riskNote` saying so. Confirm with a text search before treating the symbol as safe to change or delete; do not proceed on the strength of a zero.
- **MUST use `query({search_query: "concept"})` for concepts/flows, `context({name: "symbolName"})` for a named symbol, or `impact` for blast radius, on read-only callers, dependencies, imports, or execution flow.** Graph first; text search only for empty/`UNKNOWN`/literals.
- For security review, `explain({target: "fileOrSymbol"})` lists taint findings (source→sink flows; needs `analyze --pdg`).

## Never Do

- NEVER edit a function, class, or method before MCP/CLI impact analysis.
- NEVER ignore HIGH or CRITICAL risk warnings from impact analysis, and never read `UNKNOWN` as an all-clear — it means the walk could not answer, which is the one verdict that requires confirming by other means.
- NEVER rename symbols with find-and-replace — use `rename` which understands the call graph.
- NEVER commit before MCP/CLI graph change analysis.

## Resources

| Resource | Use for |
| --- | --- |
| `gitnexus://repo/primut/context` | Codebase overview, check index freshness |
| `gitnexus://repo/primut/clusters` | All functional areas |
| `gitnexus://repo/primut/processes` | All execution flows |
| `gitnexus://repo/primut/process/{name}` | Step-by-step execution trace |

## CLI

| Task | Read this skill file |
| --- | --- |
| Understand architecture / "How does X work?" | `.claude/skills/gitnexus-exploring/SKILL.md` |
| Blast radius / "What breaks if I change X?" | `.claude/skills/gitnexus-impact-analysis/SKILL.md` |
| Trace bugs / "Why is X failing?" | `.claude/skills/gitnexus-debugging/SKILL.md` |
| Rename / extract / split / refactor | `.claude/skills/gitnexus-refactoring/SKILL.md` |
| Tools, resources, schema reference | `.claude/skills/gitnexus-guide/SKILL.md` |
| Index, status, clean, wiki CLI commands | `.claude/skills/gitnexus-cli/SKILL.md` |

<!-- gitnexus:end -->
