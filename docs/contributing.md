# Contributing

Bug reports, scans BasisREMY reads wrongly, and pull requests are welcome at
[github.com/julianmer/BasisREMY](https://github.com/julianmer/BasisREMY).

## Reporting a problem

Open an issue with the output of `basisremy --check`, the engine, the sequence, and the
message. For a scan that is read wrongly, the vendor, the file format, and the sequence help
most. Please do not attach scans that are not public.

## Working on BasisREMY

```bash
git clone --recurse-submodules https://github.com/julianmer/BasisREMY.git
cd BasisREMY
uv sync --extra dev
uv run basisremy
```

The GE and Siemens example scans under `example_data/` are stored with Git LFS; `git lfs pull`
fetches them.

## Tests

```bash
uv run pytest -q -m "not heavy"
```

is what the CI runs on every push to `main` and every pull request, on Python 3.11 and 3.13. The `heavy`
marker holds the live simulations that are too slow for it. Tests that need Docker or an
Octave runtime are skipped where there is none. Tests bring their own synthetic files: please
add no scan data to the repository.

## Where things are

| Folder | Holds |
|---|---|
| `basisremy/core/` | reading, the sequence routes and designs, pulses, export, and the runtimes |
| `basisremy/backends/` | one module per engine |
| `basisremy/adapters/` | the Octave and R code that calls the engines |
| `basisremy/gui/` | the GUI |
| `basisremy/remy/`, `basisremy/vendor/` | third-party code BasisREMY includes: REMY, FSL-MRS's simulator (denmatsim), and Vespa's spin systems |
| `docs/`, `docs_tables.py` | this site, and the tables it reads from the code |

Two rules hold throughout:

- **Engines as published.** An engine runs with its authors' own settings, so that BasisREMY
  gives what the engine gives alone. A deliberate difference is listed on
  [Engines](engines.md#where-basisremy-differs).
- **Nothing is filled in silently.** A value the scan does not give stays empty until the
  user sets it or accepts a recommended one.

## The documentation

```bash
python docs_tables.py
zensical build --clean --strict
```

`docs_tables.py` writes the tables that come from the code into `build/docs/` and stops where
a page and the code disagree.
