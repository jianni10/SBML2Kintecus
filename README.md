# SBML2Kintecus

Converts SBML models (Level 2 all versions, Level 3 core) to [Kintecus](https://www.kintecus.com), and back.
Supports mass-action and general kinetic laws (Michaelis–Menten, Hill, Arrhenius and any other MathML rate law)
through Kintecus USER syntax, with SBML events, delays, logical (SBML-qual) models and flux-balance models
handled through Kintecus Lua scripts and the Kintecus `-linprog` linear-programming solver.

## Results on the BioModels collection

Every curated [BioModels](https://www.ebi.ac.uk/biomodels/) entry was converted to a Kintecus `.kintpack`, run in
Kintecus and compared with the original SBML simulated by [libRoadRunner](https://libroadrunner.org/).
A model passes when Kintecus is within 4% of the SBML result for every species.

| | Models |
|---|---|
| Curated BioModels entries | 1,072 |
| SBML models (the other 9 are machine-learning models, not SBML) | 1,063 |
| **SUCCESS** — Kintecus reproduces the SBML (1,054 time courses within 4%, plus 5 flux-balance models whose optimum matches) | **1,059 (99.6%)** |
| … of which within 0.1% | 1,030 |
| Models libRoadRunner cannot run, or runs only at looser tolerances, that Kintecus passes | 27 |
| SBML Test Suite cases passed (of the 885 checkable cases) | 780 (88%) |

Every converted model was also checked for thermodynamically illegal loops with Kintecus mechanism validation
(`-MECHV`): 1,044 packs tested, 1,039 completed, 460 with no violation. See [`biomodels/mechv/`](biomodels/mechv).

Per-model results: [`biomodels/FINAL_RESULTS_TABLE.csv`](biomodels/FINAL_RESULTS_TABLE.csv) and
[`biomodels/BioModels_Kintecus_Catalog.xlsx`](biomodels/BioModels_Kintecus_Catalog.xlsx).
Full details, marks and layout: [`biomodels/README.md`](biomodels/README.md).

> **Kintecus itself is not included.** It is copyrighted, proprietary software; get it from
> [kintecus.com](https://www.kintecus.com). The full Kintecus-SBML download (SBML files plus Kintecus packs) and
> the Excel catalog of all runs are also available at [kintecus.com](https://www.kintecus.com),
> [kintecus.org](https://www.kintecus.org) and [scinix.com](https://www.scinix.com).

## What is here

| Folder | What it does |
|---|---|
| [`biomodels/sbml2kintpack/`](biomodels/sbml2kintpack) | **SBML → `.kintpack`** converter (`MAKE_KINTPACK.bat model.xml`) |
| [`biomodels/runkintpack/`](biomodels/runkintpack) | run a `.kintpack` in Kintecus from the command line, with field overrides |
| [`biomodels/kintpack2sbml/`](biomodels/kintpack2sbml) | **`.kintpack` → SBML** (L3V2) and SED-ML |
| [`biomodels/1_success_under_4pct/`](biomodels/1_success_under_4pct) | the verified packs |
| [`biomodels/4_linear_programs/`](biomodels/4_linear_programs) | flux-balance models as linear programs for Kintecus `-linprog` |
| [`biomodels/references/`](biomodels/references) | libRoadRunner reference results used by the checks |
| [`biomodels/plots/`](biomodels/plots) | Kintecus vs. SBML overlay plot for each model |
| [`biomodels/mechv/`](biomodels/mechv) | mechanism validation (`-MECHV`) results, a separate test |
| `biomodels/RUN_ALL_CHECKS.bat` | re-run every pack on your PC and compare it with the SBML |
| `biomodels/RUN_REGRESSION.bat` | after a Kintecus update: list packs that no longer pass |
| [`biomodels/converter/`](biomodels/converter) | the batch pipeline that built and verified the collection |
| `sbml2kintecus.py` | the original single-file converter (below) |

## Quick start

```bat
:: each step starts in the SBML2Kintecus folder

:: SBML -> Kintecus pack   (Python 3.8+:  pip install python-libsbml sympy libroadrunner numpy)
cd biomodels\sbml2kintpack
MAKE_KINTPACK.bat path\to\model.xml

:: run a pack in Kintecus  (Python 3.8+, no packages)
cd biomodels\runkintpack
runkintpack.bat ..\1_success_under_4pct\BIOMD0000000010.kintpack -p C:\Kintecus\Kintecus.exe

:: pack -> SBML            (pip install python-libsbml)
cd biomodels\kintpack2sbml
kintpack2sbml.bat ..\1_success_under_4pct\BIOMD0000000010.kintpack --validate

:: check the whole collection against the SBML results on your PC
cd biomodels
RUN_ALL_CHECKS.bat --folder 1_success
```

Packs can also be opened in the Kintecus GUI with **Load Package...**.

## The single-file converter: `sbml2kintecus.py`

The original lightweight converter: one SBML file in, three Kintecus input files out, standard library only.

### Output files

| File | Description |
|---|---|
| `MODEL.DAT` | Reaction mechanism (rate constant + equation per line) |
| `SPECIES.DAT` | Species initial conditions |
| `PARM.DAT` | Simulation parameters (temperature, time, accuracy, …) |

### Usage

```bash
# All defaults — writes MODEL.DAT, SPECIES.DAT, PARM.DAT in the current directory
python sbml2kintecus.py model.xml

# Explicit output paths
python sbml2kintecus.py model.xml -o MODEL.DAT -s SPECIES.DAT -p PARM.DAT

# Verbose warnings to stderr
python sbml2kintecus.py model.xml -v
```

### Supported SBML L2 features

- Integer and fractional stoichiometry
- Reversible reactions split into separate forward / reverse lines
- `stoichiometryMath` referencing global parameters
- Rate constants from local `kineticLaw/listOfParameters` **or** the
  model-level `listOfParameters` (used when kinetic laws carry no local params)
- Outer `compartment × rate` MathML wrapping automatically stripped
- Multi-compartment models: species renamed `speciesName{compartmentID}`
- SBML `<notes>` section preserved as `#`-prefixed comments in `MODEL.DAT`
- All output files use Windows CRLF line endings (required by Kintecus)

### Examples

| Model | Source |
|---|---|
| Field-Noyes Oregonator (BZ reaction) | `examples/BIOMD0000000040_oreg.xml` |
| Legewie 2006 Apoptosis (non-competitive) | `examples/BIOMD0000000103_url.xml` |

Pre-converted Kintecus files are in `examples/oregonator/` and
`examples/apoptosis/`.

### Requirements

Python 3.9+ — standard library only (`xml.etree.ElementTree`, `argparse`,
`pathlib`).  No third-party packages required.
