# enCAGE

**Cargo Assessment for Guided Encapsulation** — predict the likely ferritin-nanocage
encapsulation outcome for a protein cargo, from its PDB structure alone.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21699917.svg)](https://doi.org/10.5281/zenodo.21699917)
[![Web app](https://img.shields.io/badge/web%20app-encage.app-2563eb)](https://encage.app)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

`encage_core.py` implements the descriptor-guided framework described in:

> Haocheng Li and Sheiliza Carmali. *A Descriptor-Guided Framework for Protein
> Encapsulation in Apoferritin Nanocages.*

Apoferritin is a 24-subunit protein shell, ~12 nm across, enclosing a hollow ~8 nm
cavity. Under acid it disassembles into subunits; restoring neutral pH drives it to
reform, sweeping up whatever cargo is nearby. Which *protein* cargos load cleanly —
and which don't — is governed not by size alone but by the interplay of three
physicochemical descriptors. enCAGE computes those descriptors from a single
structure and applies the framework's hierarchical decision rule.

> **enCAGE is a heuristic design aid, not a validated classifier.** Its thresholds are
> calibrated on a small in-house cargo panel (equine apoferritin, pH cycling) and are
> exposed as adjustable parameters. Use it to triage candidate cargos before
> experimental work, not to make definitive calls.

---

## Install

Python 3.8+ and three scientific packages:

```bash
pip install numpy scipy biopython
```

Then drop `encage_core.py` into your project, or clone this repo and import from it.
There are no other dependencies and nothing to build.

## Quick start

```python
from encage_core import analyze_pdb

result = analyze_pdb("4CHA.pdb", stem="4CHA", chains=["A", "B", "C"])

print(result["regime_number"])   # 'I'
print(result["regime_label"])    # 'Efficient luminal encapsulation'
print(result["dmax_nm"])         # 5.26
for note in result["notes"]:
    print("-", note)
```

`analyze_pdb` returns a plain, JSON-serialisable dict — the module is a library, not
a command-line tool, so it drops straight into a script, a notebook, or a web API.

---

## The three descriptors

| Descriptor | What it captures | How enCAGE computes it |
|---|---|---|
| **Steric compatibility** | Whether the cargo physically fits the ~8 nm cavity | Maximum dimension (Dmax) from all heavy-atom pairwise distances; molecular volume ÷ 268 nm³ cavity volume |
| **Electrostatic complementarity** | Whether the surface clashes with the negatively charged cage interior | Net charge at pH 7.4, Henderson–Hasselbalch over the sequence (EMBOSS pKa set) |
| **Structural organisation** | Whether an oversized cargo can flex and repack during reassembly | **Not computed** — user-supplied via the `multidomain` flag (see below) |

Principal-axis dimensions (length × width × thickness) and relative shape anisotropy
(κ², 0 = sphere, 1 = rod) are also returned as descriptive context; they do not enter
the decision.

## The decision

Descriptors are evaluated in a fixed hierarchy — electrostatics first, because a
strongly cationic surface overrides everything else; then sterics; then, only for
oversized cargo, structural organisation.

```
net charge ≥ +5.0 ?  ──yes──►  Regime III   charge-driven off-pathway assembly
        │no
Dmax ≤ 8.0 nm ?      ──yes──►  Regime I     efficient luminal encapsulation
        │no
multidomain / flexible ?
        ├─ True   ──────────►  Regime II    accommodation, structural-organisation dependent
        ├─ False  ──────────►  NE           predicted: no encapsulation
        └─ None   ──────────►  II/NE        unresolved — flag required
```

| Outcome | `regime_number` | Meaning |
|---|---|---|
| **Regime I** | `"I"` | Compact and charge-compatible. Loads cleanly; in the calibration panel, luminal encapsulation *improved* enzyme turnover and storage stability. |
| **Regime II** | `"II"` | Exceeds the nominal cavity, but multidomain/flexible architecture permits adaptive packing. Worth testing, not guaranteed. |
| **Regime III** | `"III"` | Strongly cationic surface. Forms heteroprotein complex coacervates with the subunits instead of encapsulating — cargo is retained but substrate accessibility is compromised. |
| **NE** | `"NE"` | Oversized *and* single-domain/rigid. No route to adaptive packing, so encapsulation is not predicted. |
| *Unresolved* | `"II/NE (unresolved)"` | Oversized, but the `multidomain` flag was not supplied. |

### `NE` is not a fourth regime

Regimes I–III were each characterised experimentally. `NE` was not: the calibration
panel contained no oversized, rigid, single-domain protein, so this branch follows
from the logic of the framework rather than from data. It marks the boundary at which
encapsulation is expected to fail, and **remains to be tested**. It is deliberately
returned as `"NE"` rather than `"IV"` so that downstream consumers cannot mistake it
for a validated regime.

### The `multidomain` flag

Conformational flexibility cannot be judged from a single static structure, so enCAGE
does not infer it. Pass it explicitly:

```python
analyze_pdb("1AO6.pdb", stem="1AO6", chains=["A"], multidomain=True)   # → Regime II
analyze_pdb("rigid.pdb", stem="RIGID", multidomain=False)              # → NE
analyze_pdb("rigid.pdb", stem="RIGID")                                 # → unresolved
```

The flag is consulted **only** for oversized cargo that has already passed the
electrostatic check — it is ignored otherwise, so it is harmless to set on every call.
Left as `None`, oversized cargo is reported as unresolved rather than being silently
assigned to Regime II.

---

## API

### `analyze_pdb(pdb_path, stem, pH=None, cationic_threshold=None, overrides=None, multidomain=None, chains=None)`

Runs the full pipeline on one PDB file and returns a dict.

| Parameter | Description |
|---|---|
| `pdb_path` | Path to the `.pdb` file. |
| `stem` | Label for the cargo (uppercased in the output). |
| `pH` | Override the default pH of 7.4 for the charge calculation. |
| `cationic_threshold` | Override the default Regime III cutoff of +5.0. |
| `overrides` | Dict accepting `net_charge` and/or `ses_volume_A3` — used verbatim (see *Accuracy* below). |
| `multidomain` | `True` / `False` / `None`. See above. |
| `chains` | Iterable of chain IDs to restrict to. HETATM records (ligands, waters, ions) are always excluded. |

**Returned keys**

| Key | Type | Notes |
|---|---|---|
| `protein` | str | `stem`, uppercased |
| `length_nm`, `width_nm`, `thickness_nm` | float | principal-axis dimensions |
| `dmax_nm` | float | maximum dimension |
| `volume_nm3`, `volume_ratio` | float \| None | volume, and volume ÷ 268 nm³ |
| `volume_source` | str | `"provided"` or `"grid van der Waals estimate (approximate)"` |
| `net_charge` | float \| None | at `ph` |
| `charge_source` | str | `"provided"` or `"estimated (Henderson-Hasselbalch)"` |
| `ph`, `cationic_threshold` | float | thresholds actually used |
| `kappa2` | float | relative shape anisotropy |
| `multidomain` | bool \| None | echoed back |
| `regime_number` | str | `"I"`, `"II"`, `"III"`, `"NE"`, `"II/NE (unresolved)"` |
| `regime_label` | str | human-readable outcome |
| `notes` | list[str] | caveats: tentative calls, high occupancy, non-standard residues, the untested status of `NE` |

**Always read `notes`.** They carry the boundary conditions — a charge sitting just
over the Regime III threshold, a volume ratio high enough to reduce loading
efficiency, non-standard residues skipped in the charge sum.

### Other public functions

`classify_regime(q, dmax_nm, vol_ratio, cfg, multidomain=None)` applies the decision
rule to descriptors you already have, without touching a structure file — useful for
re-analysing published values:

```python
from encage_core import classify_regime, DEFAULTS
num, label, notes = classify_regime(q=-18.9, dmax_nm=9.3, vol_ratio=0.28,
                                    cfg=DEFAULTS, multidomain=True)
```

`load_structure_from_path`, `principal_dimensions`, `maximum_dimension`,
`relative_shape_anisotropy`, `sequence_from_structure`, `net_charge` and
`grid_vdw_volume` are available individually. `AnalysisError` is raised for
unparseable or near-empty structures (fewer than 10 heavy atoms).

### Version

`encage_core.__version__` identifies the release. Bump the minor or major
component when a prediction could change for the same input, the patch component
otherwise — so a version match is a real guarantee that two runs are comparable.

```python
import encage_core
encage_core.__version__   # '0.1.0'
```

Versions below `1.0.0` are pre-publication: the descriptor thresholds and output
format may still change. **`1.0.0` is the release cited in the manuscript** — use
it, or a later `1.x`, if you need results that match the paper.

The web app reports the version it is running at
[api.encage.app/api/health](https://api.encage.app/api/health) and in its About
page footer, which is the quickest way to check that a result you got online
matches the library version you have locally.

### Tuning thresholds

`DEFAULTS` holds the four adjustable parameters — `cationic_threshold` (5.0),
`cationic_warn_low` (3.0), `high_occupancy` (0.5) and `pH` (7.4). `CAVITY_VOLUME_NM3`
(268.0) and `CAVITY_DMAX_NM` (8.0) describe the equine apoferritin lumen. Pass a
modified copy of `DEFAULTS` to `classify_regime` to re-tune for a different cage.

---

## Accuracy and limitations

**Volume is approximated.** The manuscript uses ChimeraX solvent-excluded (SES)
volumes. To stay dependency-free, this module instead computes a grid-based van der
Waals union volume (0.9 Å spacing), which *underestimates* SES volume because no
probe is rolled over the surface. It is labelled `"grid van der Waals estimate
(approximate)"` in the output. For manuscript-consistent numbers, supply your
ChimeraX volume via `overrides={"ses_volume_A3": ...}`.

**Charge is estimated.** The built-in Henderson–Hasselbalch calculation typically
differs from Prot pi by ~1–1.5 charge units. Supply a Prot pi value via
`overrides={"net_charge": ...}` for the definitive call — this matters most when a
cargo sits near the +5.0 Regime III threshold.

**Very large structures are subsampled** for speed: pairwise distances above 6,000
heavy atoms and grid volume above 8,000, both with a fixed random seed so results are
reproducible.

**Thresholds are system-specific.** Comparison against independent literature
indicates the descriptor *axes* generalise across ferritin-family cages, but the
quantitative *boundaries* — particularly the charge at which assembly turns
off-pathway — are calibrated for equine apoferritin under pH cycling. Cages that
assemble by a different mechanism need re-tuning. Archaeal ferritin (AfFtn), for
example, co-assembles *around* a sufficiently cationic cargo, the opposite of passive
pH-cycling, so a cargo flagged Regime III here can encapsulate cleanly there.

**Loading is not the same as function.** Only true luminal encapsulation preserved
catalytic activity in the calibration panel; charge-driven off-pathway assembly
retained the protein but blocked substrate access. Evaluate colloidal behaviour and
functional retention alongside encapsulation efficiency.

---

## Web app

No installation needed if you just want a prediction: **[encage.app](https://encage.app)**
runs the same module in the browser. Upload a PDB file or type a 4-character PDB ID,
set the multidomain flag, and get the descriptor table, notes and a CSV export.

The app wraps this module unchanged, so it and a local `analyze_pdb` call return
identical results for identical inputs. The one caveat: the hosted version has no
ChimeraX available, so it always uses the grid volume estimate unless you supply a
solvent-excluded volume under Advanced options.

Source, and instructions for self-hosting it:
[github.com/scarmali/encage\_webapp](https://github.com/scarmali/encage_webapp)

## Citation

If you use enCAGE, please cite the manuscript above and the archived software:

> Li, H. and Carmali, S. enCAGE: Cargo Assessment for Guided Encapsulation.
> Zenodo. https://doi.org/10.5281/zenodo.21699917

That is the **concept DOI**: it covers every release and always resolves to the
latest. To cite one specific release instead, use its version DOI — v0.1.0 is
[10.5281/zenodo.21699918](https://doi.org/10.5281/zenodo.21699918), and each
later release gets its own, listed in the Versions box on the Zenodo record.

A `CITATION.cff` is included, so GitHub's "Cite this repository" button will
generate BibTeX or APA for you.

## Contact

Sheiliza Carmali — <s.carmali@qub.ac.uk>
School of Pharmacy, Queen's University Belfast, Belfast BT9 7BL, United Kingdom

## Licence

MIT — see [LICENSE](LICENSE). You are free to use, modify and redistribute enCAGE,
including commercially, provided the copyright notice and licence text are retained.
The software is provided "as is", without warranty of any kind.

The licence does not require attribution beyond that notice, but if enCAGE contributes
to published work, please cite the manuscript and the archived release as above.
