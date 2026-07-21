# enCAGE — Cargo Assessment for Guided Encapsulation

enCAGE predicts the likely **apoferritin assembly regime** for a candidate
protein cargo directly from its 3D structure, using three physicochemical
descriptors: steric compatibility, electrostatic complementarity, and
structural organisation.

It accompanies the manuscript *"A Descriptor-Guided Framework for Protein
Encapsulation in Apoferritin Nanocages"* (Li & Carmali, Queen's University
Belfast).

## Scope and calibration (please read)

enCAGE is a **heuristic design aid / hypothesis generator, not a validated
classifier.** Its regime boundaries are calibrated on a small in-house cargo
panel (equine apoferritin, pH cycling). The descriptor *axes* are transferable
across ferritin-family cages, but the *quantitative thresholds* — in particular
the net charge at which assembly becomes off-pathway — are specific to equine
apoferritin. Thresholds are exposed as adjustable parameters and are expected
to be re-tuned as further data accrue.

## What it computes

From a single PDB structure, enCAGE returns:

- **Steric** — maximum dimension (D<sub>max</sub>), solvent-excluded volume,
  and protein-to-cavity volume ratio (cavity taken as an 8 nm sphere, 268 nm³).
- **Electrostatic** — net charge at pH 7.4.
- **Structural organisation** — reported alongside the geometry; oversized
  cargos are returned as a *Regime II flag* rather than a definitive call,
  because flexibility cannot be judged from a single static structure.
- **Predicted regime** — I (efficient luminal encapsulation), II
  (accommodation, structural-organisation dependent), or III (charge-driven
  off-pathway assembly), via a hierarchical decision scheme (electrostatics →
  sterics → structural organisation).

## Reproducing the manuscript values (important)

The manuscript descriptors were computed with two external tools:

| Descriptor | Manuscript method | enCAGE built-in fallback |
|---|---|---|
| Net charge (pH 7.4) | **Prot pi** | Henderson–Hasselbalch estimate (EMBOSS pKa set) |
| Solvent-excluded volume | **ChimeraX** (probe 1.4 Å) | grid van-der-Waals-union approximation |

The built-in estimators are convenience fallbacks for users **without** ChimeraX
or a Prot pi value; they are approximate and **do not reproduce the Table 1
numbers**. To reproduce the paper, supply the Prot pi net charge and ChimeraX
volume as overrides. `reproduce_tables.py` does exactly this:

```bash
pip install -r requirements.txt
python reproduce_tables.py
```

`reproduce_tables.py` regenerates **both** paper tables:

- **Table 1** (in-house panel) is rebuilt from the deposited structures (1LYZ,
  4CHA, 1AO6): the script retains the manuscript chains, removes
  waters/ions/ligands, applies the Prot pi / ChimeraX overrides, and checks the
  volume ratios, computed D<sub>max</sub>, and predicted regimes against Table 1.
- **Table 4** (external validation) is reproduced at the decision-logic level:
  the published descriptors for the literature cargos (cytochrome c, GFP
  variants, ferredoxin) are passed to enCAGE's regime classifier and the
  predicted base regime is checked. The script also prints the reported outcome
  in each cage, making explicit where the equine-calibrated prediction diverges
  from the reported result because of cage-specific chemistry (the a/b
  annotations in the paper).

## Library use

```python
from encage_core import analyze_pdb

# Built-in estimators (approximate):
result = analyze_pdb("structures/1LYZ_sel.pdb", stem="1LYZ")

# Manuscript-consistent (recommended): supply Prot pi charge and ChimeraX volume
result = analyze_pdb(
    "structures/1LYZ_sel.pdb", stem="1LYZ",
    overrides=dict(net_charge=6.24, ses_volume_A3=15880.0),
)
print(result["regime_number"], result["regime_label"], result["volume_ratio"])
```

`analyze_pdb` returns a plain, JSON-serialisable dict. Optional arguments:
`pH`, `cationic_threshold`, and `overrides` (`net_charge`, `ses_volume_A3`).

### Input preparation

enCAGE analyses **all heavy atoms in the file it is given**. It does not select
chains or strip solvent internally, so prepare inputs to match the intended
analysis: retain only the chains of the functional assembly and remove
crystallographic waters, ions, and ligands before running (see
`prepare_structure()` in `reproduce_tables.py` for a minimal example).

## Files

- `encage_core.py` — descriptor + regime logic (importable).
- `reproduce_tables.py` — regenerates manuscript Table 1 from the PDB entries.
- `requirements.txt`, `LICENSE`.

## Citation

If you use enCAGE, please cite the manuscript and this software archive
(Zenodo DOI: _to be added on release_).

## License

MIT — see `LICENSE`.
