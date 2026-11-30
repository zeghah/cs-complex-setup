# CS complex setup

Turns a docked or AF2-predicted enzyme–substrate complex into an
energy-minimisation-ready GROMACS system in one command.

Built for C2ST / sulfotransferase complexes with a chondroitin sulfate (CS) or
dermatan sulfate (DS) oligosaccharide and the PAPS cofactor.

---

## Quick start

```bash
git clone <this repo>
cd cs-complex-setup
./install.sh                 # one time: conda env + force field + self-test
conda activate cs-setup
./run_tests.sh               # optional, verifies everything works

./setup_complex.sh my_complex.pdb CSA_12mer_Full --ter 0 1
```

`my_complex.pdb` is the raw docking or prediction output: protein, PAPS and the
glycan in one file, no preprocessing. The run creates
`my_complex_setup/` containing `em.tpr`, `topol_ions.top`, `index.ndx` and
`setup.log`.

Not sure which substrate to pass? Let the screener tell you:

```bash
python match_template.py -t templates my_complex.pdb
```

---

## Running a whole folder

```bash
./batch_setup.sh /path/to/structures --screen-only          # look first
./batch_setup.sh /path/to/structures --ter 0 1              # then run
```

You do **not** pass a substrate. Each structure's glycan is matched against the
template library and the right topology is chosen per file. A structure whose
chemistry is not in the library is reported and skipped, rather than forced onto
the wrong topology and failing later inside grompp.

Always do a `--screen-only` pass first. It prints the substrate detected for each
file and runs nothing, so mislabelled files surface in seconds instead of after a
long run. It also warns when a filename does not mention the substrate its
chemistry actually is.

Options:

```
  --screen-only      detect and report only, run nothing
  --substrate NAME   force one substrate for every file (skips detection)
  --jobs N           run N setups at once
  --force            rebuild setups that already exist (default: skip)
  --outdir-base DIR  where the *_setup folders go
  --pattern GLOB     which files to take (default *.pdb and *.pdbqt)
  --model N          for .pdbqt input, which MODEL to use (default 1)
```

Anything else is passed through to `setup_complex.sh`, so `--ter 0 1`,
`--conda-env base`, `--salt MgCl2` and so on all work.

Finished setups are skipped unless `--force`, so re-running after fixing one
failure costs nothing. Every run writes `batch_<timestamp>.tsv` next to the
input folder with one row per structure: substrate used, status, system size and
setup path.

`.pdbqt` input is converted automatically (`pdbqt2pdb.py`), so Vina output can be
fed in directly; `--model N` picks the pose.

## Why this exists

The substrate topology (`CARA.itp`) describes **chemistry only**: atoms, atom
types, charges, bonds, angles, dihedrals. None of it depends on coordinates.
So one `CARA.itp` per distinct substrate is reused for **every** docked pose of
that substrate, and CHARMM-GUI is not needed per structure.

CHARMM-GUI is needed only when the chemistry itself changes:

* a different sulfation pattern
* a different chain length
* a different epimer (GlcA vs IdoA)
* a different chain polarity (which sugar is at the reducing end)

Everything else — renaming and reordering atoms to match the topology, and
rebuilding the hydrogens that docking strips — is done here, from geometry.

## Substrate library

| `<SUBSTRATE>` | atoms | GalNAc sulfated | notes |
|---|---|---|---|
| `CSA_12mer_Full`    | 297 | 6/6 S4 | reducing end is GalNAc, unlike the others |
| `CSAC_hybrid_12mer` | 297 | 6/6 (S4,S4,S6,S4,S6,S4) | |
| `CSC_hybrid_12mer`  | 297 | 6/6 (S6,S4,S6,S4,S6,S4) | |
| `CSC_12mer`         | 288 | 3/6 S6 | half sulfated |
| `DSA_12mer`         | 288 | 3/6 S4 | IdoA backbone; half sulfated |
| `PAPS`              |  42 | – | cofactor, used in every complex |

`match_template.py` prints each entry's residue-by-residue fingerprint.

Sulfation density and chain polarity are **not** uniform across this library.
If you are comparing substrates against each other, check that the entries you
use are matched on both, or the comparison confounds them.

## What the driver does

| step | tool | replaces |
|---|---|---|
| 1 | `split_complex.py` | copying the protein out by hand |
| 2 | `remap_gag.py` | a CHARMM-GUI run per structure |
| 2b | `remap_gag.py --select phospho` | adding PAPS hydrogens in PyMOL, then `remap_PAPS.py` |
| 3 | `gmx pdb2gmx` | interactive force-field / water menus |
| 4 | `gmx editconf` | – |
| 5 | `merge_gro.py` | `cat` + fixing the atom count in vim |
| 5b | `strip_posres.py` | deleting the POSRES block from `CARA.itp` by hand |
| 6 | `patch_topol.py` | hand-editing `#include`s and `[ molecules ]` |
| 7–9 | box / solvate / ions | `mv ./#topol.top.1#` shuffling |
| 10 | `gmx make_ndx` | `1\|13\|14\|15\|16\|17`, which breaks when groups shift |
| 11 | `gmx grompp` | `-maxwarn 17` hiding real problems |

Hydrogens are rebuilt from the template's local geometry: an orthonormal frame
where the parent heavy atom has two or more heavy neighbours, otherwise internal
coordinates (bond, angle, dihedral), so methyl, hydroxyl and amide hydrogens come
out correct rather than smeared by a rigid-body fit. Output is checked for bond
lengths and steric clashes; the driver stops if either fails.

Ligand fragments are separated by **connectivity**, not residue name, so PAPS is
told apart from the glycan whether it is called `LIG`, `UNK` or `UNL`.

Input formats handled:

* single-residue `UNL` (AutoDock / Vina-Carb)
* GLYCAM per-residue naming with separate `SO3` residues (GLYCAM-Web, AF2 builds)

## Options

```
./setup_complex.sh <complex.pdb> <SUBSTRATE> [options]

  --outdir DIR       where to build (default: <complex basename>_setup, next to the repo)
  --conda-env NAME   conda env whose python to use (e.g. cs-setup)
  --ter N C          pdb2gmx -ter answers for the N- and C-terminus
  --salt NaCl|MgCl2  default NaCl
  --conc M           default 0.15
  --ff NAME          force field dir without .ff (default charmm36-jul2022)
  --water MODEL      default tip3p
  --maxwarn N        grompp -maxwarn (default 0: warnings are printed, not buried)
  --no-paps          complex has no PAPS
  --stop-after STEP  remap | topol | box | solvate | ions | em
```

`--stop-after remap` runs only the splitting and remapping — no GROMACS — so you
can open the remapped ligands in PyMOL and confirm placement before committing
to a full setup. Good habit for a new substrate.

`--ter 0 1` reproduces the termini used for the existing C2ST setups. Omit it and
pdb2gmx uses its defaults, which makes the system non-comparable with those runs.

## Position restraints

`CARA.itp` from CHARMM-GUI carries an `#ifdef POSRES` / `[ position_restraints ]`
block whose force constants are the macros `POSRES_FC_BB` and `POSRES_FC_SC`.
The mdp files set `define = -DPOSRES` but do not define those macros, so grompp
fails. `strip_posres.py` removes that block from the working copy; the template
is never modified. The `#ifdef DIHRES` block is left alone, since `DIHRES` is
never defined and is therefore inert.

## Adding a substrate

After a CHARMM-GUI run, create `templates/<NAME>/` with:

* `CARA.itp` — from `gromacs/toppar/`
* `template.pdb` — the glycan with all hydrogens, in `CARA.itp` atom order.
  Take `step1_pdbreader.pdb` and keep the `CARA` segment.
  **The `*_cara.pdb` files are CHARMM-GUI *inputs* and have no hydrogens — do
  not use those.**

Then run `./run_tests.sh`: test 1 checks that every template's `.itp` and `.pdb`
agree atom for atom, which is the failure that would otherwise surface much
later as a grompp atom-count error.

## Other tools

* `match_template.py` — screen a directory of structures; reports which
  `CARA.itp` to reuse per file, or flags ones needing a new CHARMM-GUI run
* `truncate_gag.py` — shorten a GLYCAM-built glycan from the non-reducing end,
  capping the new terminus properly (`4ZB` → `0ZB` plus an `H4O` hydroxyl
  hydrogen, rotamer chosen for clearance). Deleting the lines alone leaves an O4
  with no bonding partner and no hydrogen.
* `gag_sequence.py` — reads a glycan's sequence and sulfation order straight off
  the connectivity, independent of residue names, atom names and file format
  (GLYCAM, single-residue `UNL`, pdbqt, CHARMM all give the same answer). Use it
  to answer "what is actually in this file" rather than trusting the filename.
* `pdbqt2pdb.py` — pull any MODEL out of an AutoDock/Vina `.pdbqt` as a clean PDB
  with real element symbols; reports the Vina score.
* `check_deps.sh` — lists every python on the machine and whether each has the
  required modules. Run this first when something import-errors.

## Requirements

* GROMACS (`gmx` on PATH) for steps 3 onward
* conda, for the `cs-setup` environment (`numpy`, `networkx`)
* the CHARMM36 GROMACS port in `charmm36-jul2022.ff/`; `install.sh` copies it
  from a neighbouring setup directory if it finds one

## Layout

```
cs-complex-setup/
├── setup_complex.sh        the driver
├── install.sh  run_tests.sh  check_deps.sh
├── remap_gag.py  split_complex.py  merge_gro.py
├── patch_topol.py  strip_posres.py  match_template.py  truncate_gag.py
├── environment.yml
├── templates/<SUBSTRATE>/{CARA.itp,template.pdb}
├── mdp/                    ions, em, nvt, npt, md_300
└── tests/data/             reference structures used by run_tests.sh
```
