<div align="center">
  <div>&nbsp;</div>
  <img src="docs/chemblq.png" width="300"/>

  <a href="https://j2ho.github.io/chembl-q/">Project Webpage</a>
</div>

A pipeline that curates ChEMBL into a virtual screening benchmark, and a dataset built with it.

Most released scoring models are trained on PDBbind or BioLiP and then scored on DUD-E, DEKOIS 2.0 or LIT-PCBA. Those benchmarks were assembled from targets that have crystal structures, which is the criterion that put the same targets in PDBbind and BioLiP, so the models are being scored on receptors they were trained on. Measured with this pipeline: **98–100% of DUD-E, DEKOIS 2.0 and LIT-PCBA targets have a sequence homolog in PDBbind + BioLiP, and 93–100% have a pocket within 1 Å, at a median pocket RMSD of 0.00 Å.**

ChEMBL-Q keeps the two apart. 1,081 targets are offered for training and they are the ones those sets already cover; 425 are held back as the benchmark, and none of them has a homolog in PDBbind, in BioLiP, or in the training split itself. Whatever a model was trained on, it can be scored here.

Everything the pipeline measures ships with the data, including the overlap that remains.

---

## The dataset

```
    1,506 targets    single-pocket, structure-backed
  282,829 actives    exact measurement at or below 10 µM
   60,701 inactives  experimentally measured, kept apart from decoys
   25,964 weak       binding observed, but above the active cut
3,139,682 pairs      property-matched, receptor-aware decoys

train  1,081 targets   97,685 actives   median 17 per target
test     425 targets    8,367 actives   median  2 per target
```

The 282,829 is every active. The per-split counts are clustered representatives, 106,052 of them, which is what a decoy block is attached to.

**What the test split guarantees.** No test target has a PDBbind or BioLiP homolog at 0.4 identity, none was built from a PDB entry those sets hold, and none is within 0.4 identity of a training sequence. Median pocket RMSD from a test pocket to its closest external pocket is 2.01 Å, against 0.25 Å for train — a consequence of the sequence rules, since no split decision is made on geometry.

**What it does not guarantee.** The split is on targets, not compounds. 14.7% of the held-out compounds are also in the shipped clustered training list (`train.txt`), and 29.9% share a Murcko scaffold with one. Run a ligand-only control before attributing performance to structure; the per-target `actives.tsv` files are there to build a compound-disjoint evaluation from if you need one.

Pocket novelty is reported, not enforced: `chembl_targets.tsv` carries each target's distance to its closest PDBbind or BioLiP pocket, and `pass_pocket_*` turns that into a flag. Filtering on it would remove the data-rich targets, because a heavily targeted fold is also one those sets hold many structures of, so the choice is left to you. Note that the flags count a missing distance as a pass.

---

## What to score on

The dataset lives at [huggingface.co/datasets/MotifScreen-dev/motifscreen-benchmark](https://huggingface.co/datasets/MotifScreen-dev/motifscreen-benchmark), in three archives: `chembl-q-benchmark.tar.gz` (44 MB), `chembl-q-curation.tar.gz` (45 MB) and `chembl-q-aligned-structures.tar.gz` (1.3 GB). No DOI until publication. `chembl-q-benchmark.tar.gz` is the part you need to evaluate a model, and its `core/` is the recommended 125: a target table, a labeled screening list per target, the receptor model each pocket is defined on, and the pocket centers. Every table is TSV carrying SMILES, so nothing has to be reconstructed and `compound_pool.pkl` never has to be opened.

```
chembl-q/core/targets.tsv             125 rows: counts, pocket overlap, subset flags,
                                      same-family decoy count, the pocket's ligand
chembl-q/core/screen/{UniProt}.tsv    chembl_id, label, smiles, decoy_for
chembl-q/core/receptors/{UniProt}.pdb the model the pocket is defined on
chembl-q/core/pockets.tsv             pocket center, from the ranked structure's ligand
chembl-q/full/                        the same four, for all 425 targets
chembl-q/subsets/*.txt                id lists: core_125, strict_2A_52, pocket_2A_237,
                                      pocket_1A_366, noncofactor_393, featurized_125
chembl-q/excluded_targets.tsv         targets held out of the benchmark, with the reason

label = active   a binder, exact measurement at or below 10 µM
        decoy    assumed non-binder, an active of a dissimilar receptor
        inactive measured non-binder
```

**Score on the 125 targets with at least five actives** (`pass_reps5`). That is 29% of the held-out targets and 95% of the compounds — 208 of the 425 have exactly one active, where a per-target AUC reduces to the rank of a single compound and averaging them reports mostly noise. All 425 ship anyway: one measured active is still a measurement, and a method that ranks one compound against thirty controls may want them.

|                             | targets | actives | decoy assignments | median actives | same-family decoys |
|-----------------------------|--------:|--------:|------------------:|---------------:|-------------------:|
| everything held out         |     425 |   8,367 | 247,213 |              2 | 4,980 (2.0%) |
| **at least 5 actives**      | **125** | **7,913** | **234,442** |         **17** | **4,680 (2.0%)** |
| + no pocket within 1 Å      |      97 |   6,120 | 180,932 |             17 | 3,260 (1.8%) |
| strict (`pass_strict_2A`)   |      52 |   3,343 |  98,305 |           22.5 | 2,443 (2.5%) |

The strict set drops every target whose pocket comes within 2 Å of a PDBbind or BioLiP one, and then asks for five actives whose Murcko scaffold appears nowhere in the training split. Note what that second condition is and is not: it filters *targets*, not actives, so the 3,343 actives of those 52 targets include 509 whose scaffold a model may have seen. Report the primary set; use the strict set to show a result is not an artifact of the overlap that remains.

Four things the table does not say. Decoys and measured inactives are different claims and should not be pooled — a decoy is an assumption, an inactive is a measurement, and there are 7,320 of the latter against 247,213 decoy assignments.

`n_actives_organic_only` counts the actives a conventional featurizer can read: two targets (P0A9P4, P36776) are almost entirely selenium or boronic-acid chemistry, which MMFF94 has no parameters for. They are recorded rather than removed, because which elements a model can read is the model's property, not the target's.

`n_decoys_same_family` is the honest caveat. A decoy is an active of a receptor dissimilar to this one by sequence identity and pocket RMSD, but 2.0% of assignments are still a documented active of a target sharing this one's full ChEMBL protein classification path. Neither bar can reach them: 97.75% already have a usable pocket RMSD, so it is not a coverage gap, and 85% survive relaxing sequence identity to 0.4 **and** pocket RMSD to 3.0 Å. The column is reported rather than filtered, and the per-target spread is what matters far more than the average. Across the 425 the median target is at **0%** and 240 of them are exactly zero; the mean is 2.8% because a handful are badly affected. Within the scoring set of 125: median 0.67%, 43 targets clean, 90th percentile 12.0%, and P56389 at 42.1%. Q9Y6N5 sits at 19.0% and is in the strict 52. So a per-target number worth leaning on should be read against that target's own figure, never against the 2.0% aggregate.

`pass_pocket_noncofactor` is the one to check before trusting a per-target result. The dataset's premise is that a target's actives bind the pocket it defines, and for 11 of the 125 nothing in the data supports that: every structure's pocket was taken from a tightly bound prosthetic group (heme, FAD, FMN, PLP, TPP or an iron-sulfur cluster). A cofactor stays bound and is not what a drug displaces. `pocket_cofactor_status` says which of two situations applies, because they are not the same problem:

| status | meaning | targets | in the 125 | in the strict 52 |
|--------|---------|--------:|-----------:|-----------------:|
| `displaced` | a drug-like ligand is in some structure but the cofactor won the per-structure ranking | 60 | 6 | 2 |
| `unverifiable` | no structure of the target holds a drug-like ligand at all | 27 | 5 | 1 |

**The `displaced` pockets are wrong now and will move.** A release that rebuilds pockets will put them on the drug, so those are exactly the targets whose numbers change between releases. The `unverifiable` ones never will: there is nothing to move them to.

Dropping all eleven leaves **114** and **49**. Report the 125, and quote the 114 alongside it if a reviewer would otherwise wonder.

The flag does not fire where a cofactor site genuinely is the drug site. For cytochromes P450, the nitric oxide synthase oxygenase domain, aromatase and the peroxidases, inhibitors stack on the cofactor's distal face, and all 26 such accessions have a drug-bound structure, which puts them in `displaced` rather than `unverifiable`. What `unverifiable` catches is globins, electron-transfer cytochromes, and cases like DHODH whose drug site is a separate channel.

---

## Pipeline

| Stage | Command | Output |
|-------|---------|--------|
| 1. Compounds and activities | `curate` | `{target}/actives.tsv`, `inactives.tsv`, `weak.tsv`, `measured.tsv` |
| 2. Protein structures | `filter-proteins` | `aligned/*.pdb`, `pocket_info.csv`, `sequences.fasta`, `best_structure.tsv` |
| 3. Active clustering | `cluster-actives` | `{target}/actives_clustered.tsv` |
| 4. Compound pool | `build-pool` | `compound_pool.pkl` |
| 5. Receptor similarity | `receptor-sim` | `pairwise_seqid.tsv`, `pairwise_pocket_hungarian.tsv` |
| 6. Decoy selection | `select-decoys` | `{target}/decoys.tsv` |
| 7. External pocket overlap | `external-pockets`, `pocket-leakage` | `external_pocket_best.tsv`, `external_pocket_hits.tsv` |
| 8. Train/test split | `split` | `train.txt`, `test.txt`, `chembl_targets.tsv` |

Stage 7 writes a table stage 8 reads, so it runs first. Each stage reads the previous stage's output, so a run can be resumed or a single stage re-run with different settings.

---

## Installation

```bash
conda create -n chembl-q python=3.11
conda activate chembl-q
git clone https://github.com/j2ho/chembl-q
cd chembl-q
pip install -e .          # rdkit, numpy, pandas, scipy, requests, tqdm, click, nurikit
pip install -e ".[dev]"   # adds pytest
```

The Python import is `nuri`; the PyPI package is `nurikit`. `pyproject.toml` handles that.

**MMseqs2** must be on `PATH` for stages 5 and 8: [github.com/soedinglab/MMseqs2](https://github.com/soedinglab/MMseqs2). Structure alignment uses `nurikit`'s TM-align bindings, so no separate TMalign binary is needed. `wget` is used for AlphaFold downloads.

---

## Quick start

```bash
bash run_full.sh          # the whole pipeline at the settings this dataset was built with
```

Or a stage at a time. `config.json` is the scientific contract — without it the defaults are much looser and the result will not match the shipped dataset.

```bash
DATA=chembl-q-data

chembl-curator curate --database chembl_36.db --config config.json --output $DATA
chembl-curator filter-proteins --curated-dir $DATA --n-processes 32 --cache-dir pdb_cache/
chembl-curator cluster-actives --data-dir $DATA --dist-thresh 0.3 --workers 32
chembl-curator build-pool --data-dir $DATA
chembl-curator receptor-sim --data-dir $DATA --mode seqid --seqid-threads 32
chembl-curator receptor-sim --data-dir $DATA --mode pocket \
    --pocket-method hungarian --pocket-radius 8.0 --workers 32 \
    --output $DATA/pairwise_pocket_hungarian.tsv
chembl-curator select-decoys --data-dir $DATA --max-decoys 30 \
    --pocket-rmsd-thresh 2.0 --min-matched-residues 15 \
    --pocket-rmsd-tsv $DATA/pairwise_pocket_hungarian.tsv
chembl-curator pocket-leakage --data-dir $DATA --cache external_pockets.npz
chembl-curator split --data-dir $DATA --seqid 0.4 --valid-frac 1.0 --threads 32
```

Rough timings at 32 cores: stage 1 ~30 min, stage 2 ~3 h with a warm structure cache, stages 3–5 ~10 min, stage 6 ~45 min, stage 7 ~75 min, stage 8 ~2 min.

---

## Stage reference

### Stage 1: `curate`

Pulls actives, measured inactives and the full tested list out of ChEMBL.

Labeling is by relation, not by threshold alone. An exact measurement (`=`, `<=`) at or below 10 µM is an active. A censored `>` record is non-binding evidence and its strength is the concentration tested, so `>` at or above 100 µM is an inactive. When a compound has both, the conflict is settled by potency rather than by counting records: a compound measured at 0.34 nM across 75 assays stays active despite one depositor calling it inactive, and is tagged contested.

Requiring `pchembl_value >= 5` means only `=` records survive in practice — ChEMBL does not assign a pChEMBL to censored rows.

**Five classes are decided; four are written, across three files.** Every compound-target pair is sorted into one of:

| Class | Meaning | Where it lands |
|-------|---------|----------------|
| `active` | exact measurement at or below 10 µM | `actives.tsv` |
| `inactive_annotated` | an explicit inactive `activity_comment` | `inactives.tsv`, evidence `annotated` |
| `inactive_potency` | a censored `>` at or above 100 µM | `inactives.tsv`, evidence `potency` |
| `weak` | exact measurement, but above 10 µM | `weak.tsv` |
| `uninformative` | only censored records below 100 µM | **nowhere** |

A pair carrying both kinds of inactive evidence is written with evidence `annotated;potency`. In the shipped data: 52,579 `annotated`, 7,651 `potency`, 471 both.

`weak` is the one to know about, and it now ships. Binding was observed and it is real information — the compound is simply too weak to call an active. A benchmark is still right to drop it, because a borderline compound belongs in neither column, but for **training** it is a signal, and it used to be unrecoverable from the shipped files: a weak compound appeared only as a bare ID in `measured.tsv`, indistinguishable from one that was tested and found inert. `weak.tsv` carries 25,964 pairs across the 1,506 shipped targets (75,657 over everything stage 1 curates, most of it on targets that never pass the structure filter). It also does work inside the pipeline now — see the decoy reference set in stage 6.

**Verified inactives are not decoys, and the dataset keeps them apart.** Two different kinds of negative ship here:

- `inactives.tsv` — it was tested and confirmed inactive. Trustworthy, scarce (60,701 pairs), and biased by what anyone bothered to test.
- `decoys.tsv` — generated: actives of other, dissimilar receptors, property-matched to each active. Plentiful (3,139,682 pairs) and controllable, but an assumption. Nobody checked that these do not bind.

`measured.tsv` is what keeps the two from mixing. Any compound with *any* ChEMBL record against a target — active, inactive, weak, uninformative — is barred from being that target's decoy, because guessing about a pair someone has direct evidence for is indefensible. The benchmark is scored on the generated decoys; the verified inactives sit alongside so a harder, assumption-free evaluation can be built from them.

```bash
chembl-curator curate --database chembl_36.db --config config.json --output $DATA
chembl-curator curate --create-config myconfig.json   # write an example config
```

Every field of `config.json` is applied; there are no silently enabled defaults. The shipped file:

```json
{
  "target_types": ["SINGLE PROTEIN"],
  "activity_types": ["Kd", "Ki", "IC50", "EC50"],
  "relations": ["=", "<="],
  "units": ["nM", "uM"],
  "activity_thresholds": {"nM": 10000.0, "uM": 10.0},
  "min_pchembl_value": 5,
  "min_heavy_atoms": 5,
  "max_heavy_atoms": 80,
  "require_standard_flag": false,
  "exclude_invalid_data": true,
  "exclude_duplicates": true,
  "min_confidence_score": 6,
  "assay_types": ["B"],
  "bao_formats": ["BAO_0000357"],
  "extract_negatives": true,
  "active_max_nm": 10000.0,
  "inactive_min_nm": 100000.0,
  "conflict_decisive_nm": 1000.0
}
```

Actives and negatives share every assay-quality filter. Only `standard_type` differs: an inactive compound has no IC50 to report, so its result is filed under "% Control" or "Inhibition" instead, and restricting negatives to potency types would drop about 90% of depositor inactive calls.

### Stage 2: `filter-proteins`

Fetches structures, aligns them, and keeps targets with a single binding pocket.

```bash
chembl-curator filter-proteins --curated-dir $DATA --n-processes 32 --cache-dir pdb_cache/
```

| Option | Default | Description |
|--------|---------|-------------|
| `--cache-dir` | `pdb_cache/` | Shared structure cache, reused across runs |
| `--use-local-mirror` | off | Try a site-local `pdb_get` before the network |
| `--max-chain-residues` | 1500 | Skip chains longer than this |

RCSB no longer ships PDB format for new entries — 74% of 9-series entries are mmCIF only — so downloads fall back to mmCIF and convert with nuri. The cache matters: this stage deletes the directory of every target it rejects, so without one each run re-downloads several thousand structures it then discards.

A pocket-defining ligand needs at least 5 heavy atoms and a burial of 20 protein atoms within 8 Å, and must not be a modified residue or a membrane glycerophospholipid. Two ligands are in the same pocket when their closest heavy atoms are within 5 Å; centroid distance is size-contaminated and splits elongated cofactors from their own sites. The representative ligand is the one contacting the most residues, ties broken by size, and it is recorded by residue — `Ligand_Residue` in `pocket_info.csv` — not only by its three-letter code. A homo-oligomer holds one copy of the ligand per subunit and the code alone does not say which one the pocket was chosen from.

The receptor chain is bounded from both sides. A UniProt entry frequently maps to a PDB chain holding only a peptide of it, and that peptide is usually the ligand of some other protein in the entry, so `--min-chain-residues` (50) and `--min-chain-coverage` (0.1, as a fraction of the UniProt sequence) reject it. Both are needed: the absolute bar alone passes a 23-residue piece of a 1,426-residue protein, and coverage alone cuts a genuine single domain of a large multi-domain one.

**This stage deletes rejected targets' directories. Never point it at a finished dataset.**

### Stage 3: `cluster-actives`

Butina clustering per target, so a scaffold series counts once. `--dist-thresh 0.3` is Tanimoto similarity ≥ 0.7.

### Stage 4: `build-pool`

Global compound pool: MW, cLogP, TPSA, HBD, HBA, aromatic rings, 2048-bit Morgan fingerprint at radius 2, and the set of targets each compound is active against.

### Stage 5: `receptor-sim`

```bash
chembl-curator receptor-sim --data-dir $DATA --mode seqid --seqid-threads 32
chembl-curator receptor-sim --data-dir $DATA --mode pocket \
    --pocket-method hungarian --pocket-radius 8.0 --workers 32 \
    --output $DATA/pairwise_pocket_hungarian.tsv
```

| Option | Default | Description |
|--------|---------|-------------|
| `--mode` | both | `seqid`, `pocket`, or `both` |
| `--pocket-method` | tmalign | `hungarian` is what the dataset uses |
| `--pocket-radius` | 10.0 | 8.0 with `hungarian` |

A pocket is every residue with a heavy atom within the radius of a ligand heavy atom, reduced to its Cα. `hungarian` pairs residues order-free by assignment on a cost combining a local distance fingerprint with a residue-class penalty, then refines the pairing and the superposition against each other. TM-align's pairing follows sequence order, so two pockets built from the same residues in a different arrangement cannot match: it produced a usable RMSD for 19% of pairs against hungarian's 100%.

### Stage 6: `select-decoys`

```bash
chembl-curator select-decoys --data-dir $DATA --max-decoys 30 \
    --pocket-rmsd-thresh 2.0 --min-matched-residues 15 \
    --pocket-rmsd-tsv $DATA/pairwise_pocket_hungarian.tsv
```

| Option | Default | Description |
|--------|---------|-------------|
| `--max-decoys` | 30 | Decoys per active |
| `--seqid-thresh` | 0.6 | Sequence identity for receptor exclusion |
| `--pocket-rmsd-thresh` | 2.0 | Pocket RMSD for receptor exclusion |
| `--min-matched-residues` | 15 | A close fit over a handful of residues is not evidence |
| `--tanimoto-thresh` | 0.3 | Maximum similarity to the active being paired |
| `--cross-active-thresh` | 0.5 | Maximum similarity to anything the target is known to bind |
| `--max-selection-count` | derived | How often one compound may serve as a decoy |

A compound measured against this target is never a decoy for it, whatever the outcome — that is what `measured.tsv` is for. Neither is **any** active of a target with a similar receptor: not just that target's cluster representatives, which is what the exclusion used to compare against. The difference is not cosmetic. The decoy pool is exactly the set of representatives, 79,060 of 216,100 distinct actives, so most non-representative actives can never be drawn at all — but 9,479 of them represent a cluster of some *other* target, which puts them in the pool while leaving them invisible to an exclusion keyed on representatives. That gap leaked 13,030 assignments. Pocket similarity does most of the receptor work: 4,540 pairs qualify on pocket against 240 on sequence.

Property windows: ±50 Da MW, ±2 cLogP, ±50 Å² TPSA, ±2 HBD, ±2 HBA, ±1 aromatic ring.

**Two similarity bars, and they are not equal.** 0.3 applies to the active a decoy is paired with. 0.5 applies to the target's whole **reference set**: every active in `actives.tsv`, every weak binder in `weak.tsv`, and every co-crystallized ligand in the target's defining pocket. 317,084 fingerprints over 1,506 targets, 210.5 each.

Each member is there for a reason the others do not cover:

- **All actives, not the representatives.** A decoy for active A was free to be the same molecule as active B, since `measured.tsv` catches that only when the compound happens to have been tested there. Comparing against representatives alone let 94 assignments reach 1.0 similarity to a non-representative active of the very target they were a decoy for.
- **Cocrystal ligands.** They have no ChEMBL id, so no id-based exclusion can see them, yet a solved structure puts the molecule in the pocket. 14 assignments were the same molecule as a cocrystal ligand of their own target. Where several PDB entries have a ligand in that pocket, all of them count; a second ligand elsewhere in the same entry does not, bounded at 10 Å from the pocket center.
- **Weak binders.** Activity was observed, just above the active cut. A weak binder is still a binder.

Measured **inactives** are deliberately absent. They are confirmed non-binders, so resembling one is a point in a decoy's favor; excluding on it would invert the rule. They stay excluded by ChEMBL id through `measured.tsv`.

The bars cannot both be 0.3: the pool is close to saturated — demand runs at 95.8% of what the reuse cap allows — and refilling a 0.3 cut needs twice the spare capacity, so the run would underfill rather than substitute. 0.5 is affordable, and the fingerprint is built without chirality, so a stereoisomer of a known binder scores 1.0 and is caught. Against the previous 0.9-on-representatives rule this removes 26,856 assignments (0.855%), of which 3,033 were above 0.7; underfill moved from 2,083 actives to 2,086.

The shipped build was checked against the rule rather than assumed to follow it. Over all 3,139,682 assignments: none exceed 0.5 against the reference set, none duplicate a cocrystal ligand exactly, and none are a non-representative active of a receptor-similar target. The same check on the previous build found 26,856, 14 and 13,030 respectively.

`--max-selection-count` is derived as `ceil(total_actives × max_decoys / pool_size) + 1` unless given. Pin it only to reproduce a specific build: a value carried over from a run with a different pool underfills silently. The log reports the value in force, the derived value, and the demand/capacity ratio.

### Stage 7: `external-pockets`, `pocket-leakage`

Superposes every ChEMBL pocket against all 38,825 pockets extracted from PDBbind and BioLiP, using the same pocket definition as stage 5.

```bash
# build the cache once, needs the raw structure sets on disk
chembl-curator external-pockets --biolip-dir /path/BioLiP_updated_set \
    --pdbbind-dir /path/v2020-refined --pdbbind-dir /path/v2020-others \
    --output external_pockets.npz --workers 32

# or use the shipped cache and skip straight to the comparison
chembl-curator pocket-leakage --data-dir $DATA --cache external_pockets.npz --workers 32
```

`external_pockets.npz` is in the repository, so `pocket-leakage` runs without PDBbind or BioLiP on disk.

**The result is reported, not filtered.** Cutting the test set on pocket RMSD removes the data-rich targets: a 1.0 Å cut takes 14% of the test targets but 22% of the actives, because a heavily targeted fold is also one those sets hold many structures of. 188 test targets sit within 2 Å of an external pocket and not one of them is the same protein, by construction — the split already guarantees no test target has a homolog at 0.4 identity, so every one of these is a geometric match between unrelated sequences. Stage 8 carries the number into `chembl_targets.tsv` so a benchmark can be scored overall and on a pocket-novel subset.

### Stage 8: `split`

```bash
chembl-curator split --data-dir $DATA --seqid 0.4 --valid-frac 1.0 --threads 32
chembl-curator split --data-dir $DATA --no-external          # ChEMBL-only split
chembl-curator split --data-dir $DATA --external-fasta my.fa # your own reference set
```

A target is kept out of the test set if any of three rules fires. All three are sequence or identifier rules; pocket geometry is never used to decide a split.

1. **Sequence homology**, 978 targets. An external entry aligns at 0.4 sequence identity or higher over at least 80% of that external sequence. Coverage is measured on the external side because what gets crystallized is a domain while a ChEMBL target is a whole UniProt entry; measuring over the query let 120 targets into the test set with their own PDB entry sitting in BioLiP.
2. **Shared structure**, 680 targets. The target was built from a PDB entry those sets hold. Alignment cannot be relied on here: MMseqs2 finds only a 31-residue alignment between IGF2R's 2,491 residues and its 182-residue PDBbind construct.
3. **Proximity to train**, 3 targets. Iterated to a fixed point.

`--valid-frac 1.0` sends every eligible cluster to test: the test set is defined by what is safe to hold out, not by a target ratio.

**External FASTA IDs** are dot-prefixed as `>{source}.{entry_id}`:

```
>pdbbind.1a4k
>biolip.10gs_VWW_A_1
>myscreendb.custom_entry_42
```

---

## Output

```
chembl-q-data/
├── sequences.fasta                # canonical sequences, all passed targets
├── best_structure.tsv             # uniprot -> best ligand-bound chain + resolution
├── passed_targets.txt
├── compound_pool.pkl
├── pairwise_seqid.tsv             # MMseqs2 all-vs-all
├── pairwise_pocket_hungarian.tsv  # 1,155,960 internal pocket pairs
├── external_pocket_best.tsv       # closest PDBbind/BioLiP pocket per target
├── external_pocket_hits.tsv       # every pair under the reported cutoff
├── train.txt / test.txt           # one line per active, with a sampling weight
├── chembl_targets.tsv             # split, counts, the external pocket match,
│                                 #   and the pocket-cofactor columns for all 1,506
├── benchmark/                     # local build output, repackaged as
│   │                              #   chembl-q/{core,full}/ for release
│   ├── targets.tsv                #   425 rows, subset flags, pocket columns
│   ├── screen/{UniProt}.tsv       #   chembl_id, label, smiles, decoy_for
│   └── README.md
│
└── {UniProt}/
    ├── actives.tsv                # chembl_id, pchembl, smiles
    ├── actives_clustered.tsv      # + cluster_size
    ├── inactives.tsv              # chembl_id, evidence, smiles — measured, not generated
    │                              #   evidence: annotated | potency | annotated;potency
    ├── weak.tsv                   # chembl_id, evidence, smiles — binders above 10 µM
    ├── measured.tsv               # every compound tested here, whatever the label;
    │                              #   none of these can be this target's decoy
    ├── decoys.tsv                 # active_chembl_id -> decoy_ids (;-separated)
    ├── pocket_info.csv            # structure, chain, ligand code AND residue, center
    ├── aligned/                   # superposed chain PDBs
    ├── pdb/                       # downloaded structures
    ├── pdbid.list
    └── sequence.fasta
```

`chembl_targets.tsv` gains the two `ext_pocket_*` columns when stage 7 has run, and omits them entirely when it has not — a 0.0 default would read as "identical to an external pocket":

```
uniprot  split  n_actives  n_decoys  ext_pocket_rmsd  ext_pocket_entry     pocket_ligand      pass_pocket_noncofactor  pocket_cofactor_status
Q9Y5N1   test         409     12265            2.534  biolip.4qkx_35V_A_1  1IB;A1L;HSM;ITF    1
Q02127   train        395     11825            0.723  biolip.5xfv_FMN_A_1  FMN                0                        unverifiable
```

The three pocket columns are here as well as in `benchmark/targets.tsv`, and this is the file to filter on when assembling a training set: `benchmark/targets.tsv` covers the 425 test targets only, while 43 of the 60 `displaced` targets and 12 of the 27 `unverifiable` ones are in the **training** split. Add them to an existing release with `python tools/add_pocket_columns.py --data $DATA`, which derives them from `pocket_info.csv` and leaves every other column untouched.

---

## Project structure

```
ChEMBL-Q/
├── chembl_curator/
│   ├── cli.py                  # CLI entry points
│   ├── config.py               # CurationConfig
│   ├── curator.py              # stage 1
│   ├── labeler.py              # active / inactive / contested, no DB access
│   ├── filters.py              # the compound validity rules
│   ├── downloader.py           # RCSB and AlphaFold fetching, with the cache
│   ├── protein_filter.py       # stage 2
│   ├── active_clusterer.py     # stage 3
│   ├── compound_pool.py        # stage 4
│   ├── receptor_similarity.py  # stage 5
│   ├── pocket_align.py         # order-free pocket superposition
│   ├── pocket_flags.py         # the pocket-cofactor columns
│   ├── decoy_selector.py       # stage 6
│   ├── external_pockets.py     # stage 7
│   ├── splitter.py             # stage 8
│   ├── utils.py
│   └── assets/
│       ├── excluded_ligands.txt
│       ├── prosthetic_groups.txt
│       ├── ccd_smiles.tsv.gz
│       ├── target_class.tsv.gz
│       └── external_targets.fasta
├── tools/                      # release packaging, not part of the pipeline
│   ├── build_benchmark.py      # writes benchmark/targets.tsv and screen/
│   ├── add_pocket_columns.py   # backfills the pocket-cofactor columns
│   └── build_ccd_smiles.py, build_target_class.py, make_v7_layer.py
├── tests/                      # pytest, no network needed except the download tests
├── config.json
├── external_pockets.npz        # 38,825 PDBbind/BioLiP pockets, 17 MB
├── run_full.sh
└── docs/index.html
```

```bash
pytest tests/ -q
```

---

## Built on

- [ChEMBL](https://www.ebi.ac.uk/chembl/) — bioactivity data
- [RCSB PDB](https://www.rcsb.org/) and [AlphaFold DB](https://alphafold.ebi.ac.uk/) — structures
- [MMseqs2](https://github.com/soedinglab/MMseqs2) — sequence search and clustering
- [nurikit](https://github.com/seoklab/nurikit) — molecule I/O and TM-align bindings
- [RDKit](https://www.rdkit.org/) — cheminformatics
- PDBbind v2020 and BioLiP — the reference sets held out against

## License

The dataset archives are released under CC BY-SA 4.0, inherited from ChEMBL,
whose share-alike condition carries into anything derived from it. The pipeline
code in this repository is provided as-is for research purposes.
