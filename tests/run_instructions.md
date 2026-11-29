# CotB2 multistate docking — EnzyDock input set

Complete input set for the EnzyDock run reported in the manuscript: the full
cyclooctat-9-en-7-ol cascade of CotB2, docked as ten states (substrate plus
nine carbocation intermediates) with MCS fingerprint restraints propagated
from an experimental template.

The states are docked in **reverse** order here, I8 first and the substrate
last. This was our choice and not a requirement: the cascade can equally be
docked forward, from substrate to product, and we verified that the two
directions give the same contact maps.

A complete run takes roughly 4 h on a single CPU core.


## 1. Requirements

**CHARMM.** EnzyDock is a set of CHARMM input scripts, so a CHARMM licence is
required. The academic version is free of charge to academic, government and
non-profit users after registration: https://academiccharmm.org

**EnzyDock.** https://github.com/majordt/EnzyDock

**Python**, with an interpreter that has the packages installed mentioned in the README.md file:

Easiest with conda or miniconda. The interpreter is **not** auto-detected: its
path must be set in `scripts/python_wrapper.sh` of the EnzyDock tree
(`PYTHON4ENZYDOCK=...`).

The CotB2 docking reported in the manuscript was run with CHARMM c48a1 and
EnzyDock commit `ecc55d8`.


## 2. Quick start

1. **Get EnzyDock and create a project directory.** The project name must equal
   the directory name.

       git clone https://github.com/majordt/EnzyDock.git
       mkdir cotb2 && cd cotb2
       cp -r /path/to/EnzyDock/* .

2. **Copy the files from this set into the project**, keeping the directory
   structure below:

       pdb/*.pdb              ->  pdb/
       local_top/*            ->  local_top/
       stream/userparam.str   ->  stream/
       stream/patching/*      ->  stream/patching/
       stream/consdef/*       ->  stream/consdef/

3. **Point EnzyDock at the Python environment**: set `PYTHON4ENZYDOCK` in
   `scripts/python_wrapper.sh`.

4. **Set the project name and paths** in `stream/param.str`:
   `proj` to the project directory name, `DIR0` to its full path, and the
   scratch directories (`scr1DIR`, `scr2DIR`) to locations that exist on your
   machine.

5. **Run.** EnzyDock is driven by `dock/enzydock_main.inp`, executed from the
   `dock` directory (the stream paths in `param.str` are relative to it):

       cd dock
       charmm < enzydock_main.inp > ../results/cotb2.out

   On a cluster, submit this through the queue system; nothing else is needed.

6. **Results** appear in `results/`. The docked poses are written as
   `all_mm_min_clust<cluster>_<ligand>_*.pdb`, together with the interaction
   energies (INTERE0) used for ranking.


## 3. Contents

### `pdb/`

| file | contents |
|---|---|
| `6ggi_1.pdb`   | enzyme, from PDB 6GGI |
| `6ggi_mg.pdb`  | the three Mg(2+) ions |
| `6ggi_pop.pdb` | the diphosphate (DP) |
| `6ggi_wat.pdb` | crystallographic waters and the catalytic water (TIP3 66) |
| `ligand_0.pdb` | experimental template, from the 5GUE crystal structure, protomer A. Not redocked |
| `ligand_1.pdb` ... `ligand_10.pdb` | the states to dock |
| `0README` | placeholder; the directory is also written to during the run |

Ligand numbering (reverse order along the reaction coordinate):

| file | state |
|---|---|
| `ligand_1`  | I8 |
| `ligand_2`  | I7 |
| `ligand_3`  | I6 |
| `ligand_4`  | I5 |
| `ligand_5`  | I4 |
| `ligand_6`  | I3 |
| `ligand_7`  | I2' |
| `ligand_8`  | I2 |
| `ligand_9`  | I1 |
| `ligand_10` | GGDP substrate (patched to the DP) |

### `local_top/`

| file | contents |
|---|---|
| `ligand_1.str` ... `ligand_10.str` | CGenFF topology and parameters for each ligand |
| `ligand_10_pop_patch.str` | patch (`PRES ECPP`) linking C1 of the geranylgeranyl cation to the diphosphate at the O2-alpha position (atom `O2B` in the topology and PDB files). CotB2 is a bacterial enzyme, and the isoprenoid tail anchors on O2-alpha in microbial terpene synthases |
| `6ggi_pop.rtf`, `6ggi_pop.prm` | diphosphate parameters |
| `toppar_water_ions.str` | water and ion parameters; also defines the custom atom type **CCAT** used for the carbocationic centre |
| `top_all36_prot.rtf`, `par_all36_prot.prm` | CHARMM36 protein force field |
| `top_all36_cgenff.rtf`, `par_all36_cgenff.prm` | CGenFF |
| `grid_probes.rtf`, `grid_probes.prm` | probes for grid generation |

### `stream/`

| file | contents |
|---|---|
| `userparam.str` | all user-set parameters for this run, including the grid centre |
| `patching/cofact1_patch_10.str` | applies the ligand-cofactor patch to ligand 10 |
| `patching/userparam.str` | parameter file for the patching step |
| `consdef/exclude_atoms.csv` | atoms excluded from the MCS restraints (see below) |


## 4. Key settings in `stream/userparam.str`

These are the values that define this run; change them when applying the
workflow to another enzyme.

    set proteinname 6ggi            ! must match the pdb file names
    set numligands  10              ! number of states docked
    calc lastinter  @numligands     ! index of the last ligand in the docking order
    set numcofactor 2               ! pop (diphosphate) and mg
    set patch_lig_cofact true       ! patch between ligand and cofactor

    set fp_docking  true            ! MCS fingerprint restraints
    set fpmode      seq             ! each ligand restrained to the previous one
    set fromexp     true            ! first ligand aligned to ligand_0 (experimental template)
    set fpseed      1
    set harmforce   5.00            ! restraint force constant (kcal/mol/A^2, mass-weighted)

    set bsitex = 0.1413605          ! grid centre
    set bsitey = -1.58502071
    set bsitez = -1.14374115
    set gridsize  = 25.0
    set deltagrid = 0.25

    set maxit  1                    ! docking iterations
    set maxmit 10                   ! micro-iterations; total cycles = maxit * maxmit
    set mkconfs true                ! generate ligand conformers before docking
    set maxconf 300

    set cluster true
    set clusterwidth 2.0

    set qmmm  false                 ! no QM/MM; the qmcharge* entries are unused
    set isolv false                 ! no implicit solvation (explicit waters present)
    set gbsw  false
    set pbeq  false


## 5. Notes

**MCS restraints and E/Z geometry.** At high force constants the harmonic MCS
restraints can invert an E/Z double bond when it is matched onto a differently
configured bond in the template. Atoms listed in
`stream/consdef/exclude_atoms.csv` are left out of the restraint set to prevent
this. The format is one line per ligand:

    lig_10, C18, C19, C20, C2, C3, C4, C1, C5
    lig_6, C1, C2, C3, C4

**Cluster selection.** With these restraints the docking converges to a single
cluster per intermediate. Where more than one cluster is obtained, the cluster
closest to the template is the one used in the analysis.


## 6. Citation

Das, S.; Shimshi, M.; Raz, K.; Nitoker, N.; Mhashal, A.; Ansbacher, T.;
Major, D. T. EnzyDock: Protein-Ligand Docking of Multiple Reactive States along
a Reaction Coordinate in Enzymes. *J. Chem. Theory Comput.* **2019**, *15*,
5116-5134. https://doi.org/10.1021/acs.jctc.9b00587

Work using the MCS-guided template docking applied here should also cite:

Schwartz, R.; Hadar-Volk, A.; Nam, K.; Major, D. T. Template-Based Docking
Using Automated Maximum Common Substructure Identification with EnzyDock:
Mechanistic and Inhibitor Docking. *J. Chem. Inf. Model.* **2025**, *65*,
5596-5611. https://doi.org/10.1021/acs.jcim.5c00201

