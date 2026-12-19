# MonteGrappa tests

    make check          # fast tests (about 20 s)
    make check-asan     # the same with AddressSanitizer/UBSan (about 4 min)
    make check-stat     # detailed balance test (a few minutes)

or directly `tests/run_tests.sh [--asan] [--keep] [group ...]`. The exit
status is the number of failed tests; failed runs are kept in a temporary
directory, whose path is printed.

## Groups

| group | what it checks |
|---|---|
| `errors` | wrong input (no `Temp`, wrong `nchains`, unknown `op_minim`, `op_allreplicas` without MPI, too long file name, missing checkpoint, periodic box too small, unreadable or missing lines of the polymer file, unknown chapter of the potential, non-integer `nstep`, tabled dihedrals without their bin, a move with frequency 0) stops with a message; the keyword `shell` is ignored and the energy stays exact; an unknown keyword is reported and is not read as a shorter one |
| `regression` | fixed-seed runs (CA Go model, full atom with rotamers, three chains with cluster moves, two chains with H fields and all moves, hydrogen bonds with splice, potential optimisation) against `tests/reference`, with a small numerical tolerance; a model without sidechain atoms has no H-field energy |
| `echeck` | every move type on five systems with the keyword `echeck`, with the automatic and the forced cell list: the incremental energy, the backup copy `oldp`, the cell list and the sidechains (each where its rotamer puts it) must agree with a full recalculation after every move; also for the moves of 40 chains and of a cluster wider than half a periodic box, with H fields |
| `restart` | a run restarted from its checkpoint gives the same energy file, observables, trajectory and final structure, bit by bit (also a dcd trajectory, whose last frame was cut by the interruption); an optimization of the potential restarted in its second run gives the same files, potentials and chi2 |
| `cells` | cell list on and off give identical trajectories |
| `tools` | `grappino` builds the models with a bead at the centroid of each sidechain (`BackSC`, `CASC`) and refuses an unknown model, reproduces the CA model of tutorial 1, puts every native pair in its well with `use_nativedist`, splits chains at TER, builds the shared-type (`go_homo`) Go model of the TTR(105-115) protofilament, handles glycines with the three rotamer modes, splice, CACB models of many chains and multi-model pdbs, backbone hydrogen bonds with reduced types, pairs and dihedral tables from files; builds sidechains from scratch for a pdb with missing atoms keeping the carbonyl O, reports overlaps, missing residues and HETATM, keeps hydrogens, counts with `imin 0` the native pairs that the simulation evaluates, accepts negative residue numbers; `mhistogram` gives the same results whatever the order of its input files, reads file names beginning with a digit, starts the output at a positive temperature, applies the threshold to probabilities and reproduces the exact averages of its built-in test; `mgp2pdb` converts a two-chain system; a dcd trajectory converted by `dcd2pdb` equals the pdb trajectory of the same run |
| `mpi` | `montegrappa_mpi` on one rank: run and exact restart |
| `stempering` | with `bin/montegrappa_st` (built by `make check` where `gsl-config` is found): exact restart of adaptive simulated tempering (tutorial 5), and of simulated tempering with the optimization of the potential in its second run (tutorial 6), whose frames are in the checkpoint; temperatures of equal weight are visited equally; `st_tstop` closes the run; `st_restart` writes the ladder |
| `mpi_multi` | parallel tempering on 4 ranks (only where `mpirun` works, e.g. the Linux CI): run, accepted exchanges, exact restart (also of an optimization with `op_allreplicas` in its second run), and the lowest-temperature replica samples the same mean energy as plain runs at that temperature; checkpoints of different steps are refused; `op_allreplicas`: rank 0 gathers the frames of all ranks (energies rebuilt from the sparse contacts equal the recorded ones) and MBAR at the temperature of rank 0 reproduces the averages of its own frames |
| `observables` | `obs.dat` of three 4-chain sheets of known structure: parallel in register, antiparallel in register, parallel shifted by two residues |
| `avbmc` | the aggregation-volume-bias move: refused without a periodic box or `avb_rin`; `echeck` on three periodic systems with and without the cell list; for non-interacting chains the fraction of pairs in the bonded region equals V_in/V |
| `stat` | on a 30-residue Go fragment at T=0.6, the BGS local move gives the same mean energy as pivot moves within 3 sigma; three interacting chains in a periodic box give the same mean energy with and without `avbmc`; the Go fragment at T=1.2 and polyalanine give the same mean energy with and without `cbmc` |

## References

`tests/reference` holds the outputs of the regression runs. When a change
alters trajectories on purpose (a new move, a fix of the physics), check the
change and regenerate them:

    tests/run_tests.sh --update-reference regression

The comparison tolerates differences in the last digits, since the C math
library differs between platforms; a different trajectory still fails.

## Input data (`tests/data`)

| file | system |
|---|---|
| `ca.pol`, `ca.pot` | 1YPC, CA Go model (tutorial 1) |
| `polyala.pol`, `polyala.pot`, `polyala.op` | 15-residue polyalanine, full atom with rotamers (tutorial 4) |
| `polyala_ang.pot` | the same with harmonic bond angles |
| `polyala_hb.pot` | the same with hydrogen bonds (O acceptors, CB donors) and splice |
| `three.pol`, `homo.pot` | three homopolymer chains |
| `two.pol`, `two_hf.pot` | two polyalanine chains with angles and H fields |
| `fragment.pol`, `fragment.pot` | first 30 residues of 1YPC, CA Go model |
| `random_polymer.pol`, `random_polymer.pot` | 21-bead random heteropolymer (tutorial 5, simulated tempering) |
| `dna.pol`, `dna.pot`, `dna.op` | 20-bead polymer and one restraint (tutorial 6, simulated tempering with optimization) |
| `fragment.op` | five CA-CA distances of the fragment (restraints of the MBAR test) |
| `chain1100.pol`, `chain1100.pot` | 1100-residue homopolymer (cell list) |
| `many.pol` (with `homo.pot`) | 40 homopolymer chains |
| `homo_pbc.pot`, `homo_pbc70.pot`, `two_hf_pbc.pot` | the same potentials in a periodic box of side 40 or 70 A |
| `free_pbc.pot` | no interactions, periodic box of side 30 A (exact distribution test of `avbmc`) |
| `ttr_protofilament.pdb` | TTR(105-115) protofilament, PDB 2M5N model 1 (16 chains) |
| `pairs_small.dat` | a few wells between the reduced types of `lib/atomtypes.reduced.lib` (grappino `pairsfile`) |
| `dihedrals_small.dat` | tables of phi and psi in bins of 30 degrees (grappino `dihfile`) |
| `obs_*.pol`, `obs.pot` | sheets of 4 chains of 20 beads, all pairs attractive |
