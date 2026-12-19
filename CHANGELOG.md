# Changes

## 2.0 (2026)

A review of the whole code of MonteGrappa 1.3: bug fixes (several of them
change the results), new moves and features, exact restart, tests and a
faster engine.

### Results

- Random numbers come from `xoshiro256**` instead of the C library rand(): trajectories are the same on every platform, but differ from those of previous versions for the same seed. Each MPI replica uses its own independent stream (previously all replicas used the same numbers).
- Several moves did not satisfy detailed balance or did not update the energy correctly (movebias, lpivot, flip/mflip with d_cloose, backrub with several chains, cluster moves, H fields with several chains). Simulations using them should be repeated.
- A missing Temp keyword is now an error (it silently ran at T=0).
- The multiple-histogram equations (simulated tempering and mhistogram) used the number of samples of one temperature for all of them: the free energies were wrong whenever the temperatures had different numbers of samples. With keepall, the number of temperatures was overwritten by the number of stored histograms.
- disentangle did not work: the energy of an overlap was not kept in the contacts, so a move removing some overlaps but not all was always rejected and the energy kept the overlaps after they were removed. An overlap now costs 1E4 (EOVERLAP), kept like any pair energy.
- grappino counted as native the contacts at exactly imin along the chain, which montegrappa excludes (they never interacted).
- With OpenMP, recording a frame for the optimization of the potential from several chains lost contacts (the threads added to the same arrays); it is now done by one thread, with the same result as the serial version.
- Pivot moves in a periodic box could skip pairs whose minimum image changed with the rotation (chains longer than about half the box).
- H fields: a residue without sidechain atoms (the N of a full-atom backbone, a glycine without CB, every residue of a CA model) took the field of atom type 0 for each of its contacts; it now has none, as the field is that of the type of the first sidechain atom. Runs with H fields differ from before.
- Cluster moves in a periodic box: when a cluster spans more than half the box, its rotation changes the periodic images of its pairs; the change of the pairs between its chains was counted twice and that of the H fields was not counted, so the energy drifted from the true one (found with `echeck`). Each pair of chains is now counted once and the H fields are included.
- Neighbour lists (`shell`, `r2shell`, `nshell`) gave wrong energies: the lists were not updated after mpivot, movecom, moverot, the cluster moves, avbmc and cbmc, and a multiple flip moved the atoms beyond their skin, so pairs coming into range were missed. The keywords are now accepted and ignored with a warning: the cell list (`cells`) does the same job exactly. Simulations that used `shell` should be repeated.
- Simulated tempering, multiple-histogram equations: the free energy of the last temperature added was computed leaving out its samples at the energies that the other temperatures had not visited, and was wrong by the logarithm of their fraction (0.05 with 5% of them); density of states and weights followed. Same fix in `mhistogram`.
- Simulated tempering: at the first and last temperature the only possible jump was proposed with probability 1 instead of 1/2, without correcting the acceptance: the two ends were visited half as much as their weights say (the sampling at each temperature was canonical, but the adaptive method saw them as badly sampled). The jump out of the ladder is now proposed and rejected.
- Constraints of the moves (the windows of `a_cloose`, `d_cloose`, `r_cloose`, and the fixed ones on the closure of `movebias` and on the angles of `backrub`) are required before the move as well as after it: a move could enter a window that another move, with a wider one or none, had left, but never leave it, against detailed balance. Runs combining these moves with flips or loose pivots differ from before.
- grappino `use_nativedist`: the radius of a well is slightly larger than the native distance times `k_native_r` (with the default 1, rounding left most native pairs out of their own well: 30 of 76 contacts of 1YPC had their energy). `atomtypes go_aa`: the first amino acid that is not a glycine has type 1, as the H fields number them (it had type 2 when the chain started with a glycine).
- grappino, reading the pdb: TER starts a new chain also without a new chain letter (two chains with the same or no letter were one); of the alternate locations of an atom the first one is kept, whatever its letter (atoms with only B were lost); residues with insertion codes and chains of fewer than 3 backbone atoms with sidechains are errors (they gave overlapping atoms and a write past an array).
- mhistogram: the temperatures were given to the wrong histograms unless the files were listed by increasing or decreasing temperature; the highest energy bin of a file could be lost; the equations were singular when a temperature was left out (`deltat`, `ignoreb`); empty or constant energy files, too many temperatures and energies in the last allowed bin are errors instead of memory errors.
- grappino `sidescratch`: the sidechain atoms missing in the pdb are built from the library and reported (the program stopped at the first: it happens with 1YPC of tutorial 1), and the atoms of the pdb bonded to the other backbone atoms are kept (the carbonyl O was lost). With `rotamers`, residue numbers can be negative.
- grappino `hydrogens`: also the hydrogens named as `1HB` or marked by the element column are recognised, and `NSIDEMAX` is 25 (with 15, any TYR, ARG, LYS, PHE or TRP with hydrogens stopped the program); with `rotamers` it is an error, since the library has no hydrogens.
- grappino, native contacts with `imin` below 2: the pairs of atoms of the same residue and of consecutive backbone atoms are not counted, as montegrappa never evaluates them (they filled the potential with wells that had no effect).
- grappino warns when atoms of the structure are within the hard core that the simulation will use (e.g. library rotamers that do not fit, without `pdb_rot`: montegrappa cannot start from it), when residues are missing in a chain and when HETATM atoms other than water are skipped. An H fields file with more residues than atom types is an error (it wrote past an array).
- mhistogram: a file whose name begins with a digit, listed after a line without the column of the counts, was read as that column; without `tmin` the first line of the output was at T=0, all nan (the output starts at the first positive temperature); `threshold` is compared with the normalized histogram, as documented (it was compared with the counts) and must be in [0,1); `test` works with any `ebin`; temperatures and columns of the files are checked.

### Speed

- Optimization of the potential: a step changes one element of the matrix, so only the frames that contain that pair of types change their weight; the sums of the reweighting are updated with them (and computed again from scratch every 1000 steps). The cost of a step is proportional to the frames of the pair instead of all the frames: for 1PGB a few percent of them.
- Pivot moves do not recompute the pairs of residues that they rotate rigidly together (about a third of the pairs for 1PGB, 15% faster). A residue is taken as rigid only if its sidechain atoms, and the atoms its hydrogen bonds refer to, are checked to have followed the rigid motion; the trajectories are the same as before (up to rounding).
- The energy of a pair of residues reads the parameters of each pair of atoms once and shifts the atoms of a residue to the periodic image once, with the same arithmetic: in all 1PGB is 30% faster than before these changes, with the same trajectory.
- Pairs of residues are skipped when the spheres containing their atoms (centred in their mean position) are farther than the interaction range: most of the pairs that passed the old test, on the backbone atoms plus the extents of the sidechains, had no atom in range. 1PGB: 20% faster again, same trajectory.
- After a move only the contact lists that it changed are copied between the trial and the backup copy of the system (they are recorded as they change), and the parameters of the pairs of types are kept in one array: another 6%.
- Each entry of a contact list knows the position of the reverse entry in the list of its partner, so a residue is removed from the lists of its neighbours without searching them, and the sidechains are rebuilt from offsets computed once for each rotamer instead of their sines and cosines: another 4-5%, same trajectory.
- The cell list keeps a compact copy of all the atoms of each residue (positions and types), updated with its sphere; with it the energy of a pair of residues computes the distances of an atom from all the atoms of the other residue together, and skips the parameters of the pairs of atoms farther than any interaction. Same trajectory, 1PGB 7% faster (the potentials with hydrogen bonds keep the previous function). In all, the Monte Carlo of 1PGB is 2 times faster than at the start of these changes.
- Cell list (systems of many chains): a residue is in the cell of the centre of the sphere containing its atoms instead of its backbone atom, so the cells only need to span the radius of those spheres (about half the extent of the sidechains) and contain fewer candidates; the candidates are put in order through a bitmap instead of an insertion sort. Same trajectory, 16 all-atom TTR(105-115) chains in a periodic box 2.2 times faster.
- The move of a sidechain uses the cell list as the other moves (it scanned all the residues); the replicas of parallel tempering no longer send each other the rotamers at every exchange (they are the same); the OpenMP loop of the pivot move, over a few atoms, is removed. Same trajectories.
- Translations and rotations of chains and of clusters (`movecom`, `moverot`, `comcluster`, `rotcluster`) do not recompute the pairs of residues of the chains that move rigidly together, which cannot change: they keep energy and contacts, as the rigid part of a pivot (in a periodic box, a rotation does so only if the chains fit in half a side, so that no pair changes image). 40 chains of 10 residues in a periodic box, with all the moves: 3.4 times faster.
- Cell list, search of the residues near a moved one: one visit of the 27 cells instead of two; the buckets holding only residues that moved rigidly with it are skipped without reading them, and those residues are taken out of the candidates as bits; the answer of a cell is kept until a residue changes cell, so that the residues of a moved segment in the same cell share it. A chain of 1100 residues with flips and pivots: 2.5 times faster. Small systems, which do not use the cell list, are as fast as before (within 3%). Trajectories are identical to those of the previous code in all these cases.
- OpenMP (`make OPENMP=1`): the threads are used only where they pay, the total energy recomputed without the cell list (`echeck`, `cells 0`), now also for a single chain (rows of backbone atoms instead of chains) and only from 256 backbone atoms; with 6 threads it is 4.8 times faster for a chain of 1100 residues and for 40 chains. The directives on the copy of a chain, on the reset of the contacts and on angles and dihedrals only cost time (the test suite took four times longer with 6 threads) and are removed. The moves are not parallel: a normal run takes the same time and gives the same trajectory with any number of threads. The sum of the total energy does not depend on the number of threads. The OpenMP build has its own objects (`obj/<version>_OMP`): it shared those of the serial build, and the two mixed without `make clean`.

### Restart

- A checkpoint is written by default every 10 minutes (keyword tcheckpoint, in seconds); "ncheckpoint N" writes it every N steps instead. With MPI the default is every 100000 steps.
- The checkpoint (checkpoint.dat, or `checkpoint_proc<rank>.dat` with MPI) contains the full state of the simulation. Restart with

  ```
  $ montegrappa checkpoint potential.pot parameters.par
  ```

  in the same directory: the run continues exactly as if it had not been interrupted. The checkpoint holds the length of the trajectory, energy, observables and exchange files, which are cut back to it, so nothing written after the checkpoint is repeated; the log is continued. Each run writes a checkpoint when it starts, so with nrun>1 a restart never goes back to the previous run. The original polymer file must still be there.
- The checkpoint also holds the energy as the moves updated it, the matrix of the potential changed by the optimization in the previous runs and the whole state of simulated tempering; the frames recorded for the optimization are appended at each checkpoint to `checkpoint_op.dat` (`checkpoint_op_proc<rank>.dat` with MPI). The temperature, harvest and chi2.dat files are cut back as the others. A restart is exact also in a later run of an optimization, with simulated tempering and with `op_allreplicas`.
- A restart from a checkpoint written at the last step of a run did one step more.
- With MPI, a restart from checkpoints that are not all of the same run and step (a job killed while the ranks were writing them) stops with an error: the replicas used to exchange at different steps and then hang.
- Simulated tempering: when it ends the simulation (`st_tstop`, `st_ntmax` reached, `nconf` structures harvested) the run is closed as usual (last conformation, summary, files) and the following runs and the optimization are skipped; it called exit() in the middle of a step.
- A restart stops with an error if an output file is shorter than it was at the checkpoint (it was filled with zeros).
- kill -USR1 (soft exit) writes a checkpoint at the end of the current step and stops the program.

### Periodic box

- In the [ global ] chapter of the potential file,

  ```
  boxtype p
  boxsize L
  ```

  puts the system in a periodic cubic box of side L (A), with minimum image interactions (boxtype c and s are boxes with walls, as before). L must exceed twice the range of interaction of two residues. Coordinates are not wrapped into the box.
- Any number of chains (the limit was 25).

### New keywords of the parameter file

- `echeck`: after every move, compare the energy with a full recalculation and report differences (slow, to test moves)
- `cells N`: cell list for the energy: 1 always, 0 never, -1 automatic (default; used for large systems when it is faster)
- `tcheckpoint N`: seconds between checkpoints (default 600)
- `tmginfo N`: seconds between updates of the file mginfo (default 60, 0 = not written), the progress of the simulation as the mdinfo file of Amber: run, step, energy, acceptance and speed, or step and chi2 of the optimization of the potential; time elapsed and left in the run and in the whole simulation, and expected end (from the duration of the runs already completed; before the first one ends, Monte Carlo only). With MPI it is written by rank 0
- `nprintobs N`: every N steps, write observables of aggregation to obs.dat (`obs_run<run>_proc<rank>.dat` as for energies): number of clusters of chains, largest and mean cluster size, pairs of chains in contact, parallel and antiparallel pairs (cosine of the end-to-end vectors above 0.8), pairs in register and mean register, nematic order parameter
- `op_tchi2 T`: fictitious temperature of the Metropolis search of the potential optimization, on the reduced chi2 (default 0: only steps that lower chi2 are accepted, as before); the best matrix found is returned
- `op_neff F`: smallest effective fraction of frames, (sum w)^2/sum w^2 divided by the number of frames, allowed in the reweighting of the potential optimization, relative to its value with the original matrix (0 <= F < 1, default 0 = no limit): steps that make the sample less representative are rejected
- `op_allreplicas`: with parallel tempering, every replica records frames (not only rank 0) and rank 0 reweights all of them to op_T with MBAR (Shirts and Chodera, J. Chem. Phys. 129, 124105 (2008)): the weight of a frame is exp(-Enew/op_T) / sum_k N_k exp(f_k - Eold/T_k), with the free energies f_k of the temperatures solved self-consistently (printed in the log). The hot replicas bring states that the replica at op_T does not visit, e.g. the unfolded ones when it stays native. The contacts of the frames are now stored sparse (about 1200 pairs of types per frame for 1PGB instead of all those met): 12 bytes per pair and frame, held on rank 0 for all the replicas, twice while they are reordered by pair of types for the reweighting. For 1PGB, 8 replicas and 50000 frames each: about 9 GB on rank 0, 13 GB in all, and 36 ms per step of op_itermax
- restraints with a negative sigma in the op_file are not fitted: their reduced chi2 (with |sigma|) is a validation, written as third column of chi2.dat and reweighted at the end of each optimization
- `record_native` now works (it was read and ignored): the starting structure is the first frame of the reweighting; with always_restart it is the native one at every iteration
- grappino `use_nativedist`: the native distance of a pair of types is the largest one below r_native (it was the last one found)
- flag keywords accept an explicit 0 (e.g. "shell 0")
- `avbmc N`: aggregation-volume-bias move (Chen and Siepmann, J. Phys. Chem. B 105, 11275 (2001)), frequency as the other moves: a chain is moved, with a random orientation, into the bonded region of another chain (centre of mass within avb_rin of its centre of mass) or out of it, with the acceptance that keeps detailed balance. It helps chains in a dilute box find each other. Periodic box only, of side larger than 2*avb_rin.
  - `avb_rin R`: radius (A) of the bonded region (required)
  - `avb_pin P`: probability of a move into the bonded region (default 0.5)
- `cbmc N`: configurational-bias regrowth of the ends of the chains (Siepmann and Frenkel, Mol. Phys. 75, 59 (1992)), frequency as the other moves: the last n backbone atoms of one end (n random up to nmax_cbmc) are grown again one at a time, with their bond lengths and angles; the dihedral of each one is chosen among ntrial_cbmc random trials with the Boltzmann weight of its backbone pairs and dihedral potential, and the move is accepted with the ratio of the Rosenbluth weights of the new and old conformations, corrected for the rest of the energy. Dihedrals that cannot rotate (move 0) are kept. It rearranges the ends also in compact states, where pivot moves are rejected by overlaps.
  - `nmax_cbmc N`: largest number of backbone atoms regrown (default 6)
  - `ntrial_cbmc N`: trials for each dihedral (default 8)
- `dw_flip` and `dw_mflip` are the width of the interval of the angle, as `dw_pivot`, `dw_mpivot` and `dw_lpivot`: the rotation is up to +-dw/2 (it was up to +-dw for these two, so the same input now gives half the amplitude; the defaults stay 30)
- `dtheta` (amplitude of moverot and rotcluster) is in radians, default 1: the manual said degrees
- `trjformat F`: format of the trajectory: pdb (default) or dcd. The dcd file `<traj>.dcd` is binary, single precision, with the unit cell in a periodic box (read by VMD, MDAnalysis, mdtraj); the names of its atoms are in `<traj>_top.pdb`, the initial structure in the same order. `dcd2pdb traj_top.pdb traj.dcd [first [last [stride]]]` converts it to pdb. A restart continues the dcd file as it does the pdb one.
- movebias without nmul_local is an error (it did nothing)
- Moves that change the backbone rebuild all the sidechains built from what they moved: a flip near the end of a chain did not rebuild its last oxygen, whose rotamer refers to the nitrogen two atoms before, and a later move rebuilt it as a hidden, irreversible change. echeck now also checks that every sidechain matches its rotamer. Runs with sidechains differ from before.
- grappino `model CASC` and `model BackSC`: reduced models with one bead (`SC`) for each sidechain, at the centroid of its heavy atoms, on a backbone of CA or of N, CA, C. The bead is bound to the CA of its residue whatever their distance (up to 4-5 A for the long sidechains, beyond `r_bonded`). With the CB of `CACB` and `BackCB`, two long sidechains in contact can have their beads 10 A apart; with the centroids all the contacts of a protein are within about 7 A. A `model` that grappino does not know is now an error (it silently kept all the atoms).

Checkpoints of earlier versions cannot be read.

### Input

- A line of the backbone, sidechains or rotamers of the polymer file that cannot be read (e.g. an atom type longer than 4 characters) is an error, and so is a chain whose backbone atoms are not numbered from 0 without gaps: such lines were skipped, leaving an atom in the origin or a crash.
- An unknown chapter of the potential file (e.g. `[ pair ]`) is an error: its lines were read as those of the previous chapter.
- Keywords of the parameter file are whole words (`nstep_exchange` was read as `nstep`); an unknown keyword gives a warning; a move with frequency 0 is an error (it was done once).
- Integer keywords of the parameter file refuse values that are not integers (`nstep 1e6` was read as 1) and, for `nstep`, negative ones; keywords can be indented (they were ignored).
- `[ dihedral_weight ]` without `g_dihbin` and `e_dih` in `[ global ]` is an error (it read outside the table).
- A line with `[` and no `]` longer than 100 characters overflowed a buffer.
- The potentials written by the program (`newpot_N.pot`) keep the pairs with energy below 1E-4; with `homopolymeric` they also keep those with zero energy, which would be read back with the homopolymeric one.
- `iT_bias` (ranks from it on do not use `movebias`) no longer depends on `shell` and has no effect unless it is given: with shells and MPI, `movebias` was switched off on every rank.
- Simulated tempering: `st_restart` only writes `RESTART_ST` (it also tried to read it when the simulation started, so the first run failed, and wrote past an array); `st_ntmax` cannot exceed 150 and adding temperatures near it no longer writes past the arrays; more than 10001 energy bins are an error (they overflowed the stack); `st_gmethod` is read (it was always 0); a temperature that cannot be added is no longer replaced by a copy of the lowest one; with `nrun` > 1 the later runs continue the temperature and harvest files instead of overwriting them.

### Output

- The coordinates in the pdb trajectories are in columns 31-54, as in the pdb format (they were one column to the left).
- The empty files `op_log*` are no longer written (the log of the optimization is written only when compiled with `OP_DEBUG`).
- The tags of the MPI messages that distribute the system at the start no longer grow with the number of ranks and residues (they could exceed the 32767 guaranteed by MPI).
- With MPI, each replica writes its exchanges to `exchange_proc<rank>.dat` (`exchange_run<run>_proc<rank>.dat` with more than one run, as the energy files, and a restart appends to it) and the acceptance of exchanges is printed at the end.
