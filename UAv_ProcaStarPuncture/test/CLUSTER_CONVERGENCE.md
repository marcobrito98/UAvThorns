# Cluster convergence workflow

Build the Cactus executable on the cluster with the modified UAvThorns
TwoPunctures and UAv_ProcaStarPuncture. Copy the `0.82.dat` table to a path
visible to the compute nodes. Use a shared filesystem for the thorn, executable,
table and output directory. Python 3 and a C compiler are needed to prepare;
Matplotlib is needed only for analysis. Load the cluster's compiler, MPI,
Python and Cactus dependencies using its documented module/environment setup.

On your cluster, the defaults use `/projects/F202407872CPCAA2/marcobrito/ET_ID`
as the parent of `Cactus` and `par_files`. From the thorn directory, prepare
once on a suitable login or interactive node:

```bash
cd /projects/F202407872CPCAA2/marcobrito/ET_ID/Cactus/repos/UAvThorns/UAv_ProcaStarPuncture
python3 test/cluster_convergence.py prepare
```

Record the printed `proca_test_...` directory. The defaults use spacings
0.25, 0.125, 0.0625 and spectral grid 48,48,32 for all three cases.
No additional spectral comparison is run unless `--spectral-high` specifies
a distinct grid, for example `--spectral-high 64 64 48`. Use `prepare --help` to change them. The
standalone table checks assume the supplied omega=0.82 star. All cases write
3D ASCII data: estimate disk and memory requirements before submitting.

Check `SCRIPT` and the existing cluster-specific SBATCH settings in
`test/boost_convergence.slurm`. Load your normal environment before submitting.
Pass the exact printed prepared directory to the three-job array:

```bash
sbatch --array=0-2 test/boost_convergence.slurm /absolute/path/to/proca_test_...
```

If you explicitly request an additional `--spectral-high` run, use
`--array=0-3` instead. Each case writes its
own parameter file, output directory and log. Failed cases do not overwrite
existing output; inspect the case log and prepare a fresh directory to retry.
The Slurm argument may be omitted only if the default `UAvThorns/proca-tests`
directory contains exactly one prepared run; otherwise select the printed
`proca_test_...` directory explicitly. Path flags can override every default.
For a different scheduler, submit one job per case, and inside each allocation
use your scheduler's launcher, e.g.:

```bash
python3 test/cluster_convergence.py run /absolute/path/to/proca_test_directory grid_0 --launcher 'mpirun -np 16' --threads 1
```

After **all** cases complete, run on a node with Matplotlib:

```bash
python3 test/cluster_convergence.py analyze /absolute/path/to/proca_test_directory
```

The directory will contain `results.json`, `constraint_convergence.png/pdf`
and `hamiltonian_profiles.png/pdf`. The profile plot uses the notebook's
fourth-order rescaling and default unmasked puncture line. The RMS uses the
notebook's box and puncture mask. MPI ghost output is disabled in newly
prepared cases; the norm script rejects duplicate points in the mask. Inspect
the logs and spatial data, and repeat with
matched physical domains and sufficient spectral resolution. These are
single-grid initial-data checks, not AMR or long-term orbital convergence.
