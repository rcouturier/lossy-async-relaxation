# Lossy compression of communications in parallel synchronous and asynchronous relaxation methods

Companion code of the paper *Impact of lossy compression on parallel asynchronous relaxation methods*
(P. Spiteri, R. Couturier, A. Giersch, submitted to SIAM J. Sci. Comput.).

Two MPI codes, each with four variants (synchronous / asynchronous, with / without SZ compression
of the exchanged halos), and a SimGrid variant of the first one:

* `diffusion/` — 3D diffusion problem on the unit cube, finite differences,
  subdomain method without overlap (2D decomposition in y and z, exact tridiagonal line solves in x),
  asynchronous termination by a token ring. SZ is used in absolute error bound mode (`prec_sz_abs`).
  Used for Tables 1, 4, 5 and 6 of the paper.
* `pagerank/` — distributed PageRank (power-type iteration, 1D block partition, halo of `halo` values
  exchanged with the two neighbouring processes). SZ is used in value-range relative mode by default
  (`szmode0`), pointwise relative (`szmode1`) or absolute (`szmode2`). Two test graphs: the ring
  (`graph0`, uniform PageRank) and a synthetic banded graph with Pareto-distributed attractiveness
  (`graph1`, heavy-tailed PageRank). Used for Tables 7 to 10.
* `simgrid/` — the diffusion code as compiled with SimGrid/SMPI for the simulations, and the two
  simulated platforms (`heterogeneous_grid.xml`: 4 hosts, Table 2; `heterogeneous_grid8.xml`: 8 hosts,
  Table 3). SMPI executes the code unchanged: the local computations and the SZ compressions and
  decompressions are actually performed and their measured durations are converted into simulated time.
* `scripts/` — the scripts that produced the tables (see below) and Python scripts used to compare
  the computed vectors.

## Requirements

* MPI (Open MPI 5.0.7 on Grid'5000, Debian 13) and a C compiler.
* SZ 2.1 (https://github.com/szcompressor/SZ), built with zlib and zstd. The Makefiles expect the
  SZ tree in `$HOME/SZ` (variable `SZ_DIR`).
* For the simulations: SimGrid 3.35 with SMPI (`scripts/simgrid/build_simgrid.sh`).
* Python 3 with NumPy for the analysis scripts.

## Building

    cd diffusion && make MPI_DIR=/usr SZ_DIR=$HOME/SZ                     # produces ./main
    cd pagerank  && make MPI_DIR=/usr SZ_DIR=$HOME/SZ                     # produces ./pagerank
    cd simgrid   && make SIMGRID_DIR=$HOME/simgrid-3.35-inst SZ_DIR=$HOME/SZ   # produces ./main (SMPI)

Set `LD_LIBRARY_PATH` to the SZ, zlib and zstd library directories
(`$SZ_DIR/sz/.libs:$SZ_DIR/zlib/.libs:$SZ_DIR/zstd/.libs`) before running.

## Running

Diffusion (arguments are `name<value>`, no space):

    mpirun -np 4 ./main size150 async1 sz1 prec_sz_abs1e-15 slide1 tol_abs1e-2

* `size`: number of grid points per direction; `async` 0/1; `sz` 0/1; `prec_sz_abs`: SZ absolute bound;
  `slide1` (one relaxation sweep between two exchanges, mandatory); `tol_abs`: stopping criterion on the
  residual; `nmax`: maximum number of iterations (synchronous) or of local iterations (asynchronous);
  `dump<prefix>` / `init<prefix>`: write / read the local solutions (one file per rank);
  `checksz1`: measure the actual compression error of every message;
  `syncnb1`: synchronous version without compression with the halos exchanged with all the neighbours
  simultaneously (non-blocking sends and receptions), as in the compressed synchronous version — used for
  all the synchronous results without compression of the paper (without this option, the halos are
  exchanged by successive blocking `MPI_Sendrecv` calls);
  `ssend0`: disable the synchronous-mode sends (`MPI_Issend`, flow control) of the compressed halos in
  asynchronous mode (enabled by default).

PageRank:

    mpirun -np 32 ./pagerank n1000000 halo2000 tol1e-12 graph1 async1 ssend1 sz1 szmode0 szerr1e-4

* `n`: number of nodes; `halo`: halo size; `tol`: stopping criterion (max change of the local ranks;
  `1e-6/n` in the paper, i.e. relative to the size `1/n` of the ranks);
  `graph` 0/1; `async` 0/1; `sz` 0/1; `szmode` 0/1/2; `szerr`: SZ bound; `kavg`: mean out-degree of
  graph 1 (default 8); `nmax`; `dump<file>` / `init<file>`: write / read the global vector; `szcheck1`;
  `ssend1`: send the halos in synchronous mode in asynchronous iterations (flow control: at most one halo
  per neighbour in flight), used for all the asynchronous results of the paper.

Both programs print, at the end of the run, the elapsed time, the number of relaxations, the final
residual, the SZ statistics (number of messages, compression ratio, mean compressed message size,
compression and decompression times, actual maximal compression error when requested) and the time
spent in the local updates.

## Correspondence with the tables of the paper

| Table | Script | Platform |
|-------|--------|----------|
| 1, 6 | `scripts/grid5000/g5k_diff_net2.sh`, `g5k_diff_net3.sh` (asynchronous and compressed versions), `g5k_diff_syncnb.sh` (synchronous without compression) | 4 Grid'5000 sites, 1 process per site, `tc netem` 10 Mbit/s + 20 ms |
| 2, 3 | `scripts/simgrid/run_tables_2_3.sh` | SimGrid, `simgrid/heterogeneous_grid.xml` and `heterogeneous_grid8.xml` |
| 4 | `scripts/grid5000/g5k_diff_t4.sh` | 4 Grid'5000 sites, 4 nodes per site, 10 Mbit/s + 20 ms |
| 5 | `scripts/local/run_local_validation.sh`, `compare_dumps.py` | one machine |
| 7, 8 | `scripts/grid5000/g5k_pr_rerun2.sh` (ring graph, 4 network configurations), `scripts/local/check_pr_rerun.py` | 2 Grid'5000 sites, 16 processes per site |
| 9 | `scripts/local/run_local_pagerank.sh`, `run_local_pagerank2.sh`, `pr_compare.py` | one machine, 32 processes |
| 10 | `scripts/grid5000/g5k_pr_graph1.sh` (nonuniform graph, 10 Mbit/s + 20 ms) | 2 Grid'5000 sites, 16 processes per site |

The scripts are given as they were run. The Grid'5000 scripts assume that the code is in
`~/test-arret-sz2-rev2` and SZ in `~/SZ` on every node, take the node names as arguments and
throttle the interface `br0` of every node with `tc netem` (root access through `sudo-g5k`).
The local scripts assume SZ in `~/ajeter/SZ`; the SimGrid script assumes the code in
`~/simgrid-rerun` and SimGrid in `~/simgrid-3.35-inst`. Adapt these paths if needed.
