# Acquiring the simple-cubic quenches

Every site in the three-dimensional periodic crystal carries a spin $s=+1$ (A) or $-1$ (B). Each of the $3L^3$ nearest-neighbour bonds contributes $-s_i s_j$ in units of $J$. Like pairs have energy $-1$, unlike pairs $+1$. The disordered starting state is a uniform sample without replacement of exactly half the sites for A. The generator uses independent initial and kinetic integer seeds for each box and realization. Three increasing coordinate loops give fixed-site ID $xL^2+yL+z$.

The quench uses $k_BT/J=0.6(4.51)=2.706$. Only nearest-neighbour, unlike pairs change the state. For a proposed swap the conditional probability is $\min(1,\exp[-\Delta H/(k_BT)])$. The exact-attempt Newman–Barkema clock samples geometric waits between eligible proposals. Given $B$ unlike edges, the probability of eligibility in one blind trial is $B/(3L^3)$, and each eligible edge is equally likely. Combining the wait and selection gives the original uniform-bond trial law. All $L^3$ original attempts per MCS count, including null attempts and energetic rejections. An observation can interrupt a pending wait. These are simulation time units. The authors' individual random streams are unavailable. [Case template](./case.toml.in)

## Reproduction

From the example directory, run the following with 64-bit Python and NumPy installed. Set the worker to the ordinary executable in an extracted accepted researcher installation and use fresh output directories. The scripts match the executable SHA-256 before launching a simulation.

```powershell
$worker = Read-Host 'Path to accepted ordinary NanoKMC bin/nanokmc.exe'
python -B simulation/run.py --worker "$worker" --plan simulation/quick.json --output generated/quick
python -B simulation/run.py --worker "$worker" --output generated/full
python -B simulation/verify_model.py --worker "$worker" --output generated/model_check
```

[Production settings](./production.json) specify four independent realizations for each of $L=16,32,64$. The first two sizes run to 100,000 MCS and the largest to 5,000 MCS. The [quick control](./quick.json) runs the first $16^3$ sample to 100 MCS. The [pilots](./pilot.json) test 100, 100 and 30 MCS for the three sizes. The full sequence samples 0, 1, 3, 10, 20, 30, 50, 100, 200, 300, 500, 1,000, 2,000, 3,000, 5,000, 10,000, 15,000, 20,000, 30,000, 50,000, 75,000 and 100,000 MCS up to the size-specific horizon. This is the example's observation schedule.

Output subdirectories contain deterministic inputs, raw runs, acquisition logs and per-realization scientific receipts. Each stored frame is one unsigned byte per site in the fixed-site order. The launcher checks every exact attempted index, frame offset, conserved population and undirected unlike-bond count. Outer public time spans the worker command process and its adapter. Input generation, independent readback and subsequent analysis are separate. Native evolution includes in-memory frame preparation. The native advancement timer isolates numerical stepping. Neither measurement is physical time.

The [independent model check](./verify_model.py) compares BinaryNN with Generic in a $4^3$ event-tracked control. It reconstructs the periodic graph by Euclidean minimum-image distances, computes energy differences by a full Hamiltonian before and after each exchange, checks the Metropolis detailed-balance ratio for every initial unlike bond, replays all accepted events, and verifies the exact clock and resulting occupations at every output.

The [model-control result](./model_check.json) includes the observed energy-change classes and 612 accepted exchanges. The [ensemble checks](./acquisition_check.json) give the frame counts and compare each pilot trajectory with the start of the corresponding production run. The [runtime table](./runtime.csv) separates input and output preparation, native advancement, evolution and external process time for each case. The timing boundaries overlap. The [software and host record](./provenance.json) identifies the worker, its helper files, the accepted compiler configuration and the hardware used.
