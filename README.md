# Hybrid Beamforming for Covert mmWave ISAC with Finite Blocklength: A PDD-REPO Framework

The code for the paper:

Xingyu Zhao, Yanze Han, Min Li, Ming-Min Zhao, and Min-Jian Zhao, “Hybrid Beamforming for Covert mmWave ISAC with Finite Blocklength: A PDD-REPO Framework,” submitted to *IEEE Transactions on Wireless Communications*.

*Note:* This repository provides implementations of all algorithms considered in the paper and representative simulation figures. The remaining results can be reproduced by extending the provided implementations and simulation settings.

## Running the simulations

### Prerequisites

- [MATLAB](https://www.mathworks.com/products/matlab.html) — the code was tested with MATLAB R2024a.
- [CVX](https://cvxr.com/cvx/) — required for the CVX-based subproblems and reference solutions.
- [MOSEK](https://www.mosek.com/) — configured as a CVX solver, with a valid license.
- [Manopt](https://www.manopt.org/) — the required functions are included in `Third_party/manopt`, together with their licenses and copyright notices.

Install and configure CVX with MOSEK before recomputing the CVX-based simulations. Run `cvx_setup` from the CVX installation directory and verify that `cvx_solver mosek` succeeds. CVX, MOSEK binaries, and personal license files are not included in this repository.

### Launch

Open the repository root directory in MATLAB and run:

```matlab
Setup
```

Run the corresponding main function to **recompute the results and generate the figures**:

| Main function | Simulation | Figures |
| --- | --- | ---: |
| `Main_convergence` | FDBF-REPO; continuous-phase HBF-REPO with 4, 6, and 8 RF chains; discrete-phase HBF-REPO with 1-, 3-, and 5-bit phase shifters | 6 |
| `Main_beampattern` | FDBF, HBF, HBF-TS-I, and HBF-TS-II beampatterns: continuous phases with 4 or 8 RF chains, and 1- or 5-bit phases with 8 RF chains | 4 |
| `Main_SCA_CVX_vs_ADMM` | SCA-CVX and SCA-ADMM: CSR versus SCA iteration and CSR versus runtime | 2 |

For example, to recompute the convergence results and generate all six convergence figures:

```matlab
Main_convergence
```


To **redraw all 12 figures from the supplied results without rerunning optimization**, use:

```matlab
Plot_all
```

Each figure also has an individual `Plot_*.m` function in `Figure`. For example:

```matlab
Setup
Plot_FDBF_SCA_ADMM_CVX
```

CVX and MOSEK are not needed when only redrawing the supplied results. Runtime and numerical trajectories may vary with the hardware and solver versions.

### Expected Results

The representative simulations use 64 transmit antennas, a transmit-power budget of 40 dBm, blocklength 128, covertness level 0.01, and sensing threshold 22 dB. Unless otherwise indicated, the HBF schemes use 8 RF chains.

#### Convergence of the proposed algorithms

<table>
  <tr>
    <th>FDBF: CSR and covertness metric</th>
    <th>Continuous-phase HBF: CSR</th>
    <th>Discrete-phase HBF: CSR</th>
  </tr>
  <tr>
    <td width="33%"><img src="Figure/Fig_converge_FDBF_2.png" alt="FDBF CSR and covertness convergence" width="100%"></td>
    <td width="33%"><img src="Figure/Fig_converge_HBF_continues_1.png" alt="Continuous HBF CSR convergence for 4, 6, and 8 RF chains" width="100%"></td>
    <td width="33%"><img src="Figure/Fig_converge_HBF_discrete_1.png" alt="Discrete HBF CSR convergence for 1-, 3-, and 5-bit phases" width="100%"></td>
  </tr>
  <tr>
    <th>FDBF: sensing and user rates</th>
    <th>Continuous-phase HBF: constraint violation</th>
    <th>Discrete-phase HBF: constraint violation</th>
  </tr>
  <tr>
    <td><img src="Figure/Fig_converge_FDBF_1.png" alt="FDBF sensing gains and user rates versus iteration" width="100%"></td>
    <td><img src="Figure/Fig_converge_HBF_continues_2.png" alt="Continuous HBF constraint violation versus iteration" width="100%"></td>
    <td><img src="Figure/Fig_converge_HBF_discrete_2.png" alt="Discrete HBF constraint violation versus iteration" width="100%"></td>
  </tr>
</table>

#### Transmit beampatterns

<table>
  <tr>
    <th>Continuous phases: 4 RF chains</th>
    <th>Continuous phases: 8 RF chains</th>
  </tr>
  <tr>
    <td width="50%"><img src="Figure/Fig_Beampattern_continuous_Nrf4.png" alt="Continuous-phase beampattern comparison with 4 RF chains" width="100%"></td>
    <td width="50%"><img src="Figure/Fig_Beampattern_continuous_Nrf8.png" alt="Continuous-phase beampattern comparison with 8 RF chains" width="100%"></td>
  </tr>
  <tr>
    <th>1-bit phases: 8 RF chains</th>
    <th>5-bit phases: 8 RF chains</th>
  </tr>
  <tr>
    <td><img src="Figure/Fig_Beampattern_1bit.png" alt="1-bit beampattern comparison with 8 RF chains" width="100%"></td>
    <td><img src="Figure/Fig_Beampattern_5bit.png" alt="5-bit beampattern comparison with 8 RF chains" width="100%"></td>
  </tr>
</table>


#### SCA-CVX versus SCA-ADMM

<table>
  <tr>
    <th>CSR versus SCA iteration</th>
    <th>CSR versus runtime</th>
  </tr>
  <tr>
    <td width="50%"><img src="Figure/Fig_FDBF_SCA_ADMM_CVX.png" alt="SCA-CVX and SCA-ADMM CSR versus SCA iteration" width="100%"></td>
    <td width="50%"><img src="Figure/Fig_FDBF_SCA_ADMM_CVX_runtime.png" alt="SCA-CVX and SCA-ADMM CSR versus runtime" width="100%"></td>
  </tr>
</table>

## Code organization

- `Algorithm`: FDBF-REPO, HBF-REPO, FDBF-QCQP, HBF-QCQP, HBF-TS-I, HBF-TS-II, and their shared routines.
- `Config`: system and algorithm settings 
- `Data_set`: the shared channel realization and initial points.
- `Result`: numerical results, iteration histories, and constraint checks.
- `Figure`: individual plotting functions, generated figures, and data-free style templates.
- `Third_party`: the required Manopt functions and license files.

