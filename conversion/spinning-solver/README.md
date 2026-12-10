# The conversion paper's spinning solver — SolverX3 (Door-2)

The conversion paper (DOI 10.5281/zenodo.24939501) reports a converted
spinning member. Three solver generations were built (SolverX, the x2 fork
with one-sided axis rows, and SolverX3 on the axis-graded (r, cosθ) mesh).
The judged record (verdict VB-R380, Dec 3, 2026) names **SolverX3** as the
system that produced the deposited member: `spin_sol_gb85_x3_CONVERGED.npz`
at G_B = 0.0056214, ω = 0.85, n = 1 (104×41), weighted maxPDE 2.12×10⁻⁴,
inside the 1×10⁻³ convergence bar. This folder holds that solver lineage:
the x3 solver, its chain/ramp/assault drivers, the licensing gate and reads
scripts, the gate and reads result files, the converged member itself, and
the diagnosis/addendum records that document how the earlier generations'
defects were found and fixed. Earlier generations (x, x2) are not the
producer and are not uploaded as such; their role is documented in the
diagnosis files included here.

| File | Bytes | SHA-256 |
|---|---|---|
| `ADDENDUM-door2-attack-2026-12-03.md` | 25482 | `9a68206cd9649ba6c717710be2a750cdaf7267a5a9875dde27ea48532d78c90a` |
| `CROSSMINE-ym-for-door2-2026-12-03.md` | 20312 | `3ee6360ecf80c2fc43ac6d9b25cb1eade28fec72b040f81c09a7505c2feeeb60` |
| `DIAGNOSIS-bc-anatomy-2026-12-03.md` | 9064 | `99f749d60c90f99f210e184445235b45e3022c67367ab57c65cfd5295cd8f710` |
| `DIAGNOSIS-f2-corner-2026-12-03.md` | 9331 | `8ab0ac6c770948f196649378db1c6bd629343d05cf782c802c046627391fb754` |
| `DIAGNOSIS-kink-metric-2026-12-03.md` | 5948 | `c0cb85243d00bd5b19c590223cd7b5ec6ae522dffa11cd5cc9873079861a0b5d` |
| `DIAGNOSIS-x3-mesh-2026-12-03.md` | 6439 | `518d0e70222a1bba6fde38c810954694e047a78f18b9657c880259a4ab5783e1` |
| `RESULTS-spinning-conversion-2026-11-29.md` | 7474 | `6d970cef25208022572a556e2ceaac89e18c47e8e217263a960913e8c1258cb0` |
| `check_transform_x3.py` | 6457 | `ee571b7c01b9fc40db78df409d3b520b9c993ada4dc869cdf93e665349ddbab1` |
| `check_x3_results.json` | 629 | `ae739217c286acf03b7b9c751ad44fd22cca9c583a93dc7e5ade7cf39f7366d1` |
| `door2_reads_results.json` | 3709 | `b6ac917fb4ba0931ff9e359e00857e5c17dea753f47ae6cea6631d2f6ff5da2e` |
| `door2_reads_x3.py` | 13986 | `caca6d54b6b8387639c3d210c89483c610a34ee93ba41140d89f19f558eeb06e` |
| `door2_x3_results.json` | 8373 | `b8b29f0fd670c4c424c9187bc598784084188ae8caf7831ca2e807e84978e0e5` |
| `door2_x3diag_results.json` | 86410 | `552bc9fb485f4fb00e2c309f58aa7d50021ecba536a3f20122be3124f9fe4784` |
| `gate_results_x3.json` | 3868 | `09878fa9e955502695f2f1e931b8aec5dd281c04399a8445700a69903f0160ad` |
| `judged_profile_reads_x3.json` | 449 | `673184faf9de47cc4eb5738a57e59d62ec76c713ae731cbfe27cb8371c06df38` |
| `launch_door2_x3.sh` | 1512 | `2f519c591bf1b47b8a2a57ef5e25066d139a19098e9f8cc360362f418225d07a` |
| `reads_x3.py` | 4410 | `c8007b3a2e80737dd297a6e92fd75977b238f90088a36594acd3ded092703bf5` |
| `run_door2_assault_x3.py` | 18707 | `c195aab044906b816a14f6247b1277f0baf13ebc75793c7201974395911c563b` |
| `run_door2_ramp4_x3.py` | 35266 | `982b1674ca337ab4d66b310e74e3856181f7c28267af6fcda22b2426fddbd77f` |
| `run_door2_ramp5_x3.py` | 40464 | `468d82fed6dfa4c7d5d9aaa5df136d957e668168351c4ad75c786c8447a95f1e` |
| `run_door2_ramp6_x3.py` | 29125 | `6bfbe469717937842a9d985b248169f096f8d2119549283e20cf6cfd3bfb5ac2` |
| `run_door2_ramp_x3.py` | 25940 | `213cb6083e8c0120eb961db068cb4fdd49f15856e8151b33814829741b9ecd0c` |
| `run_door2_x3_chain.py` | 16829 | `3ccb42bc6d7bc109234cdbfdd0ab6da7396bb65fff9131b550b8aa03dbc8ca35` |
| `run_door2_x3diag.py` | 11097 | `1a7c6b14847ae7248650ffd9b1fdb3ccf9a8e5db83ac0f0189d1f141fdf76586` |
| `run_gate_x3.py` | 7934 | `80aa737a818a2e313649820c83686c63fba6a87c7c45b05215687fb319e16443` |
| `spin_sol_gb85_x3_CONVERGED.npz` | 173872 | `67b382bffa64527da0b43b2926a26a833454b8cbb6d1adad4b69a3b744d089eb` |
| `spin_solver_x3.py` | 15868 | `2ea62d1df4d27a6d2ca7a1dd01aafe272462eb7e2e8ddd8ab740753a52e80ccc` |
| `step0_x3.py` | 8259 | `fc1ca33f52f2b344457948ca455c50b4593528a5e092604f33c2807f2b59b686` |
| `step0_x3_results.json` | 1440 | `0869848bac26a1a868c4416a9f38410b5acde458949a0bf87c85d84c977f1d71` |

29 files.
