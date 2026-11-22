# One-dimensional DC corona model

The four pre-ramp states come from radial DC calculations in room-temperature air at 760 Torr. The wire radius is 0.1 mm and the grounded outer radius is 22 mm. The cylindrical finite-volume mesh has 240 cells, with a 1 µm first cell at the wire.

| DC voltage | Preparation | Time within the DC stage |
| --- | --- | --- |
| 8 kV | Voltage continuation | 1400 µs |
| 11 kV | Voltage continuation | 500 µs |
| 14 kV | Independent 14 kV start, pulsing current | Peak at 1397.9002315 µs and valley at 1398.7625149 µs |

## Inspect the equations

The files in `radial1d/` define the mesh, four-species transport, self-consistent electric field, photoionization, and the Jacobian. The local reaction equations are in `coaxial2016/reaction_rhs.m`. The rate and transport coefficients are in `coaxial2016/air_coefficients.m` and `rebuild_reaction_coefficients.m`. The DC time integrator uses MATLAB's `ode15s`; `project_iv_state.m` accounts for charge changes from projection of accepted states with negative densities.

The 8 and 11 kV calculations share the segment integrator in `continuation/`. Its two subdirectories contain the respective voltage-transfer routines. The independent 14 kV initialization and its segment routine are in `direct14/`. The 14 kV routine treats the initial step separately when setting up the differential-algebraic solver. The three JSON files in `settings/` contain the original physical and numerical parameters used by the included routines.

## Evaluate the 14 kV initial state

Start MATLAB in this directory. The following commands build the radial mesh, initialize the electron–ion seed at 14 kV, and evaluate the field and species equations at time zero.

```matlab
d = pwd;
addpath(d, fullfile(d,'radial1d'), fullfile(d,'direct14'));
C = jsondecode(fileread(fullfile(d,'settings','14kV.json')));
B = create_direct14_source(C);
[dy, diagnostics] = radial_rhs(B.last_t,B.last_y,B.m,B.run);
```

The 14 kV initial state comprises 1921 state entries. Its right-hand side and Jacobian were evaluated in MATLAB and checked for finite values. The lower-voltage cases inherit the preceding DC histories. The four selected states distributed with the ramp model allow the two-dimensional calculations to start directly at the onset of the voltage rise.

## Source comparison

The 25 MATLAB files in this directory were compared byte for byte with their counterparts used in the DC calculations. `source_fidelity.json` lists each file's SHA-256 checksum and the applicable DC voltage groups. All three groups used identical radial equations, reaction coefficients and main time integrator. Common files are stored once. The two segment routines and the settings for voltage continuation and independent initialization are kept separately.
