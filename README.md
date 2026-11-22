# Coaxial corona and streamer inception under voltage ramps

This repository contains the MATLAB implementation and numerical inputs used to simulate positive corona near a wire and its response to a rising voltage pulse. The model uses a wire radius of 0.1 mm and a grounded cylinder radius of 22 mm. The ramp calculation starts from a saved DC corona state.

The twelve main cases combine four initial states (8 kV, 11 kV, 14 kV current peak and 14 kV current valley) with three rise times (50, 100 and 200 ns). Each ramp adds 10 kV. Two further cases repeat the 50 ns ramp from the 14 kV peak and valley states with a weaker local electron–ion pair source.

## Run a case

Start MATLAB in the repository root. The default operation loads a case and evaluates the model at the start of the ramp.

```matlab
ids = replay_case();
disp(ids)
replay_case('14kV_peak_050ns_weak')
```

To integrate a full ramp, specify a new output directory.

```matlab
id = '14kV_peak_050ns_weak';
out = fullfile(pwd, 'outputs', id);
replay_case(id, 'run', out);
```

## Model and inputs

| Path | Contents |
| --- | --- |
| `dc_model/` | One-dimensional DC corona implementation used to prepare the initial backgrounds |
| `initial_states/` | Four saved DC states on their native radial grid |
| `cases.json`, `inputs/` | Case index and model parameters for each of the fourteen ramps |
| `solver/coaxial2016/`, `solver/rebuild_reaction_coefficients.m` | Four-species kinetics and air transport and reaction coefficients |
| `solver/fields2d/`, `solver/transport2d/`, `solver/transition2d/` | Field solution, species transport, applied voltage and local pair source for the two-dimensional calculation |

The 8 and 11 kV states were taken at 1400 and 500 µs, respectively, in their DC runs. The 14 kV peak and valley were taken at 1397.9002315 and 1398.7625149 µs. From these states, the two-dimensional solver evolves electrons, positive ions, negative ions and metastable oxygen on a 240 × 200 gas grid.

## Check a downloaded copy

Run `python verify_source.py` from the repository root to check file integrity. To check initialization for all fourteen cases in MATLAB, run

```matlab
ids = replay_case();
for k = 1:numel(ids)
    replay_case(ids{k});
end
```

The initialization check compares the field maximum, each of the four species-density maxima and the local pair-source maximum with the corresponding saved first frame. Full time integration uses the separate `'run'` command above.

## Model origin

This study implements the physical framework described by Liu and Becerra for the transition from stable positive glow corona to streamers in air. The code and case inputs here are the implementation used in the present study. [Liu and Becerra (2016), Journal of Physics D: Applied Physics 49, 225202](https://doi.org/10.1088/0022-3727/49/22/225202)
