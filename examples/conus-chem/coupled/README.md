# The coupled case: WRF's dynamics and physics with CBM-Z and MOSAIC, 144 km CONUS

The scripts that write the coupled document of EarthSciML/EarthSciIntegrator#476 and its two runs. The results are not kept here.

- Chemistry: this repository at 3d918a746, `column_case.py` (40 levels, 600 s) and `lift_case.py` (31 x 21 columns).
- Weather: a case of the repository's WRF-ARW components with real boundaries, given as a directory.
- `files.json` names the three files `write_files.py` makes from a WRF-Chem run: the species' start and inflow profile, photolysis rates, emissions.

    python3 make_chemistry.py <chemistry grid case> chem [<grid run>]
    python3 make_coupled.py <weather case> chem case [<grid run>]
    python3 tolerance_run.py case/couplings/coupled.run.json       # tolerance mode only

The grid run is `mx_w_r15_grid` in the mode that follows WRF-Chem's rules and `t_m75_5_grid` in tolerance mode.

`tolerance_run.py` holds what the example's tolerance run needs changed in the coupled document:

- the gases' absolute tolerance, 1 molecule/cm3, by its model name `CBMZColumn.one_molecule`, because the gases are mixing ratios there;
- no tolerance for the peroxies held at the call's start nor for O1D and O3P, and no held `CBMZColumn.conv`: the leaves do not have them there;
- block solves in section moving, which couples no levels, in place of `banded`.
