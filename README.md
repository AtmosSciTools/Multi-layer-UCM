# MUCM: Multi-layer Urban Canopy Model (1-D column)

MUCM is a one-dimensional atmospheric column model coupled with a multi-layer urban canopy model.
It simulates the vertical structure of wind, temperature and humidity inside and above an urban street canyon,
together with the surface energy balance of roofs, walls (layer by layer) and roads.

The model was described and evaluated in Doan et al. (2019, *SOLA*). See [Citation](#citation).

## Model components

| Component | Scheme | Source file |
|---|---|---|
| Dynamics | 1-D, staggered grid, 2nd-order centred differences, implicit Euler for diffusion | `module_dyn_driver.f90`, `module_dyn_urban.f90` |
| Boundary layer | Mellor–Yamada level 2 (`bl_pbl_physics = 1`) or constant diffusivity (`= 0`) | `module_pbl_driver.f90` |
| Radiation | Kondo (1994) short- and long-wave | `module_ra_kondo94.f90`, `module_ra_driver.f90` |
| Urban surface | Multi-layer UCM with per-layer view factors and shading (`sf_surface_physics = 2`) | `module_sf_ucm.f90`, `module_sf_ucm_vf.f90`, `module_urb_ini.f90` |
| Non-urban surface | Slab model (`sf_surface_physics = 1`) | `module_sf_slab.f90` |
| I/O | Fortran namelist input, netCDF output | `module_io.f90`, `module_setup.f90` |

Urban morphology and thermal properties (building height, roof and road width, anthropogenic heat,
albedo, heat capacity, conductivity, ...) are set in `URBPARM.TBL`.

## Repository layout

```
UCM-20181017/
├── src/f90/          Fortran source code
├── src/compile/      Makefile (build happens here)
├── namelist.ucm      Run configuration (Kugahara case by default)
├── URBPARM.TBL       Urban parameters per urban type
├── LANDUSE.TBL       Land-use parameters
├── namelist/         Example namelists and tables (ideal, Kugahara)
├── preprocess/       Scripts and observations used to build forcing (Kugahara, Kanda, ERA5)
├── python/           Plotting and experiment scripts
└── readme/           Technical manual (PDF) and experiment notes (Japanese)
```

## Requirements

- A Fortran compiler (tested with gfortran 15 on macOS; earlier versions were also built with Intel `ifort`)
- netCDF-Fortran library
- Python 3 with `numpy`, `pandas`, `xarray`, `matplotlib` (optional, for plotting)

On macOS: `brew install gcc netcdf netcdf-fortran`.
On Ubuntu: `sudo apt install gfortran libnetcdff-dev`.

## Build

```bash
cd UCM-20181017/src/compile
make
```

The Makefile takes netCDF flags from `nf-config` when it is installed.
Otherwise set the netCDF install prefix, for example `make NETCDF=/usr/local`.

## Run the Kugahara example

The default `namelist.ucm` runs the Kugahara (Tokyo) case from 2005-09-01, forced at the model top
by hourly observations.

```bash
cd UCM-20181017
sh compile.sh        # builds the model, links ./main and runs it
```

or, after building once:

```bash
cd UCM-20181017
ln -sf ./src/compile/main .
./main
```

Output is written to `mucmout_YYYY_MM_DD.nc` (the prefix is set by `ofiname`).
Variables written to the file are listed in `.Registry.UCM`. A text summary of the urban
parameters and view factors is written to `.model_desciption_2005.txt`.

## Main namelist options (`namelist.ucm`)

| Group | Option | Meaning |
|---|---|---|
| `time_control` | `start_*`, `run_day`, `run_hour` | Start time and length of the run |
| | `output_interval` | Output interval [s] |
| | `ofiname` | Output file prefix |
| `domains` | `dt` | Time step [s] |
| | `kme`, `z_top` | Number of vertical levels and model top [m] |
| | `grid_type` | `1`: stretched grid, `0`: equal spacing |
| | `ics_path` | Folder containing `grid.dat` (vertical levels) |
| | `lat`, `lon` | Site location (for solar geometry) |
| `params` | `tb`, `ganma`, `pb`, `Ug`, `Vg` | Initial potential temperature, lapse rate, surface pressure, geostrophic wind |
| `physics` | `sf_surface_physics` | `1`: slab, `2`: multi-layer UCM |
| | `utype` | Urban type (column index in `URBPARM.TBL`) |
| | `sltype`, `soil_temp` | Soil type and deep soil temperature |
| `dynamics` | `bl_pbl_physics` | `1`: Mellor–Yamada level 2, `0`: constant |
| `nesting` | `ow_nesting` | `1`: nudge the model top to input data, `0`: idealised run |
| | `dt_obs`, `input_fname` | Interval [s] and CSV file of top-level forcing |

The forcing CSV has a header line with the variables it provides
(for example `swtop,lwtop,wstop,ttop,qtop` for downward short-wave, downward long-wave,
wind speed, temperature and humidity at the model top), followed by one row per `dt_obs`.
See `UCM-20181017/preprocess/20180718/data/ucm_data/` for examples.

## Documentation

- Technical manual: `UCM-20181017/readme/MUCM_technical manual (Doan QV) 2018-10-17.pdf`

## Citation

If you use MUCM, please cite:

> Doan, Q.-V., et al. (2019). *SOLA*. <!-- TODO: add full title, volume, pages and DOI -->

## License

MUCM is released under the [MIT License](LICENSE).

## Contact

Doan Quang Van, University of Tsukuba. Please use GitHub Issues for questions and bug reports.
