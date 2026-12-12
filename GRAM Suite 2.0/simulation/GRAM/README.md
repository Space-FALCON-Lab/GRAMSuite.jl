# GRAM Simulation Drop-In

This folder is a portable bridge for using GRAM from a simulation project.

## What this gives you

- `build_gram.sh`: Bash build script for macOS/Linux/MSYS shells.
- `run_julia_smoke_test.sh`: Bash Julia smoke test.
- `build_gram.ps1`: native Windows PowerShell build script.
- `run_julia_smoke_test.ps1`: native Windows PowerShell smoke test.
- `build_gram.cmd` and `run_julia_smoke_test.cmd`: Windows CMD wrappers.
- `julia_smoke_test.jl`: the actual Julia smoke test.
- `gram.env` / `gram.env.ps1`: generated env files with `GRAM_ROOT` and `GRAM_LIB`.

## Quick start

First obtain the external native installation described in the
[package setup guide](../../../README.md#acquiring-gram). The public checkout
does not contain its `Build` system, CSPICE archives or planetary input data.
The supplied installation must have the expected shared-library build interface
and a compatible `Julia/GRAM.jl` for the smoke test.

Run the commands below **from this directory**,
`GRAM Suite 2.0/simulation/GRAM`. Quote paths containing spaces.

macOS/Linux/MSYS shell:

1. `./build_gram.sh "/absolute/path/to/GRAM Suite 2.0"`
2. `./run_julia_smoke_test.sh`

Windows PowerShell:

1. `.\build_gram.ps1 "C:\path\to\GRAM Suite 2.0"`
2. `.\run_julia_smoke_test.ps1`

Windows CMD:

1. `build_gram.cmd "C:\path\to\GRAM Suite 2.0"`
2. `run_julia_smoke_test.cmd`

The GRAM root argument is optional when this folder sits inside a complete
GRAM Suite tree: the scripts then walk up from their own location to the
directory containing `Build/` and `Julia/`. Add `--clean` (`-Clean` in
PowerShell) to force a full rebuild.

A successful smoke test prints `GRAM smoke test passed` and atmospheric values.
It checks the native interface with the selected local files; it does not validate
a mission atmosphere. Build commands generate environment files in this directory.
Keep those machine-specific files untracked.

## Notes

- macOS uses `gmake` (GNU make). Linux uses `make`.
- Windows uses `mingw32-make` (or `make`) from MSYS2/MinGW.
- Scripts call `Build/setup_cspice.sh` automatically.
- Scripts build the `shared` make target, which produces
  `Build/lib/libGRAM.{so,dylib,dll}`.
- On Windows, the external installation is expected to provide
  `common/cspice/lib/cspice_mingw64.a`.

## Generated files

`build_gram.*` writes two files into this folder:

- `gram.env` (`gram.env.ps1` on Windows): `GRAM_ROOT` and `GRAM_LIB` exports,
  for sourcing before running Julia directly.
- `.gram-build-manifest`: the host tag and root path the artifacts were built
  for. The next run reads it and rebuilds clean when either has changed.

## Offline atmosphere generation

Use the [recipe generation guide](../../../docs/grid_generation.md) for a recorded frozen snapshot. It defines the planet, epoch, coordinates, forcing settings and spatial coverage, and records source/input checksums. Ordinary users load an already prepared surrogate through the [native-free grid API](../../../README.md#native-free-fixed-grids).

The generator has one implementation at `scripts/build_offline_static_grids.jl`. The entry point in this folder forwards to it for existing commands. Keep the repository layout intact, or invoke the canonical script with `SPACEAGORA_GRAM_ROOT` pointing to the external native installation.

From the repository root, inspect the supported advanced options without loading native GRAM:

```sh
julia --startup-file=no scripts/build_offline_static_grids.jl --help
```

Direct generation and resampling remain explicit advanced workflows. Resampling preserves the source atmosphere and rejects unsupported coverage. Adaptive source resampling requires matching altitude endpoints; use fixed bands for a supported subset. No automatic per-planet altitude policy or automatic Earth January override is implemented. Set the epoch, bounds and Earth MERRA2 inputs explicitly in the generation recipe.

The supplied Odyssey recipe is a diagnostic configuration. New planetary presets need their own selected coverage, recorded native configuration and held-out comparisons before being advertised as supported.

## Runtime selection

`GRAMGridAtmosphereModel` is the native-free fixed-grid interface. It uses explicit coverage handling and has no native fallback. `GRAMAtmosphereModel` retains advanced native/hybrid capabilities. The [package README](../../../README.md) describes those interfaces and their distinct configuration requirements; generator success does not choose a simulation backend.


With `SPACEAGORA_GRAM_OFFLINE_SURROGATE` set to `on` or `auto`, `GRAMAtmosphereModel` answers Titan queries below 260 km with point GRAM calls by default, and uses the surrogate above.
