# GRAMSuite.jl

GRAMSuite supplies density, temperature and winds for atmospheric simulation in
Julia. It can evaluate a saved, frozen atmosphere without a native installation,
or call NASA GRAM Suite through its native backend. SpaceAGORA uses these models
through an optional package extension; GRAMSuite can also be used on its own.

## Start here

The [getting-started guide](docs/getting_started.md) walks through installation,
a small runnable example, and the connection to SpaceAGORA. Choose a frozen grid
when its epoch and coverage suit your study. Use the native backend when you need
GRAM's evolving atmosphere or are generating a new snapshot.

| I want to… | Start with |
| --- | --- |
| Install the package and make a first query | [Installation](#installation) and the [first example](docs/getting_started.md#make-a-first-query) |
| Use an atmosphere in SpaceAGORA | [SpaceAGORA connection](docs/getting_started.md#use-it-with-spaceagora) |
| Choose a model or check compatibility | [Model and compatibility guide](docs/getting_started.md#choose-a-model-and-check-compatibility) |
| Work near the Mars surface | [Near-surface atmosphere](docs/near_surface_atmosphere.md) |
| Generate and validate another frozen atmosphere | [Recorded recipes](docs/grid_generation.md) |
| Understand validity, citations and data terms | [Validation and attribution](docs/getting_started.md#validation-and-attribution) |

## Installation

The standalone Julia package supports Julia 1.10 and later. SpaceAGORA's current
integration uses Julia 1.12. From Julia, create a working environment and install
the unregistered package:

```julia
using Pkg
Pkg.activate("gramsuite-work")
Pkg.add(url="https://github.com/Space-FALCON-Lab/GRAMSuite.jl")
```

This installs the Julia code and its dependencies. Native GRAM and atmosphere
payloads are separate inputs. Keep the environment's Project and Manifest files
with your study to record the package revision; the command above follows the
repository's default branch at installation time.

For a local GRAMSuite checkout, use `Pkg.develop(path="/path/to/GRAMSuite.jl")`
in your working environment instead. If you are starting from SpaceAGORA, follow
its pinned setup route in the [connection guide](docs/getting_started.md#use-it-with-spaceagora).

## Native-free fixed grids

`GRAMGridAtmosphereModel` loads a trusted, downloaded grid without a native GRAM installation, SPICE kernels or a C/C++ toolchain. After installing the Julia package, provide the grid explicitly. To try the API before obtaining a real atmosphere, run the [small synthetic example](docs/getting_started.md#make-a-first-query).

```julia
using GRAMSuite

model = GRAMGridAtmosphereModel(
    planet="mars",
    surrogate_file="/path/to/mars_surrogate.jls",
    # expected_sha256="<64-character artifact digest>",
)
rho, temperature, wind_enu = density_state(
    model, 153_000.0, deg2rad(77.5), deg2rad(315.0), 0.0, true,
)
```

Inputs are altitude in metres, latitude/longitude in radians and elapsed seconds. Outputs are density in kg/m³, temperature in K and east/north/up winds in m/s. Elapsed time does not evolve this fixed snapshot; both wind flags return its stored winds. Use the payload's coordinate convention and generation epoch. The model retains supplied metadata without inventing missing provenance. Grid coverage and file integrity do not establish atmospheric accuracy or a mission-wide validity interval. Pole wind labels also require a separate physical consistency check.

The loader accepts legacy `surrogate_trilinear` payloads and `full_grid` payloads with format `spaceagora_gram_static_grid_v1`. An explicit file takes precedence; otherwise `search_roots=["/grid/directory"]` searches for `<planet>_surrogate.jls` before known package locations. Missing files, empty files, undownloaded Git LFS pointers and invalid higher-priority files fail clearly. No data is downloaded automatically. Supply only trusted Julia-serialized artifacts. Public distribution and suitability of a particular grid must be established separately; this API does not promise that every checkout contains a usable public grid.

Altitude/latitude coverage errors throw `DomainError`; longitude wraps periodically. The optional `above_grid=:vacuum` policy only permits zero density and wind above the altitude ceiling, at valid latitude. It is not enabled by default and does not permit lower-bound extrapolation. There is no native fallback. Keep model arrays/metadata read-only during concurrent queries; `deepcopy` creates an independent snapshot. A new constructor rereads the file and records its SHA256, while copied/serialized snapshots evaluate without reopening the file.

Run the repository's synthetic test suite with `julia --project -e 'using Pkg; Pkg.test()'` after dependencies are available. Tests use analytic grids and Julia stand-ins for native handles; they require neither GRAM assets nor a native library. Native construction and physical validation are separate from these tests.

## Native-free near-surface Mars atmosphere

`GRAMNearSurfaceAtmosphereModel` evaluates a frozen Mars-GRAM lower atmosphere from 5 m above the local terrain to its payload's areoid-height top (75 km in version 1.0.0 of the published preset, 81 km in versions 1.1.0 and 1.2.0), following native Mars-GRAM's own near-surface rule. It returns density, temperature and pressure; a version 2 payload (preset version 1.2.0) adds east, north and vertical winds, with the east and north winds clipped at 0.7 times the speed of sound as native does, while version 1 payloads store no winds. Load a trusted, explicitly supplied payload and query it by geodetic latitude, east longitude and ellipsoid height. Outside its supported domain it throws `DomainError` naming the reason. See the [near-surface guide](docs/near_surface_atmosphere.md); the published payload's terms, including its terrain component, are in [DATA_LICENSE.md](DATA_LICENSE.md).

## Bounded terrain geometry

`GRAMSuite.TerrainGeometry` provides native-free geometry queries using immutable
terrain tiles and explicit padded domains. Inputs are snapshotted, stored axes
and fields cannot be mutated, and editable copies require constructing a new
validated tile. See the [geometry guide](docs/terrain_geometry.md) for coordinates,
units, padding and domain limits. This component does not determine atmosphere
validity or change the existing grid atmosphere workflow.

## Generate a new frozen grid

The [recipe generation guide](docs/grid_generation.md) describes the separate advanced workflow for producing a frozen atmosphere with recorded settings and input checksums. The supplied Odyssey recipe reproduces an evaluated diagnostic configuration; it does not publish a preset or establish support for other planets and dates. Recipe validation and the generator tests run without native GRAM.

## Advanced native backend

The remaining setup instructions apply to `GRAMAtmosphereModel` and native/hybrid workflows. They are not prerequisites for the fixed-grid API. Native keyword construction retains its supplied reconstruction recipe for independent handle creation during copy/serialization. It does not preserve subsequent raw-handle mutations or an advanced random stream.

Runtime static grids belong to their actual model instances. Warm the supplied model with `precompute_gram_static_grids!(model)`, or supply a vector of actual models. The former all-planets prebuild option is rejected because temporary models cannot prewarm other instances. Use `clear_gram_static_grid_cache!(model)` after manually changing native settings; global clear empties all live model banks. Independent copies can rebuild their own grids, so cross-copy performance remains workload dependent.

### Native prerequisites

- Julia 1.10 or later
- NASA GRAM Suite 2.2.0 (see [Acquiring GRAM](#acquiring-gram))
- Git LFS (`git lfs install`) — this repository stores its `.jls` surrogate
  payloads and SPICE kernels via LFS
- A C/C++ toolchain and GNU Make:
  - **Linux:** `gcc`/`g++` and `make`
  - **macOS:** Clang from the Xcode command-line tools, plus GNU Make
    (`brew install make` — the build files use GNU Make features that the
    `/usr/bin/make` shipped with macOS does not support, so `gmake` is required)
  - **Windows:** MSYS2/MinGW with `mingw32-make`
- CSPICE, which is normally already handled for you:
  - **Linux x86_64 and Windows MinGW** — an archive ships inside the GRAM Suite
    distribution and is selected automatically. Nothing to install.
  - **macOS** — `brew install cspice`
  - **Linux arm64/aarch64** — no bundled archive; see
    [CSPICE on unbundled platforms](#cspice-on-unbundled-platforms)

The build details below describe the shared-library interface expected by the
integration scripts. The native `Build` files are supplied externally, so check
the compiler requirements and CSPICE setup in that installation; the public
checkout cannot establish whether its makefiles disable Fortran examples.

### Acquiring GRAM

GRAM Suite 2.2.0 is controlled software distributed by NASA. Request a copy through the NASA Software Catalog:

**https://software.nasa.gov/software/MFS-33888-1**

Follow NASA's distribution terms and instructions for the native source and
input data. The Julia bindings match the 2.2.0 C interface: a libGRAM built
from GRAM Suite 2.0 is not compatible, because several entry points changed
their return types and the dynamics state gained a field. The directory keeps
the name `GRAM Suite 2.0` so existing paths still work.

The public checkout's `GRAM Suite 2.0` directory is only partial:
it does not contain `Build`, `common` or the planet data. Keep the native
installation separate and pass its path to the build scripts, or carefully
assemble the expected layout without overwriting these Julia bindings.
The scripts require `Build/setup_cspice.sh` and a GNU Make `shared` target;
obtaining an archive alone does not establish that those integration files exist.

### Native setup

### 1. Build the shared library

The Julia package calls GRAM through FFI, so the native shared library must be
built for a compatible platform and native interface. This public checkout does
not supply a ready-to-use native library. A copied library needs compatible
architecture, runtime dependencies and GRAM data; do not infer compatibility
from its filename.

From the repository root, pass the external installation path. If omitted, the
script searches known relative locations for a tree containing `Build/` and
`Julia/`:

**macOS / Linux:**
```bash
"GRAM Suite 2.0/simulation/GRAM/build_gram.sh" "/absolute/path/to/GRAM Suite 2.0"
```

**Windows (PowerShell):**
```powershell
& ".\GRAM Suite 2.0\simulation\GRAM\build_gram.ps1" "C:\path\to\GRAM Suite 2.0"
```

**Windows (CMD):**
```cmd
"GRAM Suite 2.0\simulation\GRAM\build_gram.cmd" "C:\path\to\GRAM Suite 2.0"
```

Omit the path only when these scripts already sit inside a complete GRAM Suite
tree. Quote it, since the default folder name contains a space.

The script, in order:

1. runs `Build/setup_cspice.sh` to put the correct CSPICE archive in place —
   **do not run this yourself**
2. runs `make shared` with one job per core, using the right make binary for
   the host (`make`, `gmake`, or `mingw32-make`)
3. produces the shared library:

   | Platform | Output |
   |----------|--------|
   | Linux    | `GRAM Suite 2.0/Build/lib/libGRAM.so` |
   | macOS    | `GRAM Suite 2.0/Build/lib/libGRAM.dylib` |
   | Windows  | `GRAM Suite 2.0/Build/lib/libGRAM.dll` |

4. writes `simulation/GRAM/gram.env` (`gram.env.ps1` on Windows) exporting
   `GRAM_ROOT` and `GRAM_LIB` for this machine
5. writes `simulation/GRAM/.gram-build-manifest`, recording the host platform
   and root path the artifacts were built for

`gram.env` and `.gram-build-manifest` contain absolute paths for the machine
that produced them. They are gitignored and must never be committed — a
committed one makes the next person's build fail against a path that does not
exist on their machine.

#### Building by hand

The wrapper is the supported path. If you need to drive `make` yourself:

```bash
cd "/absolute/path/to/GRAM Suite 2.0/Build"
./setup_cspice.sh
make clean && make shared -j        # gmake on macOS, mingw32-make on Windows
```

`make shared` is the only target that produces `libGRAM`. Plain `make` builds
the static per-planet libraries and the example executables but **not** the
shared library, and neither do the per-planet targets — `make Mars -j` leaves
`Build/lib` with `libMars.a` and no `libGRAM.so`. There is no single-planet
shortcut to a smaller `libGRAM`; the `shared` target links every planet.

Driving `make` by hand also writes no `.gram-build-manifest`, so the staleness
detection described below has nothing to compare against on the next wrapper
run.

#### Rebuilding

Add `--clean` (`-Clean` in PowerShell) to force a full rebuild:

```bash
"GRAM Suite 2.0/simulation/GRAM/build_gram.sh" --clean "/absolute/path/to/GRAM Suite 2.0"
```

You usually do not need it. The build manifest records the host tag and root
path, and the script cleans automatically when either has changed — so moving
or renaming the tree on the same machine is handled for you, and so is a tree
that arrived from a different operating system.

Reach for `--clean` when a tree was copied from another machine **with
`Build/lib` already populated**, since an existing library of the right name
can otherwise be mistaken for a native one.

#### CSPICE on unbundled platforms

`setup_cspice.sh` normalizes the archive name the makefiles expect:

- **Linux x86_64** — bundled `common/cspice/lib/cspice_gcc85.a` is copied to
  `cspice_linux_x86_64.a`
- **Windows MinGW** — bundled `common/cspice/lib/cspice_mingw64.a` is used as-is
- **macOS** — taken from Homebrew (`brew install cspice`)
- **Linux arm64/aarch64** — no bundled archive. Install CSPICE so that one of
  `/usr/lib/libcspice.a`, `/usr/local/lib/libcspice.a`, `/usr/lib64/libcspice.a`,
  or `/usr/lib/aarch64-linux-gnu/libcspice.a` exists, or build with an explicit
  override:

  ```bash
  cd "/absolute/path/to/GRAM Suite 2.0/Build"
  make shared -j SPICE_LIB=/absolute/path/to/cspice.a
  ```

#### Troubleshooting the build

| Symptom | Cause and fix |
|---|---|
| `Build finished but shared library not found`, naming a path that is not yours | A `gram.env`/`.gram-build-manifest` from another machine is present. Delete both and re-run. |
| `Could not auto-find a Linux CSPICE archive` | Architecture with no bundled archive — see above. |
| `gmake not found` on macOS | `brew install make`. GNU Make is required. |
| `make` succeeded but there is no `libGRAM` | You ran `make` or a per-planet target instead of `make shared`. |
| Library builds, but a planet errors at query time | Inspect the native error and the selected data/SPICE paths. Confirm the planet's inputs exist and are real files rather than LFS pointers. A successful build alone does not rule out interface, configuration or input errors. |

### 2. Install the Julia package

Use the [installation instructions](#installation) above. The same Julia package
serves both frozen grids and the native backend. For a SpaceAGORA mission,
continue with its [native GRAM setup guide](https://github.com/Space-FALCON-Lab/SpaceAGORA.jl/blob/main/docs/src/user/gramsuite_setup.md),
which also explains the `data/GRAMSuite.jl` checkout and the extension.

### 3. Verify the installation

Run the smoke test. It sources the `gram.env` written by the build step, so
run the build first:

```bash
"GRAM Suite 2.0/simulation/GRAM/run_julia_smoke_test.sh"
```

To run Julia directly instead, source that file yourself:

```bash
source "GRAM Suite 2.0/simulation/GRAM/gram.env"
julia "GRAM Suite 2.0/simulation/GRAM/julia_smoke_test.jl"
```

Expected output includes `GRAM smoke test passed` and sample atmospheric state values.

## Usage

```julia
using GRAMSuite

# Construct a model for a planet.
# gram_directory and gram_data_directory default to "GRAM Suite 2.0" relative
# to the repository root; override with absolute paths as needed.
model = GRAMAtmosphereModel(
    planet_name = "mars",
    is_planetocentric = false,
    mars_mola_heights = false,
    initial_time = InitialTime(year=2024, month=6, day=1)
)

# Query atmosphere state at a point.
# h: altitude in metres, lat/lon in radians, elapsed_time in seconds
h_m       = 50_000.0
lat_rad   = deg2rad(22.0)
lon_rad   = deg2rad(48.0)
elapsed_s = 0.0

rho, T, wind = density_state(model, h_m, lat_rad, lon_rad, elapsed_s, true)
# rho  — density (kg/m³)
# T    — temperature (K)
# wind — SVector{3} [east, north, up] wind components (m/s)
```

### Path overrides

If your GRAM Suite is not at the default location, pass explicit paths:

```julia
model = GRAMAtmosphereModel(
    planet_name        = "earth",
    gram_root_directory = "/path/to/GRAM Suite 2.0",
    gram_data_directory = "/path/to/GRAM Suite 2.0",
    gram_library_path   = "/path/to/libGRAM.so"   # optional
)
```

Alternatively, set environment variables before starting Julia:

```bash
export GRAM_ROOT="/path/to/GRAM Suite 2.0"
export GRAM_LIB="/path/to/GRAM Suite 2.0/Build/lib/libGRAM.so"
```

## Configuration

Runtime behaviour is controlled through environment variables:

| Variable | Default | Description |
|----------|---------|-------------|
| `GRAM_ROOT` | auto-detected | Path to the `GRAM Suite 2.0` root directory |
| `GRAM_LIB` | `<GRAM_ROOT>/Build/lib/libGRAM.*` | Explicit path to the shared library |
| `SPACEAGORA_GRAM_WIND_MODE` | `auto` | Wind field to return: `nominal` (mean) or `perturbed` (stochastic) |
| `SPACEAGORA_GRAM_GLOBAL_LOCK` | `on` | Thread-safety lock for GRAM calls; set to `off` only for single-threaded use |
| `SPACEAGORA_GRAM_OFFLINE_SURROGATE` | `off` | Use pre-built surrogate payloads instead of live GRAM calls: `on`, `off`, or `auto` |
| `SPACEAGORA_GRAM_STATIC_GRID` | `false` | Use a frozen in-memory interpolation grid instead of live GRAM calls |

## SPICE kernels

The GRAM Suite ships with a starter pack of NAIF SPICE kernels covering dates from 2000-01-01 to 2100-01-01. If your mission requires a different date range or higher-precision ephemeris data, download the appropriate kernels from the [NAIF website](https://naif.jpl.nasa.gov/naif/data.html) and point GRAM to them via its SPICE configuration.

Without `initial_time`, `GRAMAtmosphereModel` starts at 2000-01-01 12:00 UTC. GRAM's default Earth-receive-time frame evaluates other planets one light time earlier (up to about 4.2 h for Neptune), so start times in the first hours of 2000-01-01 fall outside the starter pack.

## Height and latitude conventions

The native `density_state` boundary converts height from metres to kilometres
and angles from radians to degrees. Coordinate *meaning* must be configured
separately; converting units does not select a height datum.

For geodetic latitude and ellipsoid height, explicitly request
`is_planetocentric=false` and, for Mars, `mars_mola_heights=false`, as in the
usage example. If the study uses specific ellipsoid radii, pass both
`equatorial_radius_km` and `polar_radius_km` and retain them with the run recipe.
Select the epoch, time frame, forcing and perturbation settings deliberately.

The constructor defaults both coordinate options to `nothing`, preserving the
loaded binding/native defaults. The bundled binding defaults position queries
to `is_planetocentric=true`; the wrapper does not turn off Mars MOLA heights
unless asked. Therefore an unconfigured native model must not be assumed to
interpret geodetic/ellipsoidal inputs correctly. An unavailable requested setter
is an error.

Areoid height, ellipsoid height and radius minus an equatorial radius are
different quantities. Do not interchange them. Use the native position readback
and a known geometric point to verify a chosen reference configuration. The
native-free grid and near-surface interfaces state their own coordinate
contracts in their guides.

## Bounded frozen Mars wind endpoints

The native-free `MarsWindEndpoints` component evaluates supplied physical-height
wind fields with immutable storage and explicit coverage checks. It is separate
from the default atmosphere and includes no data. See the
[endpoint guide](docs/mars_wind_endpoints.md) for its local domain, provenance
contract and separately supplied sound-speed limit.

## Contributors

- [Giusy Falcone](https://github.com/gfalcon2)
- [Evan Yu](https://github.com/EvanY14)

These credits concern the Julia wrapper and repository integration. NASA GRAM and the supplied third-party assets retain their own authorship and license terms.

## License

The wrapper code is released under the MIT License (see [LICENSE](LICENSE)).
Generated atmosphere grids distributed in this repository or its releases are
licensed under CC BY 4.0 (see [DATA_LICENSE.md](DATA_LICENSE.md)). They are
GRAM Suite model output and contain no NASA software, libraries or model input
data. Scenario asset archives keep the original terms of the NAIF SPICE kernels
and gravity coefficients they redistribute. NASA GRAM Suite is distributed under its
own terms; refer to the documentation included with your GRAM distribution.
The [NASA Software Catalog](https://software.nasa.gov/software/MFS-33888-1)
lists the suite as General Public Release.

## Horizontal wind diagnostics

Compare fixed horizontal node grids with disjoint native-reference observations using the
[standard-library Python validation tool](docs/horizontal_wind_validation.md).
It reports spacing and explicit frame-treatment comparisons without loading native GRAM,
changing runtime winds, or claiming application accuracy.
